#![allow(non_snake_case, non_camel_case_types)]

//! Curated replacements for the monomers extracted from PNRPDB2.
//!
//! The two sources are not symmetrical: PNRPDB2 is the broad but sloppy base,
//! and this table is the narrow but curated layer on top of it. Whenever a row
//! here names a (residue, methylated, profile) combination, its monomer wins.

use std::collections::HashMap;
use std::path::Path;

use anyhow::{Context, Result, bail};
use serde::Deserialize;

use crate::data_types::{
    bond_consts::{
        AMINO_C_PROFILE, AMINO_CN_ESTER_O_PROFILE, AMINO_CN_PROFILE, AMINO_N_ESTER_C_PROFILE,
        AMINO_N_PROFILE,
    },
    bonds::BindingSitesProfile,
    monomer_codes_table::MonomerCodesTable,
    special_residues::SpecialResidues,
    monomers_db::{MonomersDB, create_monomers_db_unfiltered},
    parsed_rban_record::Parsed_rBAN_Record,
};

const NAMED_PROFILES: [(&str, &std::sync::LazyLock<BindingSitesProfile>); 5] = [
    ("AMINO_CN_PROFILE", &AMINO_CN_PROFILE),
    ("AMINO_N_PROFILE", &AMINO_N_PROFILE),
    ("AMINO_C_PROFILE", &AMINO_C_PROFILE),
    ("AMINO_N_ESTER_C_PROFILE", &AMINO_N_ESTER_C_PROFILE),
    ("AMINO_CN_ESTER_O_PROFILE", &AMINO_CN_ESTER_O_PROFILE),
];

/// Only rows in this state carry a structure we can use.
const VERIFIED: &str = "verified";

#[derive(Debug, Clone, Deserialize)]
pub struct MonomerOverrideRow {
    pub residue: String,
    pub profile: String,
    pub methylated: bool,
    pub status: String,
    pub smiles: String,
}

/// The compound ID the rBAN preprocessing script gives to the row's structure.
/// Row numbers are 1-based and count data rows only, matching the Python side.
pub fn override_compound_id(row_number: usize) -> String {
    format!("monomer_override_{row_number}")
}

pub fn load_monomer_overrides(overrides_tsv: &Path) -> Result<Vec<(usize, MonomerOverrideRow)>> {
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_path(overrides_tsv)
        .with_context(|| format!("Could not read {}", overrides_tsv.display()))?;
    let mut rows = Vec::new();
    for (index, record) in reader.deserialize().enumerate() {
        let row: MonomerOverrideRow =
            record.with_context(|| format!("Bad row {} in the overrides table", index + 1))?;
        rows.push((index + 1, row));
    }
    Ok(rows)
}

fn parse_profile(input: &str) -> Result<BindingSitesProfile> {
    for (name, profile) in NAMED_PROFILES {
        if input == name {
            return Ok((**profile).clone());
        }
    }
    BindingSitesProfile::from_string_key(input)
        .with_context(|| format!("Unknown profile {input:?} in the overrides table"))
}

/// Replaces the base entry for this (residue, methylated) pair under `profile`,
/// or adds one if the base database has nothing for that pair.
fn install_override(
    db: &mut MonomersDB,
    profile: BindingSitesProfile,
    row: &MonomerOverrideRow,
    record: &Parsed_rBAN_Record,
    codes_table: &MonomerCodesTable,
    special_residues: &SpecialResidues,
) -> Result<()> {
    let unfiltered = create_monomers_db_unfiltered(std::slice::from_ref(record), codes_table)?;
    let candidates = unfiltered.get(&profile).map_or(&[][..], Vec::as_slice);
    let wanted = candidates.iter().find(|entry| {
        let features = &entry.monomer.features;
        features.nerpa_core.0 == row.residue
            && features.methylated == row.methylated
            && special_residues.is_proper_residue(&features.nerpa_core)
            && !features.is_pks_hybrid
    });
    let Some(wanted) = wanted else {
        bail!(
            "The structure for {} (methylated={}, {}) does not contain a matching monomer; \
             rerun verify_monomer_smiles on that row",
            row.residue,
            row.methylated,
            row.profile
        );
    };

    let entries = db.entry(profile).or_default();
    let same_pair = |entry: &crate::data_types::monomers_db::MonomersDB_Entry| {
        entry.monomer.features.nerpa_core.0 == row.residue
            && entry.monomer.features.methylated == row.methylated
    };
    entries.retain(|entry| !same_pair(entry));
    entries.push((*wanted).clone());
    Ok(())
}

/// Lays the curated monomers over a database built from PNRPDB2.
pub fn apply_monomer_overrides(
    base_db: &mut MonomersDB,
    override_rows: &[(usize, MonomerOverrideRow)],
    override_records: &[Parsed_rBAN_Record],
    codes_table: &MonomerCodesTable,
    special_residues: &SpecialResidues,
) -> Result<usize> {
    let records_by_id: HashMap<&str, &Parsed_rBAN_Record> = override_records
        .iter()
        .map(|record| (record.compound_id.as_str(), record))
        .collect();

    let mut applied = 0;
    for (row_number, row) in override_rows {
        if row.status != VERIFIED {
            continue;
        }
        let compound_id = override_compound_id(*row_number);
        let record = records_by_id.get(compound_id.as_str()).with_context(|| {
            format!("No parsed rBAN record for overrides row {row_number} ({compound_id})")
        })?;
        let profile = parse_profile(&row.profile)?;
        install_override(base_db, profile, row, record, codes_table, special_residues)?;
        applied += 1;
    }
    Ok(applied)
}
