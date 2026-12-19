#![allow(non_snake_case, non_camel_case_types, non_upper_case_globals)]

//! Builds the monomers database from two asymmetric sources:
//! a broad base collection (PNRPDB2) and a curated overrides table that wins
//! wherever it has a verified row.

use nerpa_ms_core::data_types::monomer_codes_table::MonomerCodesTable;
use nerpa_ms_core::data_types::special_residues::SpecialResidues;
use nerpa_ms_core::data_types::monomers_db::{MonomersDB_Entry, create_base_monomers_db};
use nerpa_ms_core::data_types::monomers_overrides::{
    apply_monomer_overrides, load_monomer_overrides,
};
use nerpa_ms_core::data_types::parsed_rban_record::Parsed_rBAN_Record;
use std::path::{Path, PathBuf};

use clap::Parser;

#[derive(Debug, Parser)]
#[command(name = "create_monomers_db")]
pub struct Cli {
    /// Base structure collection: YAML or JSON files with lists of Parsed_rBAN_Record objects
    #[arg(long, required = true, num_args = 1..)]
    pub base_rban_records: Vec<PathBuf>,

    /// Curated overrides table (monomers_overrides.tsv)
    #[arg(long)]
    pub overrides_table: PathBuf,

    /// Parsed rBAN records for the structures in the overrides table
    #[arg(long)]
    pub override_rban_records: PathBuf,

    /// Nerpa's monomer codes table (configs/monomer_codes.tsv)
    #[arg(long)]
    pub monomer_codes_table: PathBuf,

    /// Nerpa's monomers config (configs/monomers_config.yaml)
    #[arg(long)]
    pub monomers_config: PathBuf,

    /// Path to the output JSON with the monomers database
    #[arg(long)]
    pub out: PathBuf,
}

use anyhow::{Context, Result};

use std::collections::BTreeMap;

fn load_records(path: &Path) -> Result<Vec<Parsed_rBAN_Record>> {
    let filename = path.display();
    let file = std::fs::File::open(path).with_context(|| format!("Failed to open {filename}"))?;
    if path
        .extension()
        .is_some_and(|ext| ext.eq_ignore_ascii_case("json"))
    {
        serde_json::from_reader(std::io::BufReader::new(file))
            .with_context(|| format!("Failed to parse JSON in {filename}"))
    } else {
        serde_yaml::from_reader(file).with_context(|| format!("Failed to parse YAML in {filename}"))
    }
}

fn main() -> Result<()> {
    let cli = Cli::parse();

    let mut base_rban_records: Vec<Parsed_rBAN_Record> = Vec::new();
    for path in &cli.base_rban_records {
        base_rban_records.extend(load_records(path)?);
    }
    let override_records = load_records(&cli.override_rban_records)?;
    let override_rows = load_monomer_overrides(&cli.overrides_table)?;

    let codes_table = MonomerCodesTable::load(&cli.monomer_codes_table)?;
    let special_residues = SpecialResidues::load(&cli.monomers_config)?;

    let mut monomers_db =
        create_base_monomers_db(&base_rban_records, &codes_table, &special_residues)?;
    let applied = apply_monomer_overrides(
        &mut monomers_db,
        &override_rows,
        &override_records,
        &codes_table,
        &special_residues,
    )?;
    eprintln!(
        "Applied {applied} curated overrides on top of {} base structures.",
        base_rban_records.len()
    );

    // BTreeMap, not HashMap: the output should be byte-reproducible.
    let mon_db_str_keys: BTreeMap<String, Vec<MonomersDB_Entry>> = monomers_db
        .into_iter()
        .map(|(bs_profile, entries)| (bs_profile.to_string_key(), entries))
        .collect();

    let out_file = std::fs::File::create(&cli.out)?;
    serde_json::to_writer_pretty(out_file, &mon_db_str_keys)?;

    Ok(())
}
