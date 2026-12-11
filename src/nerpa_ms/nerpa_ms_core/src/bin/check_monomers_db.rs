// From the repository root:
// cargo run --quiet --manifest-path src/nerpa_ms/nerpa_ms_core/Cargo.toml --bin check_monomers_db
// Append `-- path/to/monomers_db.json` to check a different file.

use anyhow::{Context, Result};
use nerpa_ms_core::data_types::{
    bond_consts::{
        AMINO_C_PROFILE, AMINO_CN_ESTER_O_PROFILE, AMINO_CN_PROFILE, AMINO_N_PROFILE,
        AMINO_N_ESTER_C_PROFILE,
    },
    bonds::BindingSitesProfile,
    monomers_db::MonomersDB,
};
use std::{collections::HashSet, path::PathBuf};

const CORE_RESIDUES: [&str; 30] = [
    "Aad", "Aib", "Ala", "Arg", "Asn", "Asp", "Bza", "Cys", "Dab", "Dpr", "Gln", "Glu", "Gly",
    "His", "Hpg", "Hse", "Ile", "Leu", "Lys", "Orn", "Phe", "Pip", "Pro", "Ser", "Thr", "Trp",
    "Tyr", "Val", "bAla", "dHpg",
];

fn residues_with_oxygen(db: &MonomersDB) -> HashSet<&str> {
    let mut residues = HashSet::new();
    // Any stored monomer for this core counts, regardless of profile or methylation.
    for entry in db.values().flatten() {
        if entry.monomer.atoms.iter().any(|atom| atom.name == "O") {
            residues.insert(entry.monomer.features.nerpa_core.0.as_str());
        }
    }
    residues
}

fn report_missing_combinations(db: &MonomersDB) {
    let profiles: [(&str, &BindingSitesProfile, bool); 5] = [
        ("AMINO_MIDDLE_PROFILE", &AMINO_CN_PROFILE, false),
        ("AMINO_N_END_PROFILE", &AMINO_N_PROFILE, false),
        ("AMINO_C_END_PROFILE", &AMINO_C_PROFILE, false),
        ("AMINO_N_ESTER_C_PROFILE", &AMINO_N_ESTER_C_PROFILE, false),
        ("AMINO_CN_ESTER_O_PROFILE", &AMINO_CN_ESTER_O_PROFILE, true),
    ];
    let oxygen_residues = residues_with_oxygen(db);
    let skipped_residues: Vec<_> = {
        CORE_RESIDUES
            .into_iter()
            .filter(|residue| !oxygen_residues.contains(residue))
            .collect()
    };
    let mut checked = 0;
    let mut missing = 0;

    println!("residue\tprofile\tmethylated");
    for (profile_name, profile, needs_oxygen) in profiles {
        let entries = db.get(profile).map_or(&[][..], Vec::as_slice);
        for residue in CORE_RESIDUES {
            if needs_oxygen && !oxygen_residues.contains(residue) {
                continue;
            }
            for methylated in [false, true] {
                checked += 1;
                let present = entries.iter().any(|entry| {
                    let features = &entry.monomer.features;
                    features.nerpa_core.0 == residue && features.methylated == methylated
                });
                if !present {
                    missing += 1;
                    println!("{residue}\t{profile_name}\t{methylated}");
                }
            }
        }
    }
    eprintln!("Missing {missing} of {checked} applicable combinations.");
    if !skipped_residues.is_empty() {
        eprintln!(
            "Skipped AMINO_CN_ESTER_O_PROFILE (no monomer with O found): {}",
            skipped_residues.join(", ")
        );
    }
}

fn main() -> Result<()> {
    let default_path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("data/monomers_db.json");
    let path = {
        let maybe_path = std::env::args_os().nth(1);
        maybe_path.map_or(default_path, PathBuf::from)
    };
    let json = std::fs::read_to_string(&path)
        .with_context(|| format!("Could not read {}", path.display()))?;
    let db = serde_json::from_str(&json)
        .with_context(|| format!("Could not parse {}", path.display()))?;
    report_missing_combinations(&db);
    Ok(())
}
