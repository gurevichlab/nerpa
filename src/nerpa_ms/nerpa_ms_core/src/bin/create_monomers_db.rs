#![allow(non_snake_case, non_camel_case_types, non_upper_case_globals)]

use nerpa_ms_core::data_types::monomers_db::{create_monomers_db, MonomersDB_Entry};
use nerpa_ms_core::data_types::parsed_rban_record::Parsed_rBAN_Record;
use std::path::PathBuf;

use clap::Parser;

#[derive(Debug, Parser)]
#[command(name = "create_monomers_db")]
pub struct Cli {
    /// One or more YAML or JSON files containing lists of Parsed_rBAN_Record objects
    #[arg(long, required = true, num_args = 1..)]
    pub parsed_rban_records: Vec<PathBuf>,

    /// Path to the output JSON with the monomers database
    #[arg(long)]
    pub out: PathBuf,
}

use anyhow::{Context, Result};

use std::collections::HashMap;

fn main() -> Result<()> {
    let cli = Cli::parse();

    let mut parsed_rban_records: Vec<Parsed_rBAN_Record> = Vec::new();
    for path in &cli.parsed_rban_records {
        let filename = path.display();
        let file =
            std::fs::File::open(path).with_context(|| format!("Failed to open {filename}"))?;
        let records: Vec<Parsed_rBAN_Record> = if path
            .extension()
            .is_some_and(|ext| ext.eq_ignore_ascii_case("json"))
        {
            serde_json::from_reader(std::io::BufReader::new(file))
                .with_context(|| format!("Failed to parse JSON in {filename}"))?
        } else {
            serde_yaml::from_reader(file)
                .with_context(|| format!("Failed to parse YAML in {filename}"))?
        };
        parsed_rban_records.extend(records);
    }

    let monomers_db = create_monomers_db(&parsed_rban_records);
    let mon_db_str_keys: HashMap<String, Vec<MonomersDB_Entry>> = monomers_db
        .into_iter()
        .map(|(bs_profile, entries)| (bs_profile.to_string_key(), entries))
        .collect();

    let out_file = std::fs::File::create(&cli.out)?;
    serde_json::to_writer_pretty(out_file, &mon_db_str_keys)?;

    Ok(())
}
