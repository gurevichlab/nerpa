use anyhow::{Context, Result, bail, ensure};
use clap::{ArgGroup, Parser};
use nerpa_ms_core::data_types::{
    bond_consts::{
        AMINO_C_PROFILE, AMINO_CN_ESTER_O_PROFILE, AMINO_CN_PROFILE, AMINO_N_ESTER_C_PROFILE,
        AMINO_N_PROFILE,
    },
    bonds::BindingSitesProfile,
    monomer_codes_table::{MonomerCodesTable, default_monomer_codes_table_path},
    special_residues::{SpecialResidues, default_monomers_config_path},
    monomers_db::create_monomers_db_unfiltered,
    parsed_rban_record::Parsed_rBAN_Record,
};
use serde::{Deserialize, Serialize};
use std::{
    collections::HashMap,
    fs::File,
    path::{Path, PathBuf},
    process::{Command, ExitCode},
};

const NAMED_PROFILES: [(&str, &std::sync::LazyLock<BindingSitesProfile>); 5] = [
    ("AMINO_C_PROFILE", &AMINO_C_PROFILE),
    ("AMINO_N_PROFILE", &AMINO_N_PROFILE),
    ("AMINO_CN_PROFILE", &AMINO_CN_PROFILE),
    ("AMINO_N_ESTER_C_PROFILE", &AMINO_N_ESTER_C_PROFILE),
    ("AMINO_CN_ESTER_O_PROFILE", &AMINO_CN_ESTER_O_PROFILE),
];

#[derive(Parser)]
#[command(about = "Check for exact monomer feature matches in rBAN output")]
#[command(group(ArgGroup::new("input").required(true).args(["residue", "batch"])))]
struct Cli {
    /// Nerpa core residue, e.g. Ala
    residue: Option<String>,
    #[arg(requires = "residue", action = clap::ArgAction::Set)]
    methylated: Option<bool>,
    /// Profile constant name or JSON array from a database key
    #[arg(requires = "residue")]
    profile: Option<String>,
    /// Whole structure (including bonds to other monomers)
    #[arg(requires = "residue")]
    smiles: Option<String>,
    /// TSV input with residue, methylated, profile, and smiles columns; report goes to stdout
    #[arg(long)]
    batch: Option<PathBuf>,
    /// Python executable from the Nerpa environment
    #[arg(long, default_value = "python")]
    python: PathBuf,
    /// Nerpa's monomer codes table (defaults to the one in this checkout)
    #[arg(long)]
    monomer_codes_table: Option<PathBuf>,
    /// Nerpa's monomers config (defaults to the one in this checkout)
    #[arg(long)]
    monomers_config: Option<PathBuf>,
}

#[derive(Deserialize, Serialize)]
struct Candidate {
    residue: String,
    methylated: bool,
    profile: String,
    smiles: String,
}

#[derive(Serialize)]
struct Observation {
    monomer_idx: u32,
    name: String,
    residue: String,
    methylated: bool,
    profile: String,
    pks_hybrid: bool,
    matches: bool,
}

fn parse_profile(input: &str) -> Result<BindingSitesProfile> {
    for (name, profile) in NAMED_PROFILES {
        if input == name {
            return Ok((**profile).clone());
        }
    }
    BindingSitesProfile::from_string_key(input).with_context(|| {
        let names = NAMED_PROFILES.map(|(name, _)| name).join(", ");
        format!("Invalid profile {input:?}; expected a JSON array or one of: {names}")
    })
}

fn profile_label(profile: &BindingSitesProfile) -> String {
    for (name, named_profile) in NAMED_PROFILES {
        if profile == &**named_profile {
            return name.to_string();
        }
    }
    profile.to_string_key()
}

fn compound_id(index: usize) -> String {
    format!("verification_{index}")
}

fn parse_smiles(
    python: &Path,
    candidates: &[Candidate],
) -> Result<HashMap<String, Parsed_rBAN_Record>> {
    let helper = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../../scripts/for_rust_core/smiles_to_parsed_rban_records.py");
    let work_dir = tempfile::tempdir().context("Could not create rBAN working directory")?;
    let input_path = work_dir.path().join("structures.json");
    let parsed_path = work_dir.path().join("parsed_rban_records.json");
    let structures: Vec<_> = candidates
        .iter()
        .enumerate()
        .map(|(index, row)| serde_json::json!({"id": compound_id(index), "smiles": row.smiles}))
        .collect();
    serde_json::to_writer(File::create(&input_path)?, &structures)?;
    let output = Command::new(python)
        .arg(helper)
        .arg(&parsed_path)
        .arg(&input_path)
        .output()
        .with_context(|| {
            format!(
                "Could not run {} from the Nerpa environment",
                python.display()
            )
        })?;
    if !output.status.success() {
        bail!(
            "rBAN preprocessing failed ({}):\n{}",
            output.status,
            String::from_utf8_lossy(&output.stderr).trim()
        );
    }
    let file =
        File::open(&parsed_path).context("rBAN preprocessing did not write parsed records")?;
    let records: Vec<Parsed_rBAN_Record> =
        serde_json::from_reader(std::io::BufReader::new(file)).context("Could not read parsed rBAN records")?;
    let mut by_id = HashMap::new();
    for record in records {
        ensure!(
            by_id.insert(record.compound_id.clone(), record).is_none(),
            "Duplicate rBAN compound ID"
        );
    }
    Ok(by_id)
}

fn observe(
    record: &Parsed_rBAN_Record,
    candidate: &Candidate,
    expected: &BindingSitesProfile,
    codes_table: &MonomerCodesTable,
    special_residues: &SpecialResidues,
) -> Result<Vec<Observation>> {
    let mut rows = Vec::new();
    for (profile, entries) in create_monomers_db_unfiltered(std::slice::from_ref(record), codes_table)? {
        let profile_name = profile_label(&profile);
        for entry in entries {
            let features = entry.monomer.features;
            let matches = &profile == expected
                && features.nerpa_core.0 == candidate.residue
                && features.methylated == candidate.methylated
                && special_residues.is_proper_residue(&features.nerpa_core)
                && !features.is_pks_hybrid;
            rows.push(Observation {
                monomer_idx: entry.monomer_origin.monomer_idx.0,
                name: features.name.0,
                residue: features.nerpa_core.0,
                methylated: features.methylated,
                profile: profile_name.clone(),
                pks_hybrid: features.is_pks_hybrid,
                matches,
            });
        }
    }
    rows.sort_by_key(|row| row.monomer_idx);
    Ok(rows)
}

fn run(cli: Cli) -> Result<ExitCode> {
    let codes_table = MonomerCodesTable::load(
        &cli.monomer_codes_table
            .clone()
            .unwrap_or_else(default_monomer_codes_table_path),
    )?;
    let special_residues = SpecialResidues::load(
        &cli.monomers_config
            .clone()
            .unwrap_or_else(default_monomers_config_path),
    )?;
    let is_batch = cli.batch.is_some();
    let candidates: Vec<Candidate> = if let Some(path) = cli.batch {
        let mut reader = csv::ReaderBuilder::new().delimiter(b'\t').from_path(path)?;
        reader.deserialize().collect::<csv::Result<_>>()?
    } else if let (Some(residue), Some(methylated), Some(profile), Some(smiles)) =
        (cli.residue, cli.methylated, cli.profile, cli.smiles)
    {
        vec![Candidate {
            residue,
            methylated,
            profile,
            smiles,
        }]
    } else {
        bail!("Pass RESIDUE METHYLATED PROFILE SMILES, or --batch FILE");
    };
    ensure!(!candidates.is_empty(), "No candidates in TSV");
    let profiles: Vec<_> = candidates
        .iter()
        .map(|row| parse_profile(&row.profile))
        .collect::<Result<_>>()?;
    let records = parse_smiles(&cli.python, &candidates)?;
    if is_batch {
        return write_batch_report(
            &candidates,
            &profiles,
            &records,
            &codes_table,
            &special_residues,
        );
    }
    let record = records
        .get(&compound_id(0))
        .context("rBAN did not return a record for the input SMILES")?;
    let rows = observe(record, &candidates[0], &profiles[0], &codes_table, &special_residues)?;
    let found = rows.iter().any(|row| row.matches);
    let verdict = if found { "MATCH" } else { "NO MATCH" };
    let candidate = &candidates[0];
    println!(
        "{verdict}: {} methylated={} {}",
        candidate.residue,
        candidate.methylated,
        profile_label(&profiles[0])
    );
    let mut writer = csv::WriterBuilder::new()
        .delimiter(b'\t')
        .from_writer(std::io::stdout());
    for row in rows {
        writer.serialize(row)?;
    }
    writer.flush()?;
    Ok(if found {
        ExitCode::SUCCESS
    } else {
        ExitCode::from(1)
    })
}

fn write_batch_report(
    candidates: &[Candidate],
    profiles: &[BindingSitesProfile],
    records: &HashMap<String, Parsed_rBAN_Record>,
    codes_table: &MonomerCodesTable,
    special_residues: &SpecialResidues,
) -> Result<ExitCode> {
    let mut writer = csv::WriterBuilder::new()
        .delimiter(b'\t')
        .from_writer(std::io::stdout());
    writer.write_record([
        "residue",
        "methylated",
        "profile",
        "smiles",
        "status",
        "observed_json",
    ])?;
    let mut exit = 0;
    for (index, (candidate, expected)) in candidates.iter().zip(profiles).enumerate() {
        let (status, rows) = if let Some(record) = records.get(&compound_id(index)) {
            let rows = observe(record, candidate, expected, codes_table, special_residues)?;
            if rows.iter().any(|row| row.matches) {
                ("match", rows)
            } else {
                exit = exit.max(1);
                ("no_match", rows)
            }
        } else {
            exit = 2;
            ("no_rban_record", Vec::new())
        };
        writer.serialize((
            &candidate.residue,
            candidate.methylated,
            &candidate.profile,
            &candidate.smiles,
            status,
            serde_json::to_string(&rows)?,
        ))?;
    }
    writer.flush()?;
    Ok(ExitCode::from(exit))
}

fn main() -> ExitCode {
    match run(Cli::parse()) {
        Ok(exit) => exit,
        Err(error) => {
            eprintln!("Error: {error:#}");
            ExitCode::from(2)
        }
    }
}
