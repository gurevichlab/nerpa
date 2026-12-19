mod algo;
mod cli;
mod data_types;
mod io;
mod logging;

use std::path::PathBuf;
use std::time::Instant;

use algo::algo_main::process_input_item;
use clap::Parser;
use anyhow::{Context, Result};
use data_types::monomer_codes_table::{MonomerCodesTable, monomer_codes_table_path};
use data_types::monomers_db::load_monomers_db;
use io::draw_molecules::draw_output_variants;
use io::output::{OutputItem, write_output};
use data_types::config::{DebugConfig};

use crate::data_types::config::CandidateGenerationConfig;

fn format_command_line() -> String {
    let arguments: Vec<String> = {
        std::env::args_os()
            .map(|argument| argument.to_string_lossy().into_owned())
            .map(|argument| {
                if argument.contains(char::is_whitespace) {
                    format!("{argument:?}")
                } else {
                    argument
                }
            })
            .collect()
    };

    arguments.join(" ")
}

fn main() -> Result<()> {
    let cli = cli::Cli::parse();
    let cfg = CandidateGenerationConfig::from_cli(&cli);
    let debug_config = DebugConfig::from_cli(&cli);

    let log_paths = logging::configure(
        &cli.out,
        debug_config.debug_messages
    )?;
    let started_at = Instant::now();

    log::info!("Nerpa-MS variant generation has started...");
    log::info!("Started with command: {}", format_command_line());
    log::info!("Nerpa-MS core version: {}", env!("CARGO_PKG_VERSION"));
    log::info!(
        "Logging to {} (all) and {} (warnings and errors)",
        log_paths.full_log.display(),
        log_paths.warnings_log.display()
    );
    log::debug!("Parsed CLI arguments: {cli:#?}");

    let run_result = run(
        &cli,
        &cfg,
        &debug_config
    );

    match &run_result {
        Ok(()) => {
            log::info!("Nerpa-MS variant generation finished successfully.");
        },
        Err(error) => {
            log::error!("Nerpa-MS variant generation failed: {error:#}");
        },
    }

    log::info!("Elapsed time: {:.2?}", started_at.elapsed());

    run_result
}

fn run(
    cli: &cli::Cli,
    cfg: &CandidateGenerationConfig,
    debug_config: &DebugConfig,
) -> Result<()> {
    let input_items = io::input::get_input(cli)
	    .context("Failed to load input")?;
    log::info!("Loaded {} input items", input_items.len());

    log::info!(
        "Loading monomers database from {}",
        cli.monomers_db_json.display()
    );
    let monomers_db = load_monomers_db(&cli.monomers_db_json)?;

    // The database stores a monomer code per entry. Catch a database built
    // against an older codes table here, rather than letting it quietly score
    // candidates against the wrong emissions.
    let codes_table_path = monomer_codes_table_path(&cli.nerpa_root);
    log::info!("Checking monomer codes against {}", codes_table_path.display());
    let codes_table = MonomerCodesTable::load(&codes_table_path)?;
    for entries in monomers_db.values() {
        for entry in entries {
            codes_table.verify_features(
                &entry.monomer.features,
                &format!("monomers database entry from {}", entry.monomer_origin.compound_id),
            )?;
        }
    }

    log::info!("Generating variants...");
    let output_items: Vec<OutputItem> = {
	    input_items
	        .iter()
	        .map(|item| {
		        process_input_item(
		            item,
		            &monomers_db,
		            cfg,
		            debug_config
		        )
	        })
	        .collect::<Result<_>>()?
    };

    let output_path = cli.out.join("nerpa-ms-output.json");
    write_output(&output_items, &output_path)?;
    log::info!(
        "Generated candidate structures written to {}",
        output_path.display()
    );

    if debug_config.draw_output_variants {
	    let new_variants_figures_dir: PathBuf = {
	        debug_config.out
		        .join("figures")
		        .join("new_variants")
	    };

	    log::info!("Drawing new variants...");
	    draw_output_variants(&output_items,
			                 &cli.nerpa_root,
			                 &new_variants_figures_dir)?;
    }

    Ok(())
}
