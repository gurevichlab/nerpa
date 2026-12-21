// src/io/candidates_tsv.rs
//
// Which Nerpa matches to process and how. Comes either from a TSV table
// (--candidates-tsv) or from the old-style flags (--nerpa-match-ids + mode flags),
// which are just a shortcut for a table where every row has the same parameters.

use std::collections::HashSet;
use std::path::Path;

use anyhow::{bail, Context, Result};
use serde::Deserialize;

use crate::cli::Cli;
use crate::data_types::config::{CandidateGenerationConfig, TemplateBasedConfig, TemplateFreeConfig};
use crate::io::input::parse_nerpa_match_ids;

/// One Nerpa match to generate candidates for, with its own parameters
#[derive(Debug, Clone)]
pub struct CandidateGenerationRequest {
	pub nerpa_match_id: usize,
	pub config: CandidateGenerationConfig,
}

#[derive(Debug, Deserialize)]
#[serde(rename_all = "kebab-case")]
enum CandidateGenerationMode {
	TemplateBased,
	DeNovo,
}

/// One TSV row as written. Empty cells become None.
#[derive(Debug, Deserialize)]
struct CandidatesTsvRow {
	nerpa_match_id: usize,
	mode: CandidateGenerationMode,
	max_edits: Option<usize>,
	num_generated_candidates_per_num_edits: Option<usize>,
	num_generated_candidates_per_scaffold: Option<usize>,
}

fn required_cell(value: Option<usize>, column: &str, mode: &str) -> Result<usize> {
	value.with_context(|| format!("column {column} is required in {mode} mode"))
}

fn ensure_empty_cell(value: Option<usize>, column: &str, mode: &str) -> Result<()> {
	if value.is_some() {
		bail!("column {column} must be empty in {mode} mode");
	}
	Ok(())
}

fn template_based_config(row: &CandidatesTsvRow) -> Result<CandidateGenerationConfig> {
	let mode = "template-based";
	ensure_empty_cell(row.num_generated_candidates_per_scaffold, "num_generated_candidates_per_scaffold", mode)?;
	Ok(CandidateGenerationConfig::TemplateBased(TemplateBasedConfig {
		max_edits: required_cell(row.max_edits, "max_edits", mode)?,
		num_generated_candidates_per_num_edits: required_cell(
			row.num_generated_candidates_per_num_edits, "num_generated_candidates_per_num_edits", mode
		)?,
	}))
}

fn de_novo_config(row: &CandidatesTsvRow) -> Result<CandidateGenerationConfig> {
	let mode = "de-novo";
	ensure_empty_cell(row.max_edits, "max_edits", mode)?;
	ensure_empty_cell(row.num_generated_candidates_per_num_edits, "num_generated_candidates_per_num_edits", mode)?;
	Ok(CandidateGenerationConfig::TemplateFree(TemplateFreeConfig {
		num_generated_candidates_per_scaffold: required_cell(
			row.num_generated_candidates_per_scaffold, "num_generated_candidates_per_scaffold", mode
		)?,
	}))
}

fn request_from_row(row: CandidatesTsvRow) -> Result<CandidateGenerationRequest> {
	let config = match row.mode {
		CandidateGenerationMode::TemplateBased => template_based_config(&row)?,
		CandidateGenerationMode::DeNovo => de_novo_config(&row)?,
	};
	Ok(CandidateGenerationRequest { nerpa_match_id: row.nerpa_match_id, config })
}

fn ensure_no_duplicate_match_ids(requests: &[CandidateGenerationRequest]) -> Result<()> {
	let mut seen_match_ids = HashSet::new();
	for request in requests {
		if !seen_match_ids.insert(request.nerpa_match_id) {
			bail!("Nerpa match {} is listed more than once", request.nerpa_match_id);
		}
	}
	Ok(())
}

pub fn read_candidates_tsv(path: &Path) -> Result<Vec<CandidateGenerationRequest>> {
	let mut reader = csv::ReaderBuilder::new()
		.delimiter(b'\t')
		// The report records the mode the user picked in a leading comment, e.g. "# mode: auto"
		.comment(Some(b'#'))
		.from_path(path)
		.with_context(|| format!("failed to open candidates table {}", path.display()))?;

	let mut requests = Vec::new();
	for (row_idx, row) in reader.deserialize::<CandidatesTsvRow>().enumerate() {
		let row_number = row_idx + 2; // 1-based, plus the header line
		let request = row
			.map_err(anyhow::Error::from)
			.and_then(request_from_row)
			.with_context(|| format!("invalid row {row_number} in {}", path.display()))?;
		requests.push(request);
	}

	ensure_no_duplicate_match_ids(&requests)?;
	Ok(requests)
}

fn requests_from_cli_flags(nerpa_match_ids: &str, cli: &Cli) -> Result<Vec<CandidateGenerationRequest>> {
	let config = CandidateGenerationConfig::from_cli_flags(cli);
	let requests: Vec<CandidateGenerationRequest> = parse_nerpa_match_ids(nerpa_match_ids)?
		.into_iter()
		.map(|nerpa_match_id| CandidateGenerationRequest { nerpa_match_id, config: config.clone() })
		.collect();
	ensure_no_duplicate_match_ids(&requests)?;
	Ok(requests)
}

pub fn get_candidate_generation_requests(cli: &Cli) -> Result<Vec<CandidateGenerationRequest>> {
	match (&cli.candidates_tsv, &cli.nerpa_match_ids) {
		(Some(tsv_path), None) => read_candidates_tsv(tsv_path),
		(None, Some(nerpa_match_ids)) => requests_from_cli_flags(nerpa_match_ids, cli),
		_ => bail!("exactly one of --candidates-tsv and --nerpa-match-ids must be given"),
	}
}

#[cfg(test)]
mod tests {
	use super::*;
	use std::io::Write;

	fn read_tsv_text(text: &str) -> Result<Vec<CandidateGenerationRequest>> {
		let mut file = tempfile::NamedTempFile::new().unwrap();
		file.write_all(text.as_bytes()).unwrap();
		read_candidates_tsv(file.path())
	}

	const HEADER: &str = "nerpa_match_id\tmode\tmax_edits\tnum_generated_candidates_per_num_edits\tnum_generated_candidates_per_scaffold\n";

	#[test]
	fn reads_mixed_modes() {
		let requests = read_tsv_text(&format!("{HEADER}0\ttemplate-based\t2\t5\t\n3\tde-novo\t\t\t10\n")).unwrap();
		assert_eq!(requests.len(), 2);
		assert!(matches!(
			requests[0].config,
			CandidateGenerationConfig::TemplateBased(TemplateBasedConfig { max_edits: 2, num_generated_candidates_per_num_edits: 5 })
		));
		assert_eq!(requests[1].nerpa_match_id, 3);
		assert!(matches!(
			requests[1].config,
			CandidateGenerationConfig::TemplateFree(TemplateFreeConfig { num_generated_candidates_per_scaffold: 10 })
		));
	}

	#[test]
	fn skips_leading_comments() {
		let requests = read_tsv_text(&format!("# mode: auto\n{HEADER}0\tde-novo\t\t\t10\n")).unwrap();
		assert_eq!(requests.len(), 1);
	}

	#[test]
	fn rejects_bad_rows() {
		for body in [
			"0\tde-novo\t2\t\t10\n",               // max_edits filled in de-novo mode
			"0\ttemplate-based\t\t5\t\n",          // max_edits missing
			"0\tauto\t2\t5\t\n",                   // auto must be resolved before
			"0\tde-novo\t\t\t10\n0\tde-novo\t\t\t10\n", // duplicate match
		] {
			assert!(read_tsv_text(&format!("{HEADER}{body}")).is_err(), "accepted {body:?}");
		}
	}
}
