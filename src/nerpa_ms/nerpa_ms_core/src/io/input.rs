// src/io/input.rs

use std::collections::HashMap;
use std::fs;
use std::path::Path;

use anyhow::{anyhow, bail, Context, Result};
use serde::Deserialize;

use crate::cli::Cli;
use crate::data_types::bgc_variant::BGC_Variant;
use crate::data_types::config::CandidateGenerationConfig;
use crate::io::candidates_tsv::{get_candidate_generation_requests, CandidateGenerationRequest};
use crate::data_types::common_types::{LogOdds, MonomerIdx};
use crate::data_types::hmm::{BGC_Variant_ID, HMM};
use crate::data_types::parsed_rban_record::Parsed_rBAN_Record;

pub struct InputItem {
	pub nerpa_match_id: usize, // 0-based index in the Nerpa match output
	pub bgc_variant: BGC_Variant, // for reporting alignments
	pub hmm: HMM,
	pub rban_record: Parsed_rBAN_Record,
	pub linearization: Vec<MonomerIdx>,
	pub score: LogOdds,
}

pub fn parse_nerpa_match_ids(nerpa_match_ids: &str) -> Result<Vec<usize>> {
	/// Parse a string of comma-separated integers and inclusive ranges.
	///
	/// For example, `"1,3-5,8"` becomes `[1, 3, 4, 5, 8]`.
	let mut parsed_ids = Vec::new();

	for item in nerpa_match_ids.split(',') {
		let item = item.trim();

		if item.is_empty() {
			bail!("nerpa match ID list contains an empty item");
		}

		if let Some((range_start, range_end)) = item.split_once('-') {
			let range_start: usize = range_start.trim().parse().with_context(|| {
				format!("invalid start of nerpa match ID range: {item:?}")
			})?;
			let range_end: usize = range_end.trim().parse().with_context(|| {
				format!("invalid end of nerpa match ID range: {item:?}")
			})?;

			if range_start > range_end {
				bail!(
					"invalid descending nerpa match ID range: {range_start}-{range_end}"
				);
			}

			parsed_ids.extend(range_start..=range_end);
		} else {
			let match_id: usize = item
				.parse()
				.with_context(|| format!("invalid nerpa match ID: {item:?}"))?;

			parsed_ids.push(match_id);
		}
	}

	Ok(parsed_ids)
}



/// A Nerpa match together with the parameters to generate its candidates with
pub struct CandidateGenerationTask {
	pub input_item: InputItem,
	pub config: CandidateGenerationConfig,
}

fn pair_items_with_configs(
	requests: Vec<CandidateGenerationRequest>,
	input_items: Vec<InputItem>,
) -> Result<Vec<CandidateGenerationTask>> {
	let mut items_by_match_id: HashMap<usize, InputItem> = input_items
		.into_iter()
		.map(|item| (item.nerpa_match_id, item))
		.collect();

	requests
		.into_iter()
		.map(|request| {
			let input_item = items_by_match_id
				.remove(&request.nerpa_match_id)
				.ok_or_else(|| anyhow!("Nerpa match {} not found in nerpa results", request.nerpa_match_id))?;
			Ok(CandidateGenerationTask { input_item, config: request.config })
		})
		.collect()
}

pub fn get_input(cli: &Cli) -> Result<Vec<CandidateGenerationTask>> {
	let requests = get_candidate_generation_requests(cli)?;
	let nerpa_match_ids: Vec<usize> = requests.iter().map(|request| request.nerpa_match_id).collect();

	let input_items = get_input_from_nerpa_results(
		&cli.nerpa_results,
		Some(&nerpa_match_ids)
	)?;
	pair_items_with_configs(requests, input_items)
}


/// One record of matches_details/matches.json. Only the fields we need; the rest is ignored.
#[derive(Debug, Deserialize)]
struct NerpaMatchInfo {
	match_id: usize, // assigned by the C++ matcher
	bgc_variant_id: BGC_Variant_ID,
	nrp_variant_id: NrpVariantId,
	nrp_linearization: Vec<MonomerIdx>,
	score: f64,
}

#[derive(Debug, Deserialize)]
struct NrpVariantId {
	nrp_id: String,
}

fn input_item_from_nerpa_match(
	match_info: NerpaMatchInfo,
	bgc_variants_by_id: &HashMap<BGC_Variant_ID, BGC_Variant>,
	hmms_by_bgc_variant_id: &HashMap<BGC_Variant_ID, HMM>,
	rban_records_by_compound_id: &HashMap<String, Parsed_rBAN_Record>,
) -> Result<InputItem> {
	let bgc_variant = bgc_variants_by_id
		.get(&match_info.bgc_variant_id)
		.ok_or_else(|| {
			anyhow!(
				"no BGC_Variant found for bgc_variant_id {} in nerpa results",
				match_info.bgc_variant_id
			)
		})?;

	let hmm = hmms_by_bgc_variant_id
		.get(&match_info.bgc_variant_id)
		.ok_or_else(|| {
			anyhow!(
				"no HMM found for bgc_variant_id {} in nerpa results",
				match_info.bgc_variant_id
			)
		})?;

	let rban_record = rban_records_by_compound_id
		.get(&match_info.nrp_variant_id.nrp_id)
		.ok_or_else(|| {
			anyhow!(
				"no Parsed_rBAN_Record found for nrp_id {} in nerpa results",
				match_info.nrp_variant_id.nrp_id
			)
		})?;

	Ok(InputItem {
		nerpa_match_id: match_info.match_id,
		bgc_variant: bgc_variant.clone(),
		hmm: hmm.clone(),
		rban_record: rban_record.clone(),
		linearization: match_info.nrp_linearization,
		score: match_info.score,
	})
}

pub fn get_input_from_nerpa_results(
	nerpa_results_path: &Path,
	nerpa_match_ids: Option<&[usize]>
) -> Result<Vec<InputItem>> {
	/// If nerpa_match_ids is empty, return all matches. Otherwise, return only the matches with the specified IDs.
	
	let hmms: Vec<HMM> = {
		let hmms_json = nerpa_results_path
			.join("preprocessed_input")
			.join("hmms_nerpa_ms.json");
		let hmms_text = fs::read_to_string(&hmms_json).with_context(|| {
			format!(
				"failed to read hmms.json from nerpa_results at {}",
				hmms_json.display()
			)
		})?;
		serde_json::from_str(&hmms_text)
			.with_context(|| format!("failed to parse JSON from {}", hmms_json.display()))?
	};

	for hmm in hmms.iter() {
		hmm.validate()?;
	}

	let hmms_by_bgc_variant_id: HashMap<BGC_Variant_ID, HMM> = {
			hmms
			.into_iter()
			.map(|hmm| (hmm.bgc_variant_id.clone(), hmm))
			.collect::<std::collections::HashMap<_, _>>()
	};

	let bgc_variants: Vec<BGC_Variant> = {
			let bgc_variants_json = {
				nerpa_results_path
					.join("preprocessed_input")
					.join("BGC_variants.json")
			};
			let bgc_variants_text = {
				fs::read_to_string(&bgc_variants_json)
					.with_context(|| { 
							format!(
								"failed to read BGC_variants.json from nerpa_results at {}",
								bgc_variants_json.display()
							)
					})?
			};
			serde_json::from_str(&bgc_variants_text)
				.with_context(|| format!("failed to parse JSON from {}",
													 bgc_variants_json.display()))?
	};
	let bgc_variants_by_id: HashMap<BGC_Variant_ID, BGC_Variant> = {
			bgc_variants
				.into_iter()
				.map(|bgc_variant| (bgc_variant.bgc_variant_id.clone(), bgc_variant))
				.collect::<std::collections::HashMap<_, _>>()
	};

	let rban_records: Vec<Parsed_rBAN_Record> = {
		let rban_json = nerpa_results_path
			.join("preprocessed_input")
			.join("parsed_rban_records.json");
		let rban_text = fs::read_to_string(&rban_json).with_context(|| {
			format!(
				"failed to read parsed_rban_records.json from nerpa_results at {}",
				rban_json.display()
			)
		})?;
		serde_json::from_str(&rban_text)
			.with_context(|| format!("failed to parse JSON from {}", rban_json.display()))?
	};
	let rban_records_by_compound_id: HashMap<String, Parsed_rBAN_Record> = rban_records
		.into_iter()
		.map(|rban| (rban.compound_id.clone(), rban))
		.collect::<std::collections::HashMap<_, _>>();

	let matches_info: Vec<NerpaMatchInfo> = {
		let matches_json = nerpa_results_path
			.join("matches_details")
			.join("matches.json");
		let matches_text = fs::read_to_string(&matches_json).with_context(|| {
			format!(
				"failed to read matches.json from nerpa_results at {}",
				matches_json.display()
			)
		})?;
		serde_json::from_str(&matches_text)
			.with_context(|| format!("failed to parse JSON from {}", matches_json.display()))?
	};

	let is_selected = |match_info: &NerpaMatchInfo| match nerpa_match_ids {
		Some(ids) => ids.contains(&match_info.match_id),
		None => true,
	};

	matches_info
		.into_iter()
		.filter(is_selected)
		.map(|match_info| {
			input_item_from_nerpa_match(
				match_info,
				&bgc_variants_by_id,
				&hmms_by_bgc_variant_id,
				&rban_records_by_compound_id,
			)
		})
		.collect()
}

#[cfg(test)]
mod tests {
	use super::*;
	use serde_json::json;

	#[test]
	fn reads_fixture() {
		let fixture = Path::new(env!("CARGO_MANIFEST_DIR")).join("fixtures/nerpa_results_example");
		let matches = get_input_from_nerpa_results(&fixture, Some(&[0])).unwrap();
		assert_eq!(matches.len(), 1);
	}

	#[test]
	fn parses_match_record_and_ignores_extra_fields() {
		let record: NerpaMatchInfo = serde_json::from_value(json!({
			"match_id": 0,
			"genome_id": "ignored",
			"bgc_variant_id": {
				"bgc_id": {"antiSMASH_file": "test.json", "contig_idx": 0, "bgc_idx": 1},
				"variant_idx": 2
			},
			"nrp_variant_id": {"nrp_id": "test-nrp", "variant_idx": 0},
			"score": 5.5,
			"p_value": null,
			"alignment": [],
			"nrp_linearization": [3, 1]
		})).unwrap();
		assert_eq!(record.nrp_linearization, vec![MonomerIdx(3), MonomerIdx(1)]);
		assert_eq!(record.bgc_variant_id.variant_idx, 2);
		assert_eq!(record.nrp_variant_id.nrp_id, "test-nrp");
		assert_eq!(record.score, 5.5);
	}
}
