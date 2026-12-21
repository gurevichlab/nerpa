use crate::{algo::{apply_modifications::{AlteredMonomerGraph, apply_modifications}, dp_backtrack::backtrack_solutions}, data_types::{common_types::{LogOdds, MonomerIdx}, config::{CandidateGenerationConfig, DebugConfig}, graph_modifications::GraphModification, hmm::{BGC_Variant_ID, HMM, StateIdx}, mod_graph::{ModGraph, VertexId}, monomer_graph::MonomerGraph, monomers_db::{MonomerOrigin, MonomersDB}, parsed_rban_record::{MonomerInfo, Parsed_rBAN_Record}}};

use crate::algo::graph_to_dag::create_mod_graph;
use serde::{Serialize, Deserialize};

use crate::algo::dp::compute_dp_table;

use super::dp_backtrack::Solution;
use itertools::Itertools;
use std::collections::HashMap;
use anyhow::{Context, Result};

// TODO: make this an enum with TemplateBased and TemplateFree variants
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Altered_rBAN_Record {
	pub score: LogOdds,
	pub rank: usize,
	pub original_id: String,
	pub bgc_variant_id: BGC_Variant_ID,
	pub new_record: Parsed_rBAN_Record,
	pub linearization: Vec<MonomerIdx>,

	pub hmm_path: Vec<StateIdx>,

	// for template-based variants.
	// (Some(old_idx), None) -- removal
	// (None, Some(new_idx)) -- insertion
	// (Some(old_idx), Some(new_idx)) -- substitution (here always old_idx == new_idx)
	// old_idx absent -- keep as is
	pub old_to_new_mon_map: Vec<(Option<MonomerIdx>, Option<MonomerIdx>)>,
	pub monomer_origins: Vec<MonomerOrigin>,  // for debugging record the database monomers used to create the new variant

	// for template-free variants, this is the scaffold used to generate the variant. For template-based variants, this is None
	pub scaffold_id: Option<String>,
}

impl Altered_rBAN_Record {
	pub fn linearization_monomers(&self) -> Vec<MonomerInfo> {
		self.new_record
			.get_monomers(&self.linearization)
			.expect("Linearization contains invalid monomer indices")
	}

	pub fn num_modifications(&self) -> usize {
		self.old_to_new_mon_map.len()
	}

	pub fn id(&self) -> String {
		if let Some(scaffold_id) = &self.scaffold_id {
			format!(
				"MODE-TEMPLATE_FREE___BGC_ID-{}___NRP_ID-{}___SCAFFOLD_ID-{}___RANK-{}",
				self.bgc_variant_id,
				self.original_id,
				scaffold_id,
				self.rank
			)
		} else {
			format!(
				"MODE-TEMPLATE_BASED___BGC_ID-{}___NRP_ID-{}___NUM_MODS-{}___RANK-{}",
				self.bgc_variant_id,
				self.original_id,
				self.num_modifications(),
				self.rank
			)
		}
	}
}

pub struct NRPCandidateWithOptPaths {
	pub new_variant: Altered_rBAN_Record,
	pub linearization: Vec<MonomerIdx>,

	// paths are for debugging and visualization purposes
	pub hmm_path: Vec<StateIdx>,
	pub modgraph_path: Vec<VertexId>,
}

/// A generated candidate before SMILES canonization.
///
/// Canonization calls RDKit, so candidates are first collected and then
/// canonized in one batch by [`GeneratedMonomerGraph::into_nrp_candidates`].
pub struct GeneratedMonomerGraph {
	pub altered_graph: AlteredMonomerGraph,
	pub score: LogOdds,
	pub bgc_variant_id: BGC_Variant_ID,
	pub original_id: String,
	pub scaffold_id: Option<String>,
	pub num_edits: usize,
	pub monomer_origins: Vec<MonomerOrigin>,

	// paths are for debugging and visualization purposes
	pub hmm_path: Vec<StateIdx>,
	pub modgraph_path: Vec<VertexId>,
}

impl GeneratedMonomerGraph {
	/// Canonize all graphs with a single RDKit invocation and build the
	/// final candidates.
	///
	/// Candidates that fail canonization are dropped with a warning. Ranks
	/// are assigned afterwards, consecutively from 1 within each
	/// (template or scaffold, number of edits) group, preserving input order.
	pub fn into_nrp_candidates(
		mut generated: Vec<GeneratedMonomerGraph>,
	) -> Result<Vec<NRPCandidateWithOptPaths>> {
		let canonization_results = MonomerGraph::batch_canonize(
			generated
				.iter_mut()
				.map(|g| &mut g.altered_graph.new_monomer_graph)
		)
			.context("Batch SMILES canonization of generated candidates failed")?;

		let mut next_rank: HashMap<(BGC_Variant_ID, String, Option<String>, usize), usize> =
			HashMap::new();

		let candidates = generated
			.into_iter()
			.zip(canonization_results)
			.filter_map(|(g, canonization_result)| {
				if let Err(error) = canonization_result {
					log::warn!(
						"Dropping candidate derived from compound {} \
						 ({} edits): canonization failed: {error:#}",
						g.original_id,
						g.num_edits,
					);
					return None;
				}

				let rank = {
					let group = (
						g.bgc_variant_id.clone(),
						g.original_id.clone(),
						g.scaffold_id.clone(),
						g.num_edits,
					);
					let counter = next_rank.entry(group).or_insert(0);
					*counter += 1;
					*counter
				};

				Some(g.into_nrp_candidate(rank))
			})
			.collect();

		Ok(candidates)
	}

	fn into_nrp_candidate(self, rank: usize) -> NRPCandidateWithOptPaths {
		let AlteredMonomerGraph {
			new_monomer_graph,
			linearization,
			old_to_new_mon_map,
		} = self.altered_graph;

		let mut new_variant = Altered_rBAN_Record {
			bgc_variant_id: self.bgc_variant_id,
			score: self.score,
			rank,
			original_id: self.original_id,
			new_record: Parsed_rBAN_Record::from(&new_monomer_graph),
			linearization: linearization.clone(),
			old_to_new_mon_map,
			hmm_path: self.hmm_path.clone(),
			scaffold_id: self.scaffold_id,
			monomer_origins: self.monomer_origins,
		};
		// not ideal: new_record id should be updated inside Altered_rBAN_Record::new
		new_variant.new_record.compound_id = new_variant.id();

		log::debug!(
			"Constructed Altered_rBAN_Record for rank {rank} with score {} and linearization {:?}.",
			new_variant.score,
			new_variant.linearization
		);

		NRPCandidateWithOptPaths {
			new_variant,
			linearization,
			hmm_path: self.hmm_path,
			modgraph_path: self.modgraph_path,
		}
	}
}


pub fn generate_new_variants_with_opt_paths<'mon_db>(
	hmm: &HMM,
	monomer_graph: &MonomerGraph,
	mod_graph: &ModGraph<'mon_db>,
	monomers_db: &'mon_db MonomersDB,
	cfg: &CandidateGenerationConfig,

	// for template-based variants, this is None.
	// For template-free variants, this is the scaffold used to generate the variant.
	scaffold_id: Option<&str>,
) -> Vec<GeneratedMonomerGraph> {
	log::debug!("Computing DP table...");
	let max_weight: usize = match cfg {
		CandidateGenerationConfig::TemplateBased(template_cfg) => template_cfg.max_edits,
		CandidateGenerationConfig::TemplateFree(_) => { 0 }
	};

	let dp_table = compute_dp_table(hmm, &mod_graph, max_weight);
	log::debug!(
		"DP table computed. Retrieving new variants with optimal paths..."
	);

	let mut generated_graphs: Vec<GeneratedMonomerGraph> = Vec::new();


	for weight in 0..=max_weight {
		let max_solutions: usize = {
			match cfg {
				CandidateGenerationConfig::TemplateBased(template_cfg) => {
					if weight == 0 { 1 }
					else { template_cfg.num_generated_candidates_per_num_edits }
				},
				CandidateGenerationConfig::TemplateFree(template_free_cfg) => {
					template_free_cfg.num_generated_candidates_per_scaffold
				}
			}
		};

		let solutions_with_mods = {
			backtrack_solutions(weight, &dp_table, mod_graph)
				.map(|sol| {
					let mods = sol
						.dag_edges
						.iter()
						.filter_map(|e| e.modification.clone())
						.collect::<Vec<_>>();
					(sol, mods)
				})
		};
		let solutions_with_mods_unique = {
			solutions_with_mods
				.take(max_solutions * 2)  // to avoid the case where there're no more unique solutions, and solutions_with_mods just keeps yielding the same (differing only by eps cycles in HMM)
				.unique_by(|(_sol, mods)| {
					mods.iter()
						.map(|m| m.to_str_short())
						.sorted()
						.join(";")
				})
		};
				
		// Not all fetched solutions are kept: we skip inconsistent ones (e.g. remove + insert on the same monomer).
		// Ranks are assigned later, after canonization, in GeneratedMonomerGraph::into_nrp_candidates.
		let mut num_kept = 0;
		for (sol, mods) in solutions_with_mods_unique {

			let new_mon_graph: AlteredMonomerGraph;
			let apply_mods_result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
				apply_modifications(
					monomer_graph,
					&mods,
					monomers_db,
				)
			}));

			let maybe_new_mon_graph = match apply_mods_result {
				Ok(v) => v,
				Err(_panic) => {
					log::error!(
						"apply_modifications panicked for compound {} with modifications {:?}",
						monomer_graph.compound_id,
						mods
					);
					panic!("apply_modifications panicked");
				}
			};

			if let Some(mon_graph) = maybe_new_mon_graph {
				new_mon_graph = mon_graph;
			} else {
				continue; // skip this solution if modifications are inconsistent
			}

			debug_assert!(
				new_mon_graph.old_to_new_mon_map.len() == weight
				|| matches!(cfg, CandidateGenerationConfig::TemplateFree(_)),
				"Number of modifications in old_to_new_mon_map does not match weight"
			);

			log::debug!("Getting monomer origins for new variant...");
			let monomer_origins: Vec<MonomerOrigin> = {
				let mon_db_entries = mods
					.iter()
					.filter_map(|m| {
						match m {
							GraphModification::Insert { site: _, mon_db_entry } => Some(mon_db_entry),
							GraphModification::Substitute { monomer_idx: _, mon_db_entry } => Some(mon_db_entry),
							GraphModification::Remove { monomer_idx: _ } => None,
							GraphModification::KeepAsIs { monomer_idx: _ } => None,
						}
					})
					.collect::<Vec<_>>();

				mon_db_entries.iter()
					.map(|entry| entry.monomer_origin.clone())
					.collect()
			};

			num_kept += 1;

			generated_graphs.push(GeneratedMonomerGraph {
				altered_graph: new_mon_graph,
				score: sol.dlo.to_logodds(),
				bgc_variant_id: hmm.bgc_variant_id.clone(),
				original_id: monomer_graph.compound_id.clone(),
				scaffold_id: scaffold_id.map(|s| s.to_string()),
				num_edits: weight,
				monomer_origins,
				hmm_path: sol.states.clone(),
				modgraph_path: {
					let mut path = vec![mod_graph.start];
					for edge in &sol.dag_edges {
						path.push(edge.to);
					}
					path
				},
			});

			if num_kept >= max_solutions {
				break;
			}
		}
	}

	generated_graphs
}

