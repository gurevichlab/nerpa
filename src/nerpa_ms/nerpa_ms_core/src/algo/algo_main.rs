use std::collections::HashMap;
use std::path::{Path, PathBuf};

use crate::algo::graph_to_dag::create_mod_graph;
use crate::algo::template_free_modgraph::create_template_free_modgraph;
use crate::cli;
use crate::algo::gen_new_variants::{Altered_rBAN_Record, GeneratedMonomerGraph, NRPCandidateWithOptPaths, generate_new_variants_with_opt_paths};
use crate::data_types::common_types::MonomerIdx;
use crate::data_types::config::{CandidateGenerationConfig, DebugConfig, TemplateBasedConfig, TemplateFreeConfig};
use anyhow::{Context, Result};
use crate::data_types::mod_graph::ModGraph;
use crate::data_types::parsed_rban_record::{NRP_Metadata, Parsed_rBAN_Record};
use crate::data_types::{monomer_graph::MonomerGraph, monomers_db::load_monomers_db};
use crate::io::input::InputItem;
use crate::io::output::{OutputItem, OutputItemTemplateBased, OutputItemTemplateFree};
use crate::io::draw_hmm_dag::{draw_hmm_dag_opt_paths};
use crate::data_types::monomers_db::MonomersDB;
use crate::algo::template_free_modgraph::GraphType;
use crate::io::draw_nerpa_hmm::draw_nerpa_hmm_with_linearization;

use crate::data_types::alignment::Alignment;

fn draw_hmm_dags_optimal_paths(
	new_variants_with_opt_paths: &[NRPCandidateWithOptPaths],
	item: &InputItem,
	mod_graph: &ModGraph<'_>,
	figs_dir: &Path,
	nerpa_root: &Path
) {
	let bgc_id_short = {
		&item.hmm
			.bgc_variant_id
			.bgc_id
			.to_str_short()
	};
	for (i, new_variant_with_opt_paths) in new_variants_with_opt_paths.iter().enumerate() {
		let res = draw_hmm_dag_opt_paths(
			&item.hmm,
			&mod_graph,
			&new_variant_with_opt_paths.hmm_path,
			&new_variant_with_opt_paths.modgraph_path,
			&figs_dir.join(format!("{i}.svg")),
			nerpa_root
		);	     
		if let Err(error) = res {
			log::warn!(
				"Failed to draw HMM-DAG optimal paths for variant {i} of \
BGC {bgc_id_short}, compound {}: {error:#}",
				&item.rban_record.compound_id
			);
		}
	}
}

fn draw_hmms_optimal_paths(
	new_variants_with_opt_paths: &[NRPCandidateWithOptPaths],
	item: &InputItem,
	figs_dir: &Path,
	nerpa_root: &Path
) {
		let bgc_id_short = {
			&item.hmm
			.bgc_variant_id
			.bgc_id
			.to_str_short()
		};
		for (i, new_variant_with_opt_paths) in new_variants_with_opt_paths.iter().enumerate() {
			let res = draw_nerpa_hmm_with_linearization(
				&item.hmm,
				&new_variant_with_opt_paths.new_variant.new_record,
				&new_variant_with_opt_paths.hmm_path,
				&new_variant_with_opt_paths.linearization,
				&figs_dir.join(format!("{i}.svg")),
				nerpa_root
			);	     
			if let Err(error) = res {
				log::warn!(
					"Failed to draw HMM optimal path with monomers for variant {i} of \
BGC {bgc_id_short}, compound {}: {error:#}",
					&item.rban_record.compound_id
				);
			}
		}
}

fn write_alignments(
	new_variants_with_opt_paths: &[NRPCandidateWithOptPaths],
	item: &InputItem,
	alignments_dir: &PathBuf
) -> anyhow::Result<()> {
	if !alignments_dir.exists() {
		std::fs::create_dir_all(alignments_dir)
			.context("Failed to create alignments directory")?;
	}

	for (i, new_variant_with_opt_paths) in new_variants_with_opt_paths.iter().enumerate() {
		let alignment = Alignment::new(
			&new_variant_with_opt_paths.hmm_path,
			&new_variant_with_opt_paths.linearization,
			&item.bgc_variant,
			&item.hmm,
			&new_variant_with_opt_paths.new_variant.new_record,
		);
		std::fs::write(alignments_dir.join(format!("alignment_{}.txt", i)), alignment.to_tsv_string_aligned())?;
	}
	Ok(())
}

pub fn process_input_item_template_based(
	item: &InputItem,
	monomers_db: &MonomersDB,
	cfg: &TemplateBasedConfig,
	debug_cfg: &DebugConfig,
) -> Result<OutputItemTemplateBased> {
	log::debug!(
			"Processing BGC {} and compound {}...",
			item.hmm.bgc_variant_id.bgc_id.to_str_short(),
			item.rban_record.compound_id
	);
	log::debug!("BGC:\n{}", item.bgc_variant);

	let linearization_description = {
			item.rban_record
				.show_linearization(&item.linearization)
				.unwrap_or_else(|_| "Failed to show linearization".to_string())
	};
	log::debug!("NRP linearization:\n{linearization_description}");
	log::debug!("Creating monomer graph...");

	let monomer_graph = MonomerGraph::from(&item.rban_record);

	log::debug!("Creating DAG from linearization...");

	let mod_graph = create_mod_graph(
			&monomer_graph,
			&item.linearization,
			monomers_db
	);

	log::debug!("Creating new variants with optimal paths...");

	let new_variants_with_opt_paths: Vec<NRPCandidateWithOptPaths> = {
		let cfg = CandidateGenerationConfig::TemplateBased(cfg.clone());
		let generated = generate_new_variants_with_opt_paths(
			&item.hmm,
			&monomer_graph,
			&mod_graph,
			monomers_db,
			&cfg,
			None, // no scaffold ID for template-based variants
		);
		GeneratedMonomerGraph::into_nrp_candidates(generated)
			.with_context(|| format!(
				"Failed to build candidates for BGC {} and compound {}",
				item.hmm.bgc_variant_id,
				item.rban_record.compound_id
			))?
	};

	let bgc_id_short = {
		&item.hmm
			.bgc_variant_id
			.bgc_id
			.to_str_short()
	};

	if debug_cfg.write_alignments {
		let alignments_dir = {
			debug_cfg.out
					.join("alignments")
					.join(format!("{bgc_id_short}_{}", &item.rban_record.compound_id))
		};
		let write_result = write_alignments(
			&new_variants_with_opt_paths,
			item,
			&alignments_dir
		);
		if let Err(error) = write_result {
			log::warn!(
				"Failed to write alignments for BGC {bgc_id_short} and compound {}: {error:#}",
				&item.rban_record.compound_id
			);
		}
	}

	if debug_cfg.draw_hmm_opt_paths {
		let figs_dir = {
			debug_cfg.out
					.join("figures")
					.join("opt_paths")
					.join(format!("{bgc_id_short}_{}", &item.rban_record.compound_id))
		};
		log::debug!("Drawing HMM with optimal paths...");
		draw_hmms_optimal_paths(
			&new_variants_with_opt_paths,
			item,
			&figs_dir,
			&debug_cfg.nerpa_root
		);
	}

	if debug_cfg.draw_hmm_dag_opt_paths {
		log::debug!("Drawing DAG with optimal paths...");
		let figs_dir = {
			debug_cfg.out
					.join("figures")
					.join("hmm_dag_opt_paths")
					.join(format!("{bgc_id_short}_{}", &item.rban_record.compound_id))
		};
		draw_hmm_dags_optimal_paths(
			&new_variants_with_opt_paths,
			item,
			&mod_graph,
			&figs_dir,
			&debug_cfg.nerpa_root
		);
	}

	let new_variants: Vec<Altered_rBAN_Record> = {
		new_variants_with_opt_paths
			.into_iter()
			.map(|v| v.new_variant)
			.collect()
	};
	Ok(OutputItemTemplateBased {
		bgc_variant_id: item.hmm.bgc_variant_id.clone(),
		compound_id: item.rban_record.compound_id.clone(),
		original_score: item.score,
		original_record: item.rban_record.clone(),
		new_variants,
	})
}

pub fn process_input_item_template_free(
	item: &InputItem,
	monomers_db: &MonomersDB,
	cfg: &TemplateFreeConfig,
	debug_cfg: &DebugConfig,
) -> Result<OutputItemTemplateFree> {
	log::debug!(
			"Processing BGC {}...",
			item.hmm.bgc_variant_id.bgc_id.to_str_short(),
	);

	log::debug!("Creating artificial monomer graphs...");

	let num_bgc_modules: usize = item.hmm.module_match_states.len();

	let scaffolds: Vec<(String, MonomerGraph, Vec<MonomerIdx>)> = {
		let mut graph_types = vec![GraphType::Linear, GraphType::Cyclic];
		for rho_idx in 2..num_bgc_modules.saturating_sub(1) {
			graph_types.push(GraphType::Rho(rho_idx));
		}

		graph_types.into_iter()
			.map(|graph_type| {
				let scaffold_id = format!("{}_{}", &graph_type, num_bgc_modules);
				let (monomer_graph, linearization) = {
					MonomerGraph::build_graph_with_linearization(
						&graph_type,
						num_bgc_modules,
						monomers_db,
						// format!("{}_{}", &graph_type, num_bgc_modules),
						// NRP_Metadata::default(),
						item.rban_record.compound_id.clone(),
						item.rban_record.metadata.clone()
					)
				};

				(scaffold_id, monomer_graph, linearization)
			})
			.collect()
	};

	log::debug!("Creating modification graphs...");

	let mod_graphs: Vec<ModGraph<'_>> = {
		scaffolds.iter()
			.map(|(_, monomer_graph, linearization)| {
				create_template_free_modgraph(
					&monomer_graph,
					&linearization,
					monomers_db
				)
			})
			.collect()
	};

	log::debug!("Creating new variants with optimal paths...");

	let new_variants_with_opt_paths: Vec<NRPCandidateWithOptPaths> = {
		let cfg = CandidateGenerationConfig::TemplateFree(cfg.clone());
		let generated: Vec<GeneratedMonomerGraph> = scaffolds.iter()
			.zip(mod_graphs.iter())
			.flat_map(|((scaffold_id, monomer_graph, linearization), mod_graph)| {
				generate_new_variants_with_opt_paths(
					&item.hmm,
					&monomer_graph,
					&mod_graph,
					monomers_db,
					&cfg,
					Some(&scaffold_id)
				)
			})
			.collect();
		// one batch for all scaffolds
		GeneratedMonomerGraph::into_nrp_candidates(generated)
			.with_context(|| format!(
				"Failed to build template-free candidates for BGC {}",
				item.hmm.bgc_variant_id
			))?
	};


	let new_variants: Vec<Altered_rBAN_Record> = {
		new_variants_with_opt_paths
			.into_iter()
			.map(|v| v.new_variant)
			.collect()
	};
	Ok(OutputItemTemplateFree {
		bgc_variant_id: item.hmm.bgc_variant_id.clone(),
		compound_id: item.rban_record.compound_id.clone(),
		new_variants,
	})
}

pub fn process_input_item(
	item: &InputItem,
	monomers_db: &MonomersDB,
	cfg: &CandidateGenerationConfig,
	debug_cfg: &DebugConfig,
) -> Result<OutputItem> {
	Ok(match cfg {
		CandidateGenerationConfig::TemplateBased(template_cfg) => {
			OutputItem::TemplateBased(
				process_input_item_template_based(
					item, monomers_db, template_cfg, debug_cfg
				)?
			)
		}
		CandidateGenerationConfig::TemplateFree(template_free_cfg) => {
			OutputItem::TemplateFree(
				process_input_item_template_free(
					item, monomers_db, template_free_cfg, debug_cfg
				)?
			)
		}
	})
}
