use std::collections::HashMap;

use crate::data_types::common_types::MonomerIdx;
use crate::data_types::mod_graph::{ModGraph, Edge, VertexLabel, VertexId};
use crate::data_types::graph_modifications::{GraphModification, InsertionSite};
use crate::data_types::monomer_graph::{MonomerFeatures, MonomerGraph, Monomer};
use crate::data_types::monomers_db::{MonomersDB, MonomersDB_Entry};
use crate::data_types::bonds::{Bond, BindingSitesProfile};
use crate::data_types::parsed_rban_record::{AtomId, NRP_Metadata};
use crate::data_types::bond_consts::{AMINO_BINDING_SITE_C, AMINO_BINDING_SITE_N, AMINO_C_END_PROFILE, AMINO_CN_ESTER_O_PROFILE, AMINO_MIDDLE_PROFILE, AMINO_N_END_PROFILE, AMINO_N_ESTER_C_PROFILE, ESTER_BINDING_SITE_C, ESTER_BINDING_SITE_O};
use crate::algo::monomer_graph_operations::splice_bonds;

#[derive(Debug, Clone, Copy)]
pub enum GraphType {
	Linear,
	Cyclic,

    // One-based position of the degree-3 vertex, counting from the leaf.
	Rho(usize),
}

impl std::fmt::Display for GraphType {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            GraphType::Linear => write!(f, "Linear"),
            GraphType::Cyclic => write!(f, "Cyclic"),
            GraphType::Rho(rho_idx) => write!(f, "Rho({})", rho_idx),
        }
    }
}

fn get_any_db_entry<'a>(
    profile: &BindingSitesProfile,
    monomers_db: &'a MonomersDB,
) -> &'a MonomersDB_Entry {
	// just get any entry from the monomers_db to use as a template for building the monomer graph
	// we will overwrite the monomer_idx and shift the atom ids, so it doesn't matter which entry we take
    monomers_db.get(profile)
	    .expect("monomers_db should have at least one entry for the given binding sites profile")
	    .first()
	    .expect("monomers_db should have at least one entry for the given binding sites profile")
}

fn fix_entries(entries: &[&MonomersDB_Entry]) -> Vec<MonomersDB_Entry> {
    // assign monomer_idx to each entry corresponding to its 1-based index in the entries slice
	// and shift the atom ids so that they are unique across entries
    let mut fixed_entries: Vec<MonomersDB_Entry> = Vec::new();
    for (i, entry) in (1u32..).zip(entries) {
	    let mut fixed_entry = (*entry).clone();
	    fixed_entry.set_monomer_idx(MonomerIdx(i));
	    let max_id = if i == 1 {
	        AtomId(0)
	    } else {
	        fixed_entries
		        .last().unwrap()
		        .monomer
		        .atoms.iter()
		        .map(|atom| atom.id.clone())
		        .max().unwrap()
	    };
	    fixed_entry.shift_atom_ids(max_id.0 + 1);
	    fixed_entries.push(fixed_entry);
    }
    fixed_entries
}

impl MonomerGraph {
    fn build_linear(
	    entries: &[MonomersDB_Entry],
	    compound_id: String,
	    metadata: NRP_Metadata,
    ) -> MonomerGraph {
	    // connects entries via C->N chain
	    let monomers: HashMap<MonomerIdx, Monomer> = {
	        entries
		        .iter()
		        .map(|entry| (entry.get_monomer_idx(), entry.monomer.clone()))
		        .collect()
	    };
	    assert_eq!(monomers.len(), entries.len(), "Monomer IDs must be unique");

	    let monomer_bonds: Vec<Bond> = {
	        let mut bonds: Vec<Bond> = Vec::new();
	        for pair in entries.windows(2) {
		        let left_entry = &pair[0];
		        let right_entry = &pair[1];
		        let bond_left = {
		            left_entry.bonds_by_bs
			            .get_by_bs_type(&*AMINO_BINDING_SITE_C)
			            .expect("monomer is missing C binding site")
		        };
		        let bond_right = {
		            right_entry.bonds_by_bs
			            .get_by_bs_type(&*AMINO_BINDING_SITE_N)
			            .expect("monomer is missing N binding site")
		        };
		        let bond = splice_bonds(
		            (left_entry.get_monomer_idx(), bond_left),
		            (right_entry.get_monomer_idx(), bond_right),
		        );
		        bonds.push(bond);
	        }
	        bonds
	    };

	    MonomerGraph {
	        compound_id,
	        monomers,
	        monomer_bonds,
	        metadata,
	    }
    }
	
    pub fn build_cyclic(
	    entries: &[MonomersDB_Entry],
	    compound_id: String,
	    metadata: NRP_Metadata,
    ) -> MonomerGraph {
	    // Close the C->N chain by connecting the last entry to the first.
	    let mut monomer_graph = MonomerGraph::build_linear(entries, compound_id, metadata);
	    let last_entry = entries.last().expect("a cyclic graph needs at least one monomer");
	    let first_entry = &entries[0];

	    let bond_left = {
	        last_entry.bonds_by_bs
		        .get_by_bs_type(&*AMINO_BINDING_SITE_C)
		        .expect("monomer is missing C binding site")
	    };
	    let bond_right = {
	        first_entry.bonds_by_bs
		        .get_by_bs_type(&*AMINO_BINDING_SITE_N)
		        .expect("monomer is missing N binding site")
	    };
	    let cycle_bond = splice_bonds(
	        (last_entry.get_monomer_idx(), bond_left),
	        (first_entry.get_monomer_idx(), bond_right),
	    );

	    monomer_graph.monomer_bonds.push(cycle_bond);
	    monomer_graph
    }

    fn build_rho(
	    entries: &[MonomersDB_Entry],
	    branch_entry: &MonomersDB_Entry,
	    compound_id: String,
	    metadata: NRP_Metadata,
    ) -> MonomerGraph {
	    // Close the chain with a C->O bond from the last entry to the branch.
	    let mut monomer_graph = MonomerGraph::build_linear(entries, compound_id, metadata);
	    let last_entry = entries.last().expect("a rho graph needs a terminal monomer");

	    let bond_left = {
	        last_entry.bonds_by_bs
		        .get_by_bs_type(&*ESTER_BINDING_SITE_C)
		        .expect("monomer is missing C binding site")
	    };
	    let bond_right = {
	        branch_entry.bonds_by_bs
		        .get_by_bs_type(&*ESTER_BINDING_SITE_O)
		        .expect("monomer is missing O binding site")
	    };
	    let rho_bond = splice_bonds(
	        (last_entry.get_monomer_idx(), bond_left),
	        (branch_entry.get_monomer_idx(), bond_right),
	    );

	    monomer_graph.monomer_bonds.push(rho_bond);
	    monomer_graph
    }

    pub fn build_graph_with_linearization(
	    graph_type: &GraphType,
	    n: usize,
	    monomers_db: &MonomersDB,
	    compound_id: String,
	    metadata: NRP_Metadata,
	) -> (MonomerGraph, Vec<MonomerIdx>) {
	    let entries_raw: Vec<&MonomersDB_Entry> = match *graph_type {
	        GraphType::Linear => {
	            let mut entries = vec![get_any_db_entry(&*AMINO_C_END_PROFILE, monomers_db)];
	            for _ in 2..n {
		            entries.push(get_any_db_entry(&*AMINO_MIDDLE_PROFILE, monomers_db));
	            }
	            entries.push(get_any_db_entry(&*AMINO_N_END_PROFILE, monomers_db));
	            entries
	        },
	        GraphType::Cyclic => (0..n)
		        .map(|_| get_any_db_entry(&*AMINO_MIDDLE_PROFILE, monomers_db))
		        .collect(),
	        GraphType::Rho(rho_idx) => {
	            assert!(
	                (2..n).contains(&rho_idx),
	                "rho_idx must be a one-based position strictly between the first and last monomers"
	            );
	            let mut entries = vec![get_any_db_entry(&*AMINO_C_END_PROFILE, monomers_db)];
	            for position in 2..n {
		            let profile = if position == rho_idx {
		                &*AMINO_CN_ESTER_O_PROFILE
		            } else {
		                &*AMINO_MIDDLE_PROFILE
		            };
		            entries.push(get_any_db_entry(profile, monomers_db));
	            }
	            entries.push(get_any_db_entry(&*AMINO_N_ESTER_C_PROFILE, monomers_db));
	            entries
	        },
	    };

	    let entries = fix_entries(&entries_raw);
	    let linearization = entries.iter().map(MonomersDB_Entry::get_monomer_idx).collect();
	    let monomer_graph = match *graph_type {
	        GraphType::Linear => MonomerGraph::build_linear(&entries, compound_id, metadata),
	        GraphType::Cyclic => MonomerGraph::build_cyclic(&entries, compound_id, metadata),
	        GraphType::Rho(rho_idx) => {
	            let branch_entry = &entries[rho_idx - 1];
	            MonomerGraph::build_rho(&entries, branch_entry, compound_id, metadata)
	        },
	    };
	    (monomer_graph, linearization)
    }
}

pub fn create_template_free_modgraph<'mon_db>(
    monomer_graph: &MonomerGraph,
    linearization: &[MonomerIdx],
    monomers_db: &'mon_db MonomersDB
) -> ModGraph<'mon_db> {
    // forbid/limit certain nodes/edges for debugging purposes
    // let max_subs = 2;
    let max_subs = usize::MAX;

    // HashMap instead of Vec for less headache
    // the keys are actually continuous 0,1,...
    let mut labels: HashMap<usize, VertexLabel> = HashMap::new();
    let mut out_edges: HashMap<usize, Vec<Edge>> = HashMap::new();
    let mut subgraph_root = 0usize;

    for monomer_idx in linearization.iter().cloned() {
	    labels.insert(subgraph_root,
		              VertexLabel{
			              monomer_code: None,
			              name: format!("mon{}", monomer_idx.0),
		              });
	    out_edges.insert(subgraph_root, Vec::new());


        let subs: Vec<GraphModification> = {
            monomer_graph.possible_substitutions(monomer_idx, monomers_db, true)
		        .into_iter()
                .take(max_subs)
                .map(|entry| GraphModification::Substitute {
		            monomer_idx,
		            mon_db_entry: entry,
		        })
                .collect()
        };

        let next_subgraph_root = subgraph_root + subs.len() + 1;

	    // ===== Substitutions
        for (i, gm) in subs.into_iter().enumerate() {
	        let sub_node_idx = subgraph_root + 1 + i;
            match &gm {
                GraphModification::Substitute { mon_db_entry, .. } => {
                    labels.insert(sub_node_idx, VertexLabel {
			            monomer_code: Some(mon_db_entry.monomer.features.mon_code.clone()),
			            name: mon_db_entry.monomer.features.name.0.clone()
		            });
                },
                _ => unreachable!("expected Substitute"),
            }

            out_edges.get_mut(&subgraph_root)
                .unwrap()
		        .push(Edge {
                    to: sub_node_idx,
                    weight: 0,
                    modification: Some(gm),
                });
            out_edges.insert(sub_node_idx, vec![Edge {
                to: next_subgraph_root,
                weight: 0,
                modification: None,
            }]);
        }

        subgraph_root = next_subgraph_root;
    }

    let final_node_idx = subgraph_root;
    labels.insert(
        final_node_idx,
        VertexLabel{
	        monomer_code: None,
	        name: "FINAL".to_string(),
        }
    );
    out_edges.insert(final_node_idx, Vec::new());

    // Convert HashMaps to Vecs. The keys of the HashMaps are actually continuous 0,1,...,labels.len()-1, so we can just iterate over the keys in order.
    let num_nodes = labels.len();
    debug_assert_eq!(out_edges.len(), num_nodes, "out_edges should have the same number of entries as labels");
    let labels_vec: Vec<VertexLabel> = {
	    (0..num_nodes)
	        .map(|i| labels[&i].clone())
	        .collect()
    };
    let out_edges_vec: Vec<Vec<Edge>> = {
	    (0..num_nodes)
	        .map(|i| out_edges[&i].clone())
	        .collect()
    };

    ModGraph { 
	    nrp_variant_id: monomer_graph.compound_id.clone(),
	    labels: labels_vec,
	    out_edges: out_edges_vec,
	    start: 0,
	    finish: final_node_idx,
    }
}
