use crate::data_types::{bonds::{BindingSiteType, BindingSitesProfile, Bond, BondSide, BondsByBSType}, parsed_rban_record::Chirality};
use anyhow::Result;
use itertools::Itertools;

use crate::data_types::monomer_codes_table::MonomerCodesTable;
use crate::data_types::special_residues::SpecialResidues;
use crate::data_types::parsed_rban_record::{
	MonomerInfo, NerpaCoreResidue, NorineMonomerName, Parsed_rBAN_Record,
};
use serde::{Deserialize, Serialize};
use std::{cmp::Reverse, collections::HashMap, path::{Path, PathBuf}};

use super::{common_types::MonomerIdx, monomer_graph::Monomer};

#[derive(Debug, Clone, PartialEq, Eq, Deserialize, Serialize)]
pub struct MonomerOrigin {
	pub compound_id: String,
	pub monomer_name: NorineMonomerName,
	pub monomer_idx: MonomerIdx,
}

#[derive(Debug, Clone, PartialEq, Eq, Deserialize, Serialize)]
pub struct MonomersDB_Entry {
	pub monomer_origin: MonomerOrigin,
	pub monomer: Monomer,
	pub bonds_by_bs: BondsByBSType,
}


pub type MonomersDB = HashMap<BindingSitesProfile, Vec<MonomersDB_Entry>>;

pub fn create_monomers_db_unfiltered(
	rban_records: &[Parsed_rBAN_Record],
	codes_table: &MonomerCodesTable,
) -> Result<MonomersDB> {
	let mut entries_by_bs: MonomersDB = HashMap::new();
	for record in rban_records {
		// record.monomers is a HashMap, so walk it in index order -- otherwise
		// every step downstream (which entry wins a tie, which one an override
		// picks, what order entries land in) depends on hash iteration order.
		for (mon_idx, mon_info) in record.monomers.iter().sorted_by_key(|(idx, _)| **idx) {
			let bonds_by_bs = record.bonds_for_monomer(*mon_idx);
			let bs_profile = BindingSitesProfile::new(
				bonds_by_bs
					.iter()
					.map(|(bs, _bond)| bs.clone())
					.collect::<Vec<BindingSiteType>>(),
			);
			let monomer: Monomer = {
				let mut mon = Monomer::from_rban_record(record, *mon_idx);
				// These monomers get transplanted into other compounds, so the
				// stereochemistry of whatever structure we cut them out of
				// carries no meaning. Drop it.
				mon.features.chirality = Chirality::UNKNOWN;
				// Recompute the code only AFTER clearing the chirality, since
				// the code encodes it. (The code the source record carries was
				// assigned by whatever codes table was current back then, so it
				// isn't trustworthy either way.)
				mon.features.mon_code = codes_table.code_for_features(&mon.features)?;
				mon
			};
			let entry = MonomersDB_Entry {
				monomer,
				bonds_by_bs: BondsByBSType::new(bonds_by_bs),
				monomer_origin: MonomerOrigin {
					compound_id: record.compound_id.clone(),
					monomer_idx: *mon_idx,
					monomer_name: mon_info.name.clone(),
				},
			};
			entries_by_bs.entry(bs_profile).or_default().push(entry);
		}
	}
	Ok(entries_by_bs)
}

fn filter_db_entries(
	entries: &[MonomersDB_Entry],
	special_residues: &SpecialResidues,
) -> Vec<MonomersDB_Entry> {
	// 1. Discard all entries with is_pks_hybrid==true or unknown nerpa_core
	// 2. Group entries by (monomer.nerpa_core, monomer.methylated) pair
	// 3. For each group, keep only the entry with the shortest monomer.name,
	//    breaking ties on name, then on where the monomer came from. The origin
	//    is what makes the key total: the same residue often turns up twice in
	//    one compound under the same name, and without it the winner came down
	//    to hash iteration order.
	let mut groups: HashMap<(NerpaCoreResidue, bool), Vec<&MonomersDB_Entry>> = HashMap::new();
	entries
		.iter()
		.filter(|entry| {
			!entry.monomer.features.is_pks_hybrid
				&& special_residues.is_proper_residue(&entry.monomer.features.nerpa_core)
		})
		.for_each(|entry| {
			let key = (
				entry.monomer.features.nerpa_core.clone(),
				entry.monomer.features.methylated,
			);
			groups.entry(key).or_default().push(entry);
		});

	let mut result: Vec<MonomersDB_Entry> = Vec::new();

	for (_key, group_entries) in groups {
		let group_repr = {
			group_entries
				.iter()
				.min_by_key(|entry| entry_preference_key(entry))
				.unwrap()
		};

		result.push((*group_repr).clone());
	}

	// groups is a HashMap, so fix the order of the entries we hand back too.
	result.sort_by(|left, right| entry_preference_key(left).cmp(&entry_preference_key(right)));
	result
}

/// Ranks the candidates for one (residue, methylation) slot. Shortest name
/// first, then alphabetical, then by origin so the key is total.
fn entry_preference_key(entry: &MonomersDB_Entry) -> (usize, &str, &str, MonomerIdx) {
	(
		entry.monomer.features.name.0.len(),
		entry.monomer.features.name.0.as_str(),
		entry.monomer_origin.compound_id.as_str(),
		entry.monomer_origin.monomer_idx,
	)
}

/// Builds the broad base layer of the database from a structure collection such
/// as PNRPDB2. Curated replacements are laid over it separately, see
/// `monomers_overrides`.
pub fn create_base_monomers_db(
	base_rban_records: &[Parsed_rBAN_Record],
	codes_table: &MonomerCodesTable,
	special_residues: &SpecialResidues,
) -> Result<HashMap<BindingSitesProfile, Vec<MonomersDB_Entry>>> {
	let unfiltered_db = create_monomers_db_unfiltered(base_rban_records, codes_table)?;
	Ok(unfiltered_db
		.into_iter()
		.map(|(bs_profile, entries)| {
			(bs_profile, filter_db_entries(&entries, special_residues))
		})
		.collect())
}

pub fn load_monomers_db(monomers_db_json: &Path) -> Result<MonomersDB> {
	let json_str = std::fs::read_to_string(monomers_db_json).unwrap_or_else(|e| {
		panic!(
			"Failed to read rBAN records JSON file {:?}: {}",
			monomers_db_json, e
		)
	});
	serde_json::from_str(&json_str).map_err(Into::into)
}

impl Monomer {
	pub fn shift_atom_ids(&mut self, shift: u32) {
		self.atoms.iter_mut().for_each(|atom| atom.id.0 += shift);
		self.atomic_bonds.iter_mut().for_each(|edge| {
			edge.atom_ids.0 .0 += shift;
			edge.atom_ids.1 .0 += shift;
		});
	}
}

impl MonomersDB_Entry {
	pub fn get_monomer_idx(&self) -> MonomerIdx {
			let (bs, bond) = self.bonds_by_bs.iter().next().unwrap_or_else(|| {
				panic!(
						"MonomersDB_Entry has no bonds, cannot determine monomer idx",
				)
			});
			match bs.side {
				BondSide::Left => bond.monomers.0,
				BondSide::Right => bond.monomers.1,
			}
	}

	pub fn set_monomer_idx(&mut self, new_idx: MonomerIdx) {
			let new_bonds_by_bs = self.bonds_by_bs.iter()
				.map(|(bs, bond)| {
						let mut new_bond = bond.clone();
						match bs.side {
							BondSide::Left => {
									new_bond.monomers.0 = new_idx;
									new_bond.monomers.1 = MonomerIdx(bond.monomers.1.0 + new_idx.0 + 1); // shift the other monomer idx to avoid collisions with the new_idx
							},
							BondSide::Right => {
									new_bond.monomers.1 = new_idx;
									new_bond.monomers.0 = MonomerIdx(bond.monomers.0.0 + new_idx.0 + 1); // shift the other monomer idx to avoid collisions with the new_idx
							},
						}
						(bs.clone(), new_bond)
				})
				.collect();

			self.bonds_by_bs = BondsByBSType::new(new_bonds_by_bs);
	}

	pub fn shift_atom_ids(&mut self, shift: u32) {
			self.monomer.shift_atom_ids(shift);
			self.bonds_by_bs = {
				let mut shifted_bonds = Vec::new();
					for (bs, bond) in self.bonds_by_bs.iter() {
						let mut shifted_bond = bond.clone();
						shifted_bond.shift_atom_ids(shift);
						shifted_bonds.push((bs.clone(), shifted_bond));
					}
				BondsByBSType::new(shifted_bonds)
			};
	}
}

pub fn get_entry_by_profile_and_name<'a>(
	monomers_db: &'a MonomersDB,
	profile: &BindingSitesProfile,
	name: &NorineMonomerName,
) -> Option<&'a MonomersDB_Entry> {
	monomers_db.get(profile).and_then(|entries| {
		entries
			.iter()
			.find(|entry| entry.monomer.features.name == *name)
	})
}


