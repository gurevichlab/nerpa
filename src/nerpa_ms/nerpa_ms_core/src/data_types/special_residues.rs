#![allow(non_snake_case, non_camel_case_types)]

//! The "residues" that aren't real amino acids, read from Nerpa's configs.
//!
//! These used to be string literals in both the Python and the Rust code. They
//! now live in `configs/monomers_config.yaml`, which is also what
//! `configs/monomer_codes.tsv` is generated from, so the two can't drift apart.

use std::path::{Path, PathBuf};

use anyhow::{Context, Result};
use serde::Deserialize;

use crate::data_types::parsed_rban_record::NerpaCoreResidue;

/// Path of the config relative to the Nerpa root directory.
pub const MONOMERS_CONFIG_RELATIVE_PATH: &str = "configs/monomers_config.yaml";

pub fn monomers_config_path(nerpa_root: &Path) -> PathBuf {
    nerpa_root.join(MONOMERS_CONFIG_RELATIVE_PATH)
}

/// The in-tree config, for development binaries that are always run from a
/// checkout and have no --nerpa-root of their own.
pub fn default_monomers_config_path() -> PathBuf {
    // CARGO_MANIFEST_DIR is <nerpa root>/src/nerpa_ms/nerpa_ms_core
    let nerpa_root = Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .nth(3)
        .expect("the crate should live three levels below the Nerpa root");
    monomers_config_path(nerpa_root)
}

#[derive(Debug, Clone, Deserialize)]
pub struct SpecialResidues {
    pub unknown: NerpaCoreResidue,
    pub not_nrps: NerpaCoreResidue,
    pub pks: NerpaCoreResidue,
}

#[derive(Debug, Deserialize)]
struct MonomersConfig {
    special_residues: SpecialResidues,
}

impl SpecialResidues {
    pub fn load(monomers_config_yaml: &Path) -> Result<Self> {
        let text = std::fs::read_to_string(monomers_config_yaml)
            .with_context(|| format!("Could not read {}", monomers_config_yaml.display()))?;
        let config: MonomersConfig = serde_yaml::from_str(&text).with_context(|| {
            format!("Could not parse special_residues from {}",
                    monomers_config_yaml.display())
        })?;
        Ok(config.special_residues)
    }

    pub fn is_special(&self, residue: &NerpaCoreResidue) -> bool {
        *residue == self.unknown || *residue == self.not_nrps || *residue == self.pks
    }

    /// A real amino acid, i.e. something an A domain could incorporate.
    pub fn is_proper_residue(&self, residue: &NerpaCoreResidue) -> bool {
        !self.is_special(residue)
    }
}
