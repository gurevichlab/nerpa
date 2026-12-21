use std::path::PathBuf;
use crate::cli::Cli;

#[derive(Clone, Debug)]
pub struct TemplateFreeConfig {
    /// The number of candidates generated for each scaffold -- linear, cyclic or branch-cyclic
    pub num_generated_candidates_per_scaffold: usize,
}

#[derive(Clone, Debug)]
pub struct TemplateBasedConfig {
    /// Maximum number of edits allowed in a structure
    pub max_edits: usize,
    
    /// The number of candidates generated for each number of edits
    pub num_generated_candidates_per_num_edits: usize,
}

#[derive(Clone, Debug)]
pub enum CandidateGenerationConfig {
    TemplateBased(TemplateBasedConfig),
    TemplateFree(TemplateFreeConfig),
}


impl CandidateGenerationConfig {
    /// Config shared by all matches when the old-style flags are used instead of --candidates-tsv
    pub fn from_cli_flags(cli: &Cli) -> Self {
        if cli.de_novo_mode {
            Self::TemplateFree(TemplateFreeConfig {
                num_generated_candidates_per_scaffold: cli
                    .num_generated_candidates_per_scaffold
                    .expect("Clap requires --num-generated-candidates-per-scaffold in de novo mode"),
            })
        } else {
            Self::TemplateBased(TemplateBasedConfig {
                max_edits: cli
                    .max_edits
                    .expect("Clap requires --max-edits in template-based mode"),
                num_generated_candidates_per_num_edits: cli
                    .num_generated_candidates_per_num_edits
                    .expect("Clap requires --num-generated-candidates-per-num-edits in template-based mode"),
            })
        }
    }
}

pub struct DebugConfig {
    /// Whether debug messages are enabled
    pub debug_messages: bool,
    
    /// Whether to write alignments to disk
    pub write_alignments: bool,

    /// Whether to draw HMMs with optimal paths
    pub draw_hmm_opt_paths: bool,

    /// Whether to draw DAGs with optimal paths
    pub draw_hmm_dag_opt_paths: bool,

    /// Whether to draw output variants
    pub draw_output_variants: bool,

    /// Directory to write debug outputs to
    pub out: PathBuf,

    /// Path to Nerpa root dir
    pub nerpa_root: PathBuf,
}

impl DebugConfig {
    pub fn from_cli(cli: &Cli) -> Self {
	    Self {
	        debug_messages: cli.debug_messages,
	        write_alignments: cli.write_alignments,
	        draw_hmm_opt_paths: cli.draw_hmm_opt_paths,
	        draw_hmm_dag_opt_paths: cli.draw_hmm_dag_opt_paths,
	        draw_output_variants: cli.draw_output_variants,
	        out: cli.out.join("debug"),
	        nerpa_root: cli.nerpa_root.clone(),
	    }
    }

    pub fn nerpa_ms_dir(&self) -> PathBuf {
	    self.nerpa_root
	        .join("src")
	        .join("nerpa_ms")
	        .join("nerpa_ms_core")
    }
}

