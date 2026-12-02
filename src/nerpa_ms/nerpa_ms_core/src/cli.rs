use std::path::PathBuf;

use clap::Parser;

#[derive(Debug, Parser)]
#[command(name = "hmm_dag_top_paths_per_weight")]
pub struct Cli {
    /// Path to Nerpa results
    #[arg(long)]
    pub nerpa_results: PathBuf,

    /// Nerpa match IDs to check, using 0-based indices and inclusive ranges (for example: "1, 2-4, 6")
    ///
    /// When provided, this overrides --max-nerpa-matches and --min-nerpa-score.
    #[arg(long)]
    pub nerpa_match_ids: String,

    /// Generate candidates without using the matched NRP as a template
    #[arg(
        long,
        conflicts_with_all = ["max_edits", "num_variants_per_num_edits"],
        requires = "num_variants_per_scaffold"
    )]
    pub de_novo_mode: bool,

    /// Maximum number of edits allowed in a structure
    #[arg(long, required_unless_present = "de_novo_mode")]
    pub max_edits: Option<usize>,

    /// Number of variants generated for each edit count
    #[arg(long, required_unless_present = "de_novo_mode")]
    pub num_variants_per_num_edits: Option<usize>,

    /// Number of variants generated for each scaffold
    #[arg(long, requires = "de_novo_mode")]
    pub num_variants_per_scaffold: Option<usize>,

    /// Output JSON path
    #[arg(long)]
    pub out: PathBuf,

    /// Path to a JSON file with the monomers database
    #[arg(long)]
    pub monomers_db_json: PathBuf,

    /// Path to root Nerpa dir
    #[arg(long)]
    pub nerpa_root: PathBuf,

    /// Draw HMMs with optimal paths. Careful: only enable for tiny examples
    #[arg(long)]
    pub draw_hmm_opt_paths: bool,

    /// Draw HMMs with DAGs. Careful: only enable for tiny examples
    #[arg(long)]
    pub draw_hmm_dag_opt_paths: bool,

    /// Enable debug messages in both console and file logging
    #[arg(long)]
    pub debug_messages: bool,

    /// Write alignment against BGC for each generated NRP variant
    #[arg(long)]
    pub write_alignments: bool,

    /// Draw output variants. Careful: only enable for tiny examples
    #[arg(long)]
    pub draw_output_variants: bool,
    
}
