use std::path::PathBuf;

use clap::Parser;

#[derive(Debug, Parser)]
#[command(name = "hmm_dag_top_paths_per_weight")]
pub struct Cli {
    /// Path to Nerpa results
    #[arg(long)]
    pub nerpa_results: PathBuf,

    /// TSV table with one row per Nerpa match and its own candidate generation parameters.
    /// Columns: nerpa_match_id, mode (template-based / de-novo), max_edits,
    /// num_generated_candidates_per_num_edits, num_generated_candidates_per_scaffold.
    /// Cells that don't apply to the row's mode are left empty.
    #[arg(
        long,
        required_unless_present = "nerpa_match_ids",
        conflicts_with_all = [
            "nerpa_match_ids", "de_novo_mode", "max_edits",
            "num_generated_candidates_per_num_edits", "num_generated_candidates_per_scaffold",
        ]
    )]
    pub candidates_tsv: Option<PathBuf>,

    /// Shortcut for --candidates-tsv: Nerpa match IDs using 0-based indices and inclusive ranges
    /// (for example: "1, 2-4, 6"), all processed with the same mode and parameters
    #[arg(long)]
    pub nerpa_match_ids: Option<String>,

    /// Generate candidates without using the matched NRP as a template
    #[arg(
        long,
        requires = "nerpa_match_ids",
        conflicts_with_all = ["max_edits", "num_generated_candidates_per_num_edits"],
        requires = "num_generated_candidates_per_scaffold"
    )]
    pub de_novo_mode: bool,

    /// Maximum number of edits allowed in a structure
    #[arg(long, required_unless_present_any = ["de_novo_mode", "candidates_tsv"])]
    pub max_edits: Option<usize>,

    /// Number of candidates generated for each edit count
    #[arg(long, required_unless_present_any = ["de_novo_mode", "candidates_tsv"])]
    pub num_generated_candidates_per_num_edits: Option<usize>,

    /// Number of candidates generated for each scaffold
    #[arg(long, requires = "de_novo_mode")]
    pub num_generated_candidates_per_scaffold: Option<usize>,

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
