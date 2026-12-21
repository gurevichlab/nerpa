"""Command-line interface of nerpa_ms.py.

Which matches to process comes either from a TSV table (--candidates-tsv), with
its own mode and parameters per match, or from the shortcut flags
(--nerpa-match-ids + --de-novo-mode + parameters), where all matches share the
same mode. Parameters missing from the shortcut flags fall back to the defaults
in configs/nerpa_ms_config.yaml.
"""
import argparse
from pathlib import Path

import yaml

KAKAPO_MODES = ['no-mod', 'free-mod', 'x-mod', 'two-mod']
NERPA_MS_CONFIG_PATH = Path("configs") / "nerpa_ms_config.yaml"


def load_nerpa_ms_defaults(nerpa_root: Path) -> dict:
    with open(nerpa_root / NERPA_MS_CONFIG_PATH) as config_file:
        return yaml.safe_load(config_file)["defaults"]


def nonnegative_int(value: str) -> int:
    number = int(value)
    if number < 0:
        raise argparse.ArgumentTypeError("expected a non-negative integer")
    return number


def add_input_args(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        '--spectra', type=Path, required=True,
        help="Path to an MGF spectra file or a directory of MGF files",
    )
    parser.add_argument(
        "--nerpa-results", type=Path, required=True,
        help="Path to existing Nerpa results. The run is written into its candidate_generation/ subfolder.",
    )
    parser.add_argument(
        "--run-name",
        help="Name of the run folder (default: built from match IDs, mode and spectra name).",
    )


def add_candidate_generation_args(parser: argparse.ArgumentParser) -> None:
    group = parser.add_argument_group(
        "Candidate generation",
        "Either --candidates-tsv, or --nerpa-match-ids with the mode flags as a shortcut.",
    )
    group.add_argument(
        "--candidates-tsv", type=Path,
        help=("TSV table with columns nerpa_match_id, mode (template-based / de-novo), max_edits, "
              "num_generated_candidates_per_num_edits, num_generated_candidates_per_scaffold. "
              "Cells that don't apply to the row's mode are left empty."),
    )
    group.add_argument(
        "--nerpa-match-ids", "--nerpa-match-ids-for-candidate-generation",
        help='Zero-based indices in the raw Nerpa match output, with inclusive ranges (e.g. "0, 2-4, 5").',
    )
    group.add_argument(
        "--de-novo-mode", action="store_true",
        help="Generate candidates without using the matched NRP as a template.",
    )
    group.add_argument(
        "--max-edits", type=nonnegative_int,
        help="Maximum number of edits allowed in a structure (template-based mode only).",
    )
    group.add_argument(
        "--num-generated-candidates-per-num-edits", type=nonnegative_int,
        help="Number of candidates generated for each edit count (template-based mode only).",
    )
    group.add_argument(
        "--num-generated-candidates-per-scaffold", type=nonnegative_int,
        help="Number of candidates generated for each scaffold (de novo mode only).",
    )


def add_debug_args(parser: argparse.ArgumentParser) -> None:
    group = parser.add_argument_group("Candidate generation debug options")
    group.add_argument("--debug-messages", action="store_true",
                       help="Enable debug messages in the core console and file logs.")
    group.add_argument("--write-alignments", action="store_true",
                       help="Write each generated variant's alignment against the BGC.")
    group.add_argument("--draw-hmm-opt-paths", action="store_true",
                       help="Draw HMMs with optimal paths. Only enable for tiny examples.")
    group.add_argument("--draw-hmm-dag-opt-paths", action="store_true",
                       help="Draw HMMs with DAGs. Only enable for tiny examples.")
    group.add_argument("--draw-output-variants", action="store_true",
                       help="Draw output variants. Only enable for tiny examples.")


def add_report_and_kakapo_args(parser: argparse.ArgumentParser, defaults: dict) -> None:
    parser.add_argument(
        '--max-spectra-matches-per-nerpa-match', type=int, default=5,
        help=("Maximum number of spectrum matches to display in the HTML report per Nerpa match "
              "in template-free mode or per Nerpa match and edit count in template-based mode (default: 5)"),
    )
    parser.add_argument(
        '--kakapo-mode', choices=KAKAPO_MODES, default=defaults["kakapo_mode"],
        help=(
            f"Kakapo modification matching mode (default: {defaults['kakapo_mode']}). "
            "Choices: no-mod (unmodified only), "
            "free-mod (single modification on any monomer), "
            "x-mod (single modification only on X monomers), "
            "two-mod (known modification on base monomer + residual on X monomer)."
        ),
    )


def check_tsv_args(parser: argparse.ArgumentParser, args: argparse.Namespace) -> None:
    shortcut_flags_given = (
        args.nerpa_match_ids is not None
        or args.de_novo_mode
        or args.max_edits is not None
        or args.num_generated_candidates_per_num_edits is not None
        or args.num_generated_candidates_per_scaffold is not None
    )
    if shortcut_flags_given:
        parser.error("--candidates-tsv conflicts with --nerpa-match-ids and the mode/parameter flags")


def fill_shortcut_args(parser: argparse.ArgumentParser, args: argparse.Namespace, defaults: dict) -> None:
    """Check the shortcut flags and fill missing parameters from the config defaults."""
    if args.nerpa_match_ids is None:
        parser.error("either --candidates-tsv or --nerpa-match-ids is required")

    if args.de_novo_mode:
        if args.max_edits is not None or args.num_generated_candidates_per_num_edits is not None:
            parser.error("--de-novo-mode conflicts with --max-edits and --num-generated-candidates-per-num-edits")
        if args.num_generated_candidates_per_scaffold is None:
            args.num_generated_candidates_per_scaffold = defaults["num_generated_candidates_per_scaffold"]
    else:
        if args.num_generated_candidates_per_scaffold is not None:
            parser.error("--num-generated-candidates-per-scaffold requires --de-novo-mode")
        if args.max_edits is None:
            args.max_edits = defaults["max_edits"]
        if args.num_generated_candidates_per_num_edits is None:
            args.num_generated_candidates_per_num_edits = defaults["num_generated_candidates_per_num_edits"]


def parse_args(nerpa_root: Path) -> argparse.Namespace:
    defaults = load_nerpa_ms_defaults(nerpa_root)
    parser = argparse.ArgumentParser(description="Run NERPA-MS pipeline")
    add_input_args(parser)
    add_candidate_generation_args(parser)
    add_debug_args(parser)
    add_report_and_kakapo_args(parser, defaults)

    args = parser.parse_args()
    if args.candidates_tsv is not None:
        check_tsv_args(parser, args)
    else:
        fill_shortcut_args(parser, args, defaults)

    args.nerpa_results = args.nerpa_results.resolve()
    args.spectra = args.spectra.resolve()
    return args
