import shutil
from typing import List, Literal
import argparse
from pathlib import Path
from nerpa import main as nerpa_main
from src.config import load_config as load_nerpa_config
from src.pipeline.logging.logger import LoggingConfig, NerpaLogger
from src.pipeline.command_line_args_helper import build_cmdline_args_parser as build_nerpa_args_parser
from src.rban_parsing.rban_parser import Parsed_rBAN_Record
from src.antismash_parsing.bgc_variant_types import (
    BGC_Variant,
    BGC_Variants_Info,
    BGC_Variant_ID,
)
from src.rban_parsing.nrp_variant_types import (
    NRP_Variant,
    NRP_Variants_Info,
    NRP_Variant_ID,
)
from src.build_output.html_reporter import HTMLReportConfig, SpectraMatchesFilteringConfig, create_html_report
from src.matching.match_type import Match
from src.monomer_names_helper.monomer_names_helper import MonomerNamesHelper
from src.config import load_monomer_names_helper, load_config
import subprocess
import yaml

def nonnegative_int(value: str) -> int:
    number = int(value)
    if number < 0:
        raise argparse.ArgumentTypeError("expected a non-negative integer")
    return number


def parse_args() -> argparse.Namespace:
    # Detect if nerpa_results are provided before constructing the complete argument parser.
    prelim_parser = argparse.ArgumentParser(add_help=False)
    prelim_parser.add_argument("--nerpa-results", type=Path)
    prelim_args, _unknown_args = prelim_parser.parse_known_args()
    use_existing_results: bool = prelim_args.nerpa_results is not None

    parent_parsers: list[argparse.ArgumentParser] = []
    if not use_existing_results:
        nerpa_default_config = load_nerpa_config()
        parent_parsers.append(
            build_nerpa_args_parser(nerpa_default_config, add_help=False)
        )

    nerpa_ms_parser = argparse.ArgumentParser(
        description="Run NERPA-MS pipeline",
        parents=parent_parsers,
        add_help=True,
    )

    if use_existing_results:
        nerpa_ms_parser.add_argument(
            "--output-dir",
            type=Path,
            required=True,
            help="Directory in which to write NERPA-MS results",
        )
    nerpa_ms_parser.add_argument(
        '--spectra',
        type=Path,
        required=True,
        help="Path to an MGF spectra file or a directory of MGF files"
    )
    nerpa_ms_parser.add_argument(
        "--nerpa-results",
        type=Path,
        help="Path to existing Nerpa results. If omitted, run Nerpa first.",
    )
    candidate_group = nerpa_ms_parser.add_argument_group("Candidate generation")
    candidate_group.add_argument(
        "--nerpa-match-ids", "--nerpa-match-ids-for-candidate-generation",
        required=True,
        help='Zero-based indices in the raw Nerpa match output, with inclusive ranges (e.g. "0, 2-4, 5").',
    )
    candidate_group.add_argument(
        "--de-novo-mode", action="store_true",
        help="Generate candidates without using the matched NRP as a template.",
    )
    candidate_group.add_argument(
        "--max-edits", type=nonnegative_int,
        help="Maximum number of edits allowed in a structure (template-based mode only).",
    )
    candidate_group.add_argument(
        "--num-variants-per-num-edits", type=nonnegative_int,
        help="Number of variants generated for each edit count (template-based mode only).",
    )
    candidate_group.add_argument(
        "--num-variants-per-scaffold", type=nonnegative_int,
        help="Number of variants generated for each scaffold (de novo mode only).",
    )
    debug_group = nerpa_ms_parser.add_argument_group("Candidate generation debug options")
    debug_group.add_argument("--debug-messages", action="store_true",
                             help="Enable debug messages in the core console and file logs.")
    debug_group.add_argument("--write-alignments", action="store_true",
                             help="Write each generated variant's alignment against the BGC.")
    debug_group.add_argument("--draw-hmm-opt-paths", action="store_true",
                             help="Draw HMMs with optimal paths. Only enable for tiny examples.")
    debug_group.add_argument("--draw-hmm-dag-opt-paths", action="store_true",
                             help="Draw HMMs with DAGs. Only enable for tiny examples.")
    debug_group.add_argument("--draw-output-variants", action="store_true",
                             help="Draw output variants. Only enable for tiny examples.")
    nerpa_ms_parser.add_argument(
        '--max-spectra-matches-per-nerpa-match',
        type=int,
        help=("Maximum number of spectrum matches to display in the HTML report per Nerpa match "
              "in template-free mode or per Nerpa match and edit count in template-based mode (default: 5)"),
        default=5
    )
    nerpa_ms_parser.add_argument(
        '--kakapo-mode',
        help=(
            "Kakapo modification matching mode (default: free-mod). "
            "Choices: no-mod (unmodified only), "
            "free-mod (single modification on any monomer), "
            "x-mod (single modification only on X monomers), "
            "two-mod (known modification on base monomer + residual on X monomer)."
        ),
        choices=['no-mod', 'free-mod', 'x-mod', 'two-mod'],
        default='free-mod'
    )

    args = nerpa_ms_parser.parse_args()

    if args.de_novo_mode:
        if args.max_edits is not None or args.num_variants_per_num_edits is not None:
            nerpa_ms_parser.error("--de-novo-mode conflicts with --max-edits and --num-variants-per-num-edits")
        if args.num_variants_per_scaffold is None:
            nerpa_ms_parser.error("--de-novo-mode requires --num-variants-per-scaffold")
    else:
        if args.num_variants_per_scaffold is not None:
            nerpa_ms_parser.error("--num-variants-per-scaffold requires --de-novo-mode")
        if args.max_edits is None or args.num_variants_per_num_edits is None:
            nerpa_ms_parser.error("template-based mode requires --max-edits and --num-variants-per-num-edits")

    if args.output_dir is None:
        args.output_dir = load_nerpa_config(args).output_config.main_out_dir
    args.output_dir = args.output_dir.resolve()
    args.spectra = args.spectra.resolve()

    return args


def run_command(
        command: list[str],
        log: NerpaLogger,
        cwd: Path | None = None,
) -> None:
    log.info(f"\nRunning in {cwd or Path.cwd()}:\n  {' '.join(command)}")

    process = subprocess.Popen(
        command,
        cwd=cwd,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
    )
    if process.stdout is None:
        raise RuntimeError("Failed to capture subprocess output")

    for line in process.stdout:
        log.info(line.rstrip(), indent=1)

    return_code = process.wait()
    if return_code != 0:
        raise subprocess.CalledProcessError(return_code, command)


def nerpa_ms_core(
        nerpa_root: Path,
        nerpa_results: Path,
        output_dir: Path,
        log: NerpaLogger,
        *,
        nerpa_match_ids: str,
        de_novo_mode: bool = False,
        max_edits: int | None = None,
        num_variants_per_num_edits: int | None = None,
        num_variants_per_scaffold: int | None = None,
        debug_messages: bool = False,
        write_alignments: bool = False,
        draw_hmm_opt_paths: bool = False,
        draw_hmm_dag_opt_paths: bool = False,
        draw_output_variants: bool = False,
) -> None:
    nerpa_ms_root = (
        nerpa_root
        / 'src'
        / 'nerpa_ms'
        / 'nerpa_ms_core'
    )

    command = [
        'cargo',  'run',
        '--bin', 'nerpa_ms_core', '--',
        '--nerpa-results', str(nerpa_results),
        "--nerpa-match-ids", nerpa_match_ids,
        '--out', str(output_dir),
        '--monomers-db-json', str(nerpa_ms_root / 'data/monomers_db.json'),
        '--nerpa-root', str(nerpa_root),
    ]
    if de_novo_mode:
        command.append("--de-novo-mode")
    for flag, value in (
        ("--max-edits", max_edits),
        ("--num-variants-per-num-edits", num_variants_per_num_edits),
        ("--num-variants-per-scaffold", num_variants_per_scaffold),
    ):
        if value is not None:
            command.extend([flag, str(value)])
    for flag, enabled in (
        ("--debug-messages", debug_messages),
        ("--write-alignments", write_alignments),
        ("--draw-hmm-opt-paths", draw_hmm_opt_paths),
        ("--draw-hmm-dag-opt-paths", draw_hmm_dag_opt_paths),
        ("--draw-output-variants", draw_output_variants),
    ):
        if enabled:
            command.append(flag)

    run_command(command, log=log, cwd=nerpa_ms_root)


def nerpa_ms_varquest(
        nerpa_root: Path,
        nerpa_ms_core_results_dir: Path,
        spectra_path: Path,
        output_dir: Path,
        log: NerpaLogger,
        mode: Literal['no-mod', 'free-mod', 'x-mod', 'two-mod'] = 'free-mod'
) -> None:
    # with open(nerpa_ms_core_results_dir / "nerpa-ms-output.json", 'r') as f:
    #     nerpa_ms_core_results = json.load(f)

    # generated_candidates: List[dict] = [
    #     candidate
    #     for _nerpa_match_id, candidates_for_match in nerpa_ms_core_results.items()
    #     for candidate in candidates_for_match['new_variants'].values()
    # ]

    # generated_candidates_path = nerpa_ms_core_results_dir / "nerpa-ms-output--flattened.json"
    # with open(generated_candidates_path, 'w') as f:
    #     json.dump(
    #         generated_candidates,
    #         f,
    #         indent=2
    #     )

    kakapo_exec: Path = nerpa_root / "envs" / "kakapo" / "bin" / "kakapo"
    generated_candidates_path = nerpa_ms_core_results_dir / "nerpa-ms-output.json"

    command = [
        str(kakapo_exec),
        '-s', str(spectra_path),
        '-str', str(generated_candidates_path),
        '-o', str(output_dir),
        '-f', 'json',
        '-m', mode
    ]
    run_command(command, log=log)


def load_bgc_variants_info(nerpa_results: Path) -> BGC_Variants_Info:
    bgc_variants_path = (
        nerpa_results
        / "preprocessed_input"
        / "BGC_variants.yaml"
    )
    with open(bgc_variants_path, 'r') as f:
        bgc_variants = [BGC_Variant.from_dict(bgc_dict) for bgc_dict in yaml.safe_load(f)]

    bgc_representatives_path = (
        nerpa_results
        / "preprocessed_input"
        / "BGC_representatives.yaml"
    )
    with open(bgc_representatives_path, 'r') as f:
        bgc_representatives_data = yaml.safe_load(f)
    bgc_id_to_repr_id = {
        BGC_Variant_ID.from_dict(item['bgc_id']):
        BGC_Variant_ID.from_dict(item['representative_id'])
        for item in bgc_representatives_data
    }

    return BGC_Variants_Info(
        bgc_variants=bgc_variants,
        bgc_id_to_repr_id=bgc_id_to_repr_id
    )


def load_nrp_variants_info(nerpa_results: Path) -> NRP_Variants_Info:
    parsed_rban_records_path = (
        nerpa_results
        / "preprocessed_input"
        / "parsed_rban_records.yaml"
    )
    with open(parsed_rban_records_path, 'r') as f:
        parsed_rban_records = [Parsed_rBAN_Record.from_dict(record) for record in yaml.safe_load(f)]

    nrp_variants_path = (
        nerpa_results
        / "preprocessed_input"
        / "NRP_variants.yaml"
    )
    with open(nrp_variants_path, 'r') as f:
        nrp_variants = [NRP_Variant.from_dict(record) for record in yaml.safe_load(f)]

    nrp_representatives_path = (
        nerpa_results
        / "preprocessed_input"
        / "NRP_representatives.yaml"
    )
    with open(nrp_representatives_path, 'r') as f:
        nrp_representatives_data = yaml.safe_load(f)
    nrp_id_to_repr_id = {
        NRP_Variant_ID(*item['nrp_id']):
        NRP_Variant_ID(*item['representative_id'])
        for item in nrp_representatives_data
    }

    return NRP_Variants_Info(
        nrp_variants=nrp_variants,
        rban_records=parsed_rban_records,
        nrp_id_to_repr_id=nrp_id_to_repr_id
    )


def load_matches(nerpa_results: Path) -> list[Match]:
    matches_path = (
        nerpa_results
        / "matches_details"
        / "matches.yaml"
    )
    with open(matches_path, 'r') as f:
        matches_data = yaml.safe_load(f)
    matches = [Match.from_dict(match_dict) for match_dict in matches_data]
    return matches

        
def build_html_report(
        nerpa_root: Path,
        nerpa_results: Path,
        nerpa_ms_core_results: Path,
        nerpa_ms_varquest_results: Path,
        monomer_names_helper: MonomerNamesHelper,
        spectra_matches_filterin_config: SpectraMatchesFilteringConfig | None = None,
        template_free: bool = False,
        spectra_path: Path | None = None,
) -> None:
   cfg = HTMLReportConfig(
       main_out_dir=nerpa_results,
       nerpa_root=nerpa_root,
       mode='nerpa-ms',
       generated_candidate_nrps_path=nerpa_ms_core_results / "nerpa-ms-output.json",
       mass_spec_matching_results_dir=nerpa_ms_varquest_results,
       spectra=spectra_path,
       spectra_matches_filtering_config=spectra_matches_filterin_config,
       template_free=template_free,
   )
   bgc_variants_info = load_bgc_variants_info(nerpa_results)
   nrp_variants_info = load_nrp_variants_info(nerpa_results)
   matches = load_matches(nerpa_results)

   create_html_report(
        bgc_variants_info=bgc_variants_info,
        nrp_variants_info=nrp_variants_info,
        matches=matches,
        cfg=cfg,
        monomer_names_helper=monomer_names_helper,
        debug_output=False,
    )
    

def get_monomer_names_helper() -> MonomerNamesHelper:
    cfg = load_config()
    return load_monomer_names_helper(
        cfg.monomers_config,
        cfg.nerpa_dir
    )
       
def main() -> int:
    nerpa_root = Path(__file__).parent.resolve()
    args = parse_args()

    if args.nerpa_results is None:
        nerpa_main(args=args)
    else:
        if args.output_dir.exists():
            shutil.rmtree(args.output_dir)

        shutil.copytree(args.nerpa_results, args.output_dir)

    logging_config = LoggingConfig(
        cfg={
            "log_file": "nerpa_ms.log",
            "warnings_file": "nerpa_ms_warnings.log",
            "stdout_log_level": "INFO",
        },
        nerpa_dir=nerpa_root,
        main_out_dir=args.output_dir,
    )
    log = NerpaLogger(logging_config)
    log.start()

    try:
        if args.nerpa_results is not None:
            log.info(f"Copied Nerpa results from: {args.nerpa_results}")

        nerpa_ms_core_out = args.output_dir / "nerpa_ms_results"
        nerpa_ms_core(
            nerpa_root=nerpa_root,
            nerpa_results=args.output_dir,
            output_dir=nerpa_ms_core_out,
            log=log,
            nerpa_match_ids=args.nerpa_match_ids,
            de_novo_mode=args.de_novo_mode,
            max_edits=args.max_edits,
            num_variants_per_num_edits=args.num_variants_per_num_edits,
            num_variants_per_scaffold=args.num_variants_per_scaffold,
            debug_messages=args.debug_messages,
            write_alignments=args.write_alignments,
            draw_hmm_opt_paths=args.draw_hmm_opt_paths,
            draw_hmm_dag_opt_paths=args.draw_hmm_dag_opt_paths,
            draw_output_variants=args.draw_output_variants,
        )

        nerpa_ms_varquest_out = args.output_dir / "nerpa_ms_varquest_results"
        nerpa_ms_varquest(
            nerpa_root=nerpa_root,
            nerpa_ms_core_results_dir=nerpa_ms_core_out,
            spectra_path=args.spectra,
            output_dir=nerpa_ms_varquest_out,
            log=log,
            mode=args.kakapo_mode,
        )
        log.info(f"Nerpa-MS results written to: {nerpa_ms_varquest_out}")

        monomer_names_helper = get_monomer_names_helper()
        spectra_matches_filtering_config = SpectraMatchesFilteringConfig(
            max_spectra_matches_per_nerpa_match=None,
            max_spectra_matches_per_nrp_candidate=1
        )
        build_html_report(
            nerpa_root=nerpa_root,
            nerpa_results=args.output_dir,
            nerpa_ms_core_results=nerpa_ms_core_out,
            nerpa_ms_varquest_results=nerpa_ms_varquest_out,
            monomer_names_helper=monomer_names_helper,
            spectra_matches_filterin_config=spectra_matches_filtering_config,
            template_free=args.de_novo_mode,
            spectra_path=args.spectra,
        )
    except Exception:
        log.exception("Nerpa-MS failed")
        return 1
    finally:
        log.finish()

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
