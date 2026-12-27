from typing import List, Literal
import argparse
from src.nerpa_ms.cli import parse_args
from pathlib import Path
from src.pipeline.logging.logger import LoggingConfig, NerpaLogger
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
import json
import yaml
from src.nerpa_ms import candidate_generation_runs as runs
from src.nerpa_ms import candidates_tsv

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
        candidates_tsv: Path | None = None,
        nerpa_match_ids: str | None = None,
        de_novo_mode: bool = False,
        max_edits: int | None = None,
        num_generated_candidates_per_num_edits: int | None = None,
        num_generated_candidates_per_scaffold: int | None = None,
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

    # Built once by install_nerpa_ms.sh, not on every run
    nerpa_ms_core_binary = nerpa_ms_root / 'target' / 'release' / 'nerpa_ms_core'
    if not nerpa_ms_core_binary.is_file():
        raise FileNotFoundError(
            f'Nerpa-MS core binary not found at {nerpa_ms_core_binary}. '
            'Run install_nerpa_ms.sh first.'
        )

    command = [
        str(nerpa_ms_core_binary),
        '--nerpa-results', str(nerpa_results),
        '--out', str(output_dir),
        '--monomers-db-json', str(nerpa_ms_root / 'data/monomers_db.json'),
        '--nerpa-root', str(nerpa_root),
    ]
    if de_novo_mode:
        command.append("--de-novo-mode")
    for flag, value in (
        ("--candidates-tsv", candidates_tsv),
        ("--nerpa-match-ids", nerpa_match_ids),
        ("--max-edits", max_edits),
        ("--num-generated-candidates-per-num-edits", num_generated_candidates_per_num_edits),
        ("--num-generated-candidates-per-scaffold", num_generated_candidates_per_scaffold),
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
        / "BGC_variants.json"
    )
    with open(bgc_variants_path, 'r') as f:
        bgc_variants = [BGC_Variant.from_dict(bgc_dict) for bgc_dict in json.load(f)]

    bgc_representatives_path = (
        nerpa_results
        / "preprocessed_input"
        / "BGC_representatives.json"
    )
    with open(bgc_representatives_path, 'r') as f:
        bgc_representatives_data = json.load(f)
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
        / "parsed_rban_records.json"
    )
    with open(parsed_rban_records_path, 'r') as f:
        parsed_rban_records = [Parsed_rBAN_Record.from_dict(record) for record in json.load(f)]

    nrp_variants_path = (
        nerpa_results
        / "preprocessed_input"
        / "NRP_variants.json"
    )
    with open(nrp_variants_path, 'r') as f:
        nrp_variants = [NRP_Variant.from_dict(record) for record in json.load(f)]

    nrp_representatives_path = (
        nerpa_results
        / "preprocessed_input"
        / "NRP_representatives.json"
    )
    with open(nrp_representatives_path, 'r') as f:
        nrp_representatives_data = json.load(f)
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
        / "matches.json"
    )
    with open(matches_path, 'r') as f:
        matches_data = json.load(f)
    matches = [Match.from_dict(match_dict) for match_dict in matches_data]
    return matches

        
def path_from_nerpa_output_config(nerpa_results: Path, key: str) -> Path:
    """Looks up a path in the output config copy Nerpa saved in its results."""
    output_config_path = nerpa_results / "configs" / "output_config.yaml"
    output_config = yaml.safe_load(output_config_path.read_text())
    return nerpa_results / output_config[key]


def build_html_report(
        nerpa_root: Path,
        nerpa_results: Path,
        report_out_dir: Path,
        nerpa_ms_core_results: Path,
        nerpa_ms_varquest_results: Path,
        monomer_names_helper: MonomerNamesHelper,
        spectra_matches_filterin_config: SpectraMatchesFilteringConfig | None = None,
        spectra_path: Path | None = None,
) -> None:
   cfg = HTMLReportConfig(
       main_out_dir=nerpa_results,
       report_out_dir=report_out_dir,
       nerpa_root=nerpa_root,
       mode='nerpa-ms',
       antismash_out_dir=path_from_nerpa_output_config(nerpa_results, "antismash_out_dir"),
       antismash_bgcs_json=path_from_nerpa_output_config(nerpa_results, "bgcs"),
       for_nerpa_ms_dir=path_from_nerpa_output_config(nerpa_results, "for_nerpa_ms_dir"),
       generated_candidate_nrps_path=nerpa_ms_core_results / "nerpa-ms-output.json",
       mass_spec_matching_results_dir=nerpa_ms_varquest_results,
       spectra=spectra_path,
       spectra_matches_filtering_config=spectra_matches_filterin_config,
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
       
def shortcut_mode_name(args: argparse.Namespace) -> str:
    return "de-novo" if args.de_novo_mode else "template-based"


def default_run_name(args: argparse.Namespace, candidates_tsv_text: str | None) -> str:
    if candidates_tsv_text is not None:
        match_ids, mode_name = candidates_tsv.summarize(candidates_tsv_text)
    else:
        match_ids = runs.parse_nerpa_match_ids(args.nerpa_match_ids)
        mode_name = shortcut_mode_name(args)
    return runs.build_default_run_name(match_ids, mode_name, args.spectra)


def run_params_for_index(args: argparse.Namespace) -> dict:
    """The parameters worth showing in the list of runs."""
    common_params = {
        "spectra": str(args.spectra),
        "kakapo_mode": args.kakapo_mode,
    }
    if args.candidates_tsv is not None:
        return {"candidates_tsv": runs.CANDIDATES_TSV_FILE_NAME, **common_params}
    return {
        "nerpa_match_ids": args.nerpa_match_ids,
        "mode": shortcut_mode_name(args),
        "max_edits": args.max_edits,
        "num_generated_candidates_per_num_edits": args.num_generated_candidates_per_num_edits,
        "num_generated_candidates_per_scaffold": args.num_generated_candidates_per_scaffold,
        **common_params,
    }


def create_logger(nerpa_root: Path, run_dir: Path) -> NerpaLogger:
    logging_config = LoggingConfig(
        cfg={
            "log_file": "nerpa_ms.log",
            "warnings_file": "nerpa_ms_warnings.log",
            "stdout_log_level": "INFO",
        },
        nerpa_dir=nerpa_root,
        main_out_dir=run_dir,
    )
    return NerpaLogger(logging_config)


def run_nerpa_ms(
        nerpa_root: Path,
        args: argparse.Namespace,
        run_dir: Path,
        run_candidates_tsv: Path | None,
        log: NerpaLogger,
) -> None:
    nerpa_ms_core_out = run_dir / "nerpa_ms_results"
    nerpa_ms_core(
        nerpa_root=nerpa_root,
        nerpa_results=args.nerpa_results,
        output_dir=nerpa_ms_core_out,
        log=log,
        candidates_tsv=run_candidates_tsv,
        nerpa_match_ids=args.nerpa_match_ids,
        de_novo_mode=args.de_novo_mode,
        max_edits=args.max_edits,
        num_generated_candidates_per_num_edits=args.num_generated_candidates_per_num_edits,
        num_generated_candidates_per_scaffold=args.num_generated_candidates_per_scaffold,
        debug_messages=args.debug_messages,
        write_alignments=args.write_alignments,
        draw_hmm_opt_paths=args.draw_hmm_opt_paths,
        draw_hmm_dag_opt_paths=args.draw_hmm_dag_opt_paths,
        draw_output_variants=args.draw_output_variants,
    )

    nerpa_ms_varquest_out = run_dir / "nerpa_ms_varquest_results"
    nerpa_ms_varquest(
        nerpa_root=nerpa_root,
        nerpa_ms_core_results_dir=nerpa_ms_core_out,
        spectra_path=args.spectra,
        output_dir=nerpa_ms_varquest_out,
        log=log,
        mode=args.kakapo_mode,
    )
    log.info(f"Nerpa-MS results written to: {nerpa_ms_varquest_out}")

    spectra_matches_filtering_config = SpectraMatchesFilteringConfig(
        max_spectra_matches_per_nerpa_match=None,
        max_spectra_matches_per_nrp_candidate=1
    )
    build_html_report(
        nerpa_root=nerpa_root,
        nerpa_results=args.nerpa_results,
        report_out_dir=run_dir,
        nerpa_ms_core_results=nerpa_ms_core_out,
        nerpa_ms_varquest_results=nerpa_ms_varquest_out,
        monomer_names_helper=get_monomer_names_helper(),
        spectra_matches_filterin_config=spectra_matches_filtering_config,
        spectra_path=args.spectra,
    )


def main() -> int:
    nerpa_root = Path(__file__).parent.resolve()
    args = parse_args(nerpa_root)

    # Read the table only once: it may come from a pipe, e.g. <(cat <<EOF ... EOF)
    candidates_tsv_text = args.candidates_tsv.read_text() if args.candidates_tsv else None

    run_name = args.run_name or default_run_name(args, candidates_tsv_text)
    run_dir = runs.create_run_dir(args.nerpa_results, run_name)
    runs.write_run_params(run_dir, run_params_for_index(args))
    run_candidates_tsv = (
        runs.save_candidates_tsv(run_dir, candidates_tsv_text)
        if candidates_tsv_text is not None else None
    )

    log = create_logger(nerpa_root, run_dir)
    log.start()
    try:
        log.info(f"Candidate generation run folder: {run_dir}")
        run_nerpa_ms(nerpa_root, args, run_dir, run_candidates_tsv, log)
        runs.refresh_runs_index(args.nerpa_results)
    except Exception:
        log.exception("Nerpa-MS failed")
        return 1
    finally:
        log.finish()

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
