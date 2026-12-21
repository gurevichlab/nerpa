"""Layout of candidate generation runs inside a Nerpa results folder.

Each Nerpa-MS run lives in its own subfolder:

    nerpa_results/
      candidate_generation/
        runs_index.js        # list of finished runs, loaded by report.html via <script>
        <run_name>/
          run_params.json
          nerpa_ms_report.html
          ...

Default run names look like `0_2-4___de-novo___my_spectrum`, with `___2`, `___3`, ...
appended if the name is already taken.
"""
import json
import re
from datetime import datetime
from pathlib import Path

CANDIDATE_GENERATION_DIR_NAME = "candidate_generation"
RUNS_INDEX_FILE_NAME = "runs_index.js"
RUN_PARAMS_FILE_NAME = "run_params.json"
RUN_REPORT_FILE_NAME = "nerpa_ms_report.html"

NAME_PARTS_SEPARATOR = "___"
MAX_MATCH_IDS_PART_LENGTH = 40
MAX_SPECTRA_PART_LENGTH = 40
TRUNCATION_MARKER = "+"


def parse_nerpa_match_ids(nerpa_match_ids: str) -> list[int]:
    """Parse "0, 2-4, 5" into [0, 2, 3, 4, 5]. Mirrors the parser on the Rust side."""
    match_ids: list[int] = []
    for item in nerpa_match_ids.split(","):
        item = item.strip()
        if not item:
            continue
        if "-" in item:
            first, last = item.split("-", 1)
            match_ids.extend(range(int(first), int(last) + 1))
        else:
            match_ids.append(int(item))
    return match_ids


def compress_match_ids(match_ids: list[int]) -> str:
    """[0, 2, 3, 4, 7] -> "0_2-4_7"."""
    sorted_ids = sorted(set(match_ids))
    ranges: list[tuple[int, int]] = []
    for match_id in sorted_ids:
        if ranges and match_id == ranges[-1][1] + 1:
            ranges[-1] = (ranges[-1][0], match_id)
        else:
            ranges.append((match_id, match_id))
    return "_".join(
        str(first) if first == last else f"{first}-{last}"
        for first, last in ranges
    )


def make_filename_safe(text: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]", "_", text)


def truncate(text: str, max_length: int) -> str:
    if len(text) <= max_length:
        return text
    return text[:max_length - len(TRUNCATION_MARKER)] + TRUNCATION_MARKER


def spectra_name(spectra_path: Path) -> str:
    """File stem for a single MGF file, folder name for a folder of MGF files."""
    return spectra_path.name if spectra_path.is_dir() else spectra_path.stem


def build_default_run_name(match_ids: list[int], mode_name: str, spectra_path: Path) -> str:
    match_ids_part = truncate(compress_match_ids(match_ids), MAX_MATCH_IDS_PART_LENGTH)
    spectra_part = truncate(make_filename_safe(spectra_name(spectra_path)), MAX_SPECTRA_PART_LENGTH)
    return NAME_PARTS_SEPARATOR.join([match_ids_part, mode_name, spectra_part])


def candidate_generation_dir(nerpa_results: Path) -> Path:
    return nerpa_results / CANDIDATE_GENERATION_DIR_NAME


def create_run_dir(nerpa_results: Path, run_name: str) -> Path:
    """Create a fresh run folder, appending ___2, ___3, ... if the name is taken."""
    runs_dir = candidate_generation_dir(nerpa_results)
    runs_dir.mkdir(exist_ok=True)

    run_dir = runs_dir / run_name
    collision_index = 2
    while run_dir.exists():
        run_dir = runs_dir / f"{run_name}{NAME_PARTS_SEPARATOR}{collision_index}"
        collision_index += 1

    run_dir.mkdir()
    return run_dir


def write_run_params(run_dir: Path, run_params: dict) -> None:
    run_params_with_meta = {
        "run_name": run_dir.name,
        "started_at": datetime.now().isoformat(timespec="seconds"),
        **run_params,
    }
    (run_dir / RUN_PARAMS_FILE_NAME).write_text(json.dumps(run_params_with_meta, indent=2))


def read_finished_run(run_dir: Path) -> dict | None:
    """Info about a run for the runs index, or None if the run never finished."""
    if not (run_dir / RUN_REPORT_FILE_NAME).exists():
        return None

    params_path = run_dir / RUN_PARAMS_FILE_NAME
    run_params = json.loads(params_path.read_text()) if params_path.exists() else {}
    return {
        **run_params,
        "run_name": run_dir.name,
        "report_path": f"{CANDIDATE_GENERATION_DIR_NAME}/{run_dir.name}/{RUN_REPORT_FILE_NAME}",
    }


def refresh_runs_index(nerpa_results: Path) -> None:
    """Rewrite runs_index.js from the run folders that are actually on disk."""
    runs_dir = candidate_generation_dir(nerpa_results)
    finished_runs = [
        run_info
        for run_dir in sorted(runs_dir.iterdir())
        if run_dir.is_dir() and (run_info := read_finished_run(run_dir)) is not None
    ]
    (runs_dir / RUNS_INDEX_FILE_NAME).write_text(
        "var candidate_generation_runs = " + json.dumps(finished_runs, indent=2) + ";\n"
    )
