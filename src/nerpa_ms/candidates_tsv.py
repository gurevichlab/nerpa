"""Reading the candidates TSV table and summarizing it for the HTML report.

The table may start with comment lines. The report puts the mode the user picked
there, e.g. `# mode: auto`, because an auto run has both template-based and
de-novo rows and the mode can't be recovered from the rows alone.
"""
import csv
import io

COLUMNS = [
    "nerpa_match_id",
    "mode",
    "max_edits",
    "num_generated_candidates_per_num_edits",
    "num_generated_candidates_per_scaffold",
]
MODE_COMMENT_PREFIX = "# mode:"
COMMENT_PREFIX = "#"
MIXED_MODES_NAME = "mixed"
CUSTOM_VALUE = "custom"


def data_lines(tsv_text: str) -> list[str]:
    return [
        line for line in tsv_text.splitlines()
        if line.strip() and not line.startswith(COMMENT_PREFIX)
    ]


def parse_rows(tsv_text: str) -> list[dict]:
    return list(csv.DictReader(io.StringIO("\n".join(data_lines(tsv_text))), delimiter="\t"))


def declared_mode(tsv_text: str) -> str | None:
    """The mode the report recorded in a leading comment, if there is one."""
    for line in tsv_text.splitlines():
        if not line.startswith(COMMENT_PREFIX):
            break
        if line.startswith(MODE_COMMENT_PREFIX):
            return line[len(MODE_COMMENT_PREFIX):].strip()
    return None


def uniform_value(values: list[str], fallback: str) -> str | None:
    """The single value shared by the rows that use it, or the fallback when they disagree.

    Empty cells are skipped: they mean the parameter does not apply to that row's mode,
    not that the rows disagree.
    """
    distinct = {value for value in values if value}
    if not distinct:
        return None
    if len(distinct) > 1:
        return fallback
    return distinct.pop()


def summarize(tsv_text: str) -> tuple[list[int], str]:
    """Match IDs and a mode name, used to build the default run name."""
    rows = parse_rows(tsv_text)
    match_ids = [int(row["nerpa_match_id"]) for row in rows]
    mode = declared_mode(tsv_text) or uniform_value([row["mode"] for row in rows], MIXED_MODES_NAME)
    return match_ids, mode or MIXED_MODES_NAME


def summarize_parameters(tsv_text: str) -> dict:
    """Parameters to show for a finished run. "custom" means the rows disagree."""
    rows = parse_rows(tsv_text)
    parameters = {
        column: uniform_value([row[column] for row in rows], CUSTOM_VALUE)
        for column in COLUMNS[1:]
    }
    parameters["mode"] = declared_mode(tsv_text) or parameters["mode"]
    parameters["num_matches"] = len(rows)
    return parameters


def row_for_match(nerpa_match_id: int, mode: str, run_params: dict) -> list:
    if mode == "de-novo":
        return [nerpa_match_id, mode, "", "", run_params["num_generated_candidates_per_scaffold"]]
    return [
        nerpa_match_id, mode,
        run_params["max_edits"],
        run_params["num_generated_candidates_per_num_edits"],
        "",
    ]


def synthesize(match_ids: list[int], run_params: dict) -> str:
    """The equivalent table for a run started with the shortcut flags instead of a TSV."""
    rows = [COLUMNS] + [
        row_for_match(match_id, run_params["mode"], run_params)
        for match_id in match_ids
    ]
    return "\n".join("\t".join(str(cell) for cell in row) for row in rows) + "\n"
