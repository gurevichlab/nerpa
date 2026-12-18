"""Convert the SMILES in the monomer overrides table to parsed rBAN records.

The compound IDs follow `monomer_override_<row>`, where `<row>` is the 1-based
data row number in the table. The Rust side rebuilds the same IDs, so filtering
rows here must never renumber them.
"""

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import polars as pl
import yaml

from smiles_to_parsed_rban_records import NERPA_ROOT, parse_structures


DEFAULT_OVERRIDES_TSV = (
    NERPA_ROOT / "src/nerpa_ms/nerpa_ms_core/data/monomers_overrides.tsv"
)
COMPOUND_ID_PREFIX = "monomer_override"


def read_structures(overrides_tsv: Path, status: str | None) -> list[dict[str, str]]:
    # Use the original row number so filtering does not change compound IDs.
    rows = pl.read_csv(
        overrides_tsv, separator="\t", row_index_name="row", row_index_offset=1,
        schema_overrides={"smiles": pl.String, "status": pl.String},
    )
    rows = rows.with_columns(pl.col("smiles").str.strip_chars()).filter(
        pl.col("smiles") != ""
    )
    if status is not None:
        rows = rows.filter(pl.col("status") == status)

    return [
        {"id": f"{COMPOUND_ID_PREFIX}_{row_number}", "smiles": smiles}
        for row_number, smiles in rows.select("row", "smiles").iter_rows()
    ]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=DEFAULT_OVERRIDES_TSV)
    parser.add_argument("--out", type=Path, required=True, help="Output .json, .yaml, or .yml")
    parser.add_argument("--status", help="Only include rows with this exact status")
    args = parser.parse_args()

    suffix = args.out.suffix.lower()
    if suffix not in {".json", ".yaml", ".yml"}:
        parser.error("--out must end in .json, .yaml, or .yml")

    structures = read_structures(args.input, args.status)
    records: list[dict] = []
    if structures:
        with TemporaryDirectory(prefix="monomer-overrides-rban-") as work_dir:
            records = parse_structures(structures, Path(work_dir))
        missing_ids = {row["id"] for row in structures} - {record["compound_id"] for record in records}
        if missing_ids:
            raise RuntimeError(f"No rBAN record for: {', '.join(sorted(missing_ids))}")

    args.out.parent.mkdir(parents=True, exist_ok=True)
    output = json.dumps(records, indent=2) + "\n" if suffix == ".json" else yaml.safe_dump(records)
    args.out.write_text(output, encoding="utf-8")


if __name__ == "__main__":
    main()
