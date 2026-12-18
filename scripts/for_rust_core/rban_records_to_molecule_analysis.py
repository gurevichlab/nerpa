#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any, TypedDict


from src.build_output.chem_helper import MolRecord
from src.rban_parsing.rban_parser import Parsed_rBAN_Record


class CanonicalSmilesData(TypedDict):
    smiles: str
    atom_ids_in_smiles_order: list[int]


# Serde's externally tagged encoding of Rust's `Result<T, E>`:
# {"Ok": T} or {"Err": E}.
AnalysisResult = dict[str, Any]


def analyze_record(record_raw: Any) -> CanonicalSmilesData:
    record = Parsed_rBAN_Record.from_dict(record_raw)
    mol_record = MolRecord.from_rban_record(record)

    return {
        "smiles": mol_record.to_canonical_smiles(),
        "atom_ids_in_smiles_order": mol_record.canonical_atom_order(),
    }


def build_canonical_smiles_data(
    records_raw: list[Any],
) -> list[AnalysisResult]:
    """Analyze records independently, preserving input order.

    A failure in one record is reported as {"Err": message} and does not
    affect the others. Results are positional because compound IDs need not
    be unique within a batch.
    """
    results: list[AnalysisResult] = []

    for record_raw in records_raw:
        try:
            results.append({"Ok": analyze_record(record_raw)})
        except Exception as error:
            results.append({"Err": f"{type(error).__name__}: {error}"})

    return results


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Analyze Parsed_rBAN_Record objects with RDKit and return canonical "
            "SMILES and canonical atom order. Output is a JSON list with one "
            "{\"Ok\": ...} or {\"Err\": ...} entry per input record."
        )
    )
    parser.add_argument(
        "input",
        type=Path,
        help="JSON file containing a list of Parsed_rBAN_Record objects.",
    )
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        help="Write output JSON here instead of stdout.",
    )
    return parser.parse_args()


def main() -> None:
    import sys

    args = parse_args()
    records_raw: Any = json.loads(
        args.input.read_text(encoding="utf-8")
    )
    if not isinstance(records_raw, list):
        raise SystemExit("Input JSON must be a list.")

    output = json.dumps(build_canonical_smiles_data(records_raw))

    if args.output is None:
        sys.stdout.write(output)
    else:
        args.output.write_text(output, encoding="utf-8")


if __name__ == "__main__":
    main()