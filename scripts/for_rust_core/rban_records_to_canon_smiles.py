#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any, List

from src.build_output.chem_helper import MolRecord
from src.rban_parsing.rban_parser import Parsed_rBAN_Record


def build_id_to_smiles(records_raw: List[Any]) -> dict[str, str]:
    id_to_smiles: dict[str, str] = {}

    for rec_dict in records_raw:
        rec_id: str = rec_dict['compound_id']
        record: Parsed_rBAN_Record = Parsed_rBAN_Record.from_dict(rec_dict)
        smiles: str = MolRecord.from_rban_record(record).to_canonical_smiles()
        id_to_smiles[str(rec_id)] = smiles

    return id_to_smiles


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description=(
            'Read a JSON list of Parsed_rBAN_Record objects and output a JSON dict '
            'mapping id -> canonical SMILES.'
        )
    )
    p.add_argument(
        'input',
        type=Path,
        help='Path to input JSON file (a list of Parsed_rBAN_Record objects).',
    )
    p.add_argument(
        '-o',
        '--output',
        type=Path,
        help='Write output JSON here',
    )
    p.add_argument(
        '--indent',
        type=int,
        default=2,
        help='Pretty-print JSON with this indent level (default: 2). Use 0 for compact.',
    )
    return p.parse_args()


def read_json(path: Path) -> Any:
    with path.open(encoding='utf-8') as f:
        return json.load(f)


def write_json(data: Any, path: Path | None, indent: int) -> None:
    import sys

    out_str = json.dumps(data, ensure_ascii=False, indent=indent if indent > 0 else None)

    if path is None:
        sys.stdout.write(out_str)
        sys.stdout.write('\n')
        return

    path.write_text(out_str + '\n', encoding='utf-8')


def main() -> None:
    args = parse_args()

    raw: Any = read_json(args.input)
    if not isinstance(raw, list):
        raise SystemExit('Input JSON must be a list.')

    id_to_smiles = build_id_to_smiles(raw)
    write_json(id_to_smiles, args.output, args.indent)


if __name__ == '__main__':
    main()
