"""
Generates the monomer codes table -- the mapping from a monomer to the integer
code used to index HMM emission vectors.

The codes used to be derived on the fly from a residue's *position* in the
`supported_residues` list in monomers_config.yaml. That made every cached code
elsewhere in the pipeline silently depend on the order of a config list: when
the list changed, the Nerpa-MS monomers database kept its old codes and they
quietly decoded to the wrong residues. Keeping the mapping in a file means a
code can only change when somebody regenerates the table on purpose.

Run it after editing `supported_residues`:

    ./envs/nerpa/bin/python -m scripts.generate_monomer_codes_table
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
from typing import List

import yaml

from src.monomer_names_helper.monomer_codes_table import (
    MonomerCodesTableSchema,
    format_bool,
)
from src.monomer_names_helper.monomer_types import (
    Chirality,
    NerpaResidue,
    SpecialResidues,
)


# The order of these lists defines the codes, so don't reorder them casually:
# doing so renumbers every monomer and invalidates any stored code.
METHYLATION_STATES = [False, True]
CHIRALITY_STATES = [Chirality.L, Chirality.D, Chirality.UNKNOWN]
PKS_HYBRID_STATES = [False, True]

CODES_PER_RESIDUE = (
    len(METHYLATION_STATES) * len(CHIRALITY_STATES) * len(PKS_HYBRID_STATES)
)


def build_rows(residues: List[NerpaResidue]) -> List[List[str]]:
    """One row per monomer, in code order, so the code equals the row index."""
    rows: List[List[str]] = []
    for residue in residues:
        for methylated in METHYLATION_STATES:
            for chirality in CHIRALITY_STATES:
                for is_pks_hybrid in PKS_HYBRID_STATES:
                    rows.append([
                        str(residue),
                        format_bool(methylated),
                        chirality.name,
                        format_bool(is_pks_hybrid),
                        str(len(rows)),
                    ])
    return rows


def write_table(rows: List[List[str]], out_path: Path) -> None:
    with out_path.open('w', newline='') as out_file:
        writer = csv.writer(out_file, delimiter='\t', lineterminator='\n')
        writer.writerow([column.value for column in MonomerCodesTableSchema])
        writer.writerows(rows)


def main() -> None:
    nerpa_dir = Path(__file__).parent.parent.resolve()

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        '--monomers-config',
        type=Path,
        default=nerpa_dir / 'configs' / 'monomers_config.yaml',
        help='Config holding the supported and special residues',
    )
    parser.add_argument(
        '--out',
        type=Path,
        default=None,
        help='Where to write the table (default: the path the config points at)',
    )
    args = parser.parse_args()

    monomers_cfg = yaml.safe_load(args.monomers_config.open('r'))
    supported_residues = [
        NerpaResidue(residue)
        for residue in monomers_cfg['supported_residues']
    ]
    special_residues = SpecialResidues.from_config(monomers_cfg['special_residues'])
    out_path = args.out or nerpa_dir / monomers_cfg['monomer_codes_table']

    rows = build_rows(supported_residues + special_residues.all)
    write_table(rows, out_path)

    print(
        f'Wrote {len(rows)} monomer codes '
        f'({len(supported_residues)} supported + {len(special_residues.all)} special '
        f'residues, {CODES_PER_RESIDUE} codes each) to {out_path}'
    )


if __name__ == '__main__':
    main()
