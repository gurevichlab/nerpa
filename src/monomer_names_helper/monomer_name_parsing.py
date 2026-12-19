from __future__ import annotations

from src.monomer_names_helper.monomer_names_table import (
    MonomerNameFormat,
    MonomerNamesTableSchema,
    MonomerNamesTable_df,
    MonomerType,
)
from src.monomer_names_helper.monomer_types import (
    Chirality,
    NRP_Monomer,
    SpecialResidues,
)


METHYLATION_MODIFICATIONS = ['MT', 'OMe', 'NMe', 'MeO']


def monomer_from_name(
        names_table: MonomerNamesTable_df,
        special_residues: SpecialResidues,
        name: str,
        name_format: MonomerNameFormat
) -> NRP_Monomer:
    """
    Looks a monomer name up in the names table, exactly as the table has it.

    Nothing is collapsed to UNKNOWN here: use this directly when you need the
    raw residues (deriving the supported set, or preprocessing data that is
    filtered later on). MonomerNamesHelper.parsed_name wraps this and restricts
    the result to the residues Nerpa supports.
    """
    SC = MonomerNamesTableSchema  # for brevity

    if name_format == MonomerNameFormat.RBAN_NORINE and name.startswith('X'):
        return special_residues.unknown_monomer()

    row = names_table.entry(name, name_format)
    if row is None:
        return special_residues.unknown_monomer()

    mon_type = row[SC.TYPE]
    if mon_type == MonomerType.PKS:
        return special_residues.pks_monomer()

    # if mon_type == 'NOT_NRPS':  # Dil and Dap were erroneously marked as NOT_NRPS. As a quick fix -- treat all monomers as NRPS
    #     return special_residues.not_nrps_monomer()

    try:
        mods = row[SC.MODIFICATIONS]
        methylated = any(mod_str in mods for mod_str in METHYLATION_MODIFICATIONS)
        chirality = Chirality.D if 'E' in mods else Chirality.L   # TODO: make a separate column for chirality
    except Exception:
        print(f'Error parsing modifications for {name}\n'
              f'Table row: {row}\n')
        raise  # debug

    return NRP_Monomer(
        residue=row[SC.NERPA_RESIDUE],
        methylated=methylated,
        chirality=chirality,
        is_pks_hybrid=(mon_type == MonomerType.PKS_HYBRID)
    )
