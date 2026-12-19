from __future__ import annotations
import ast
import math
from collections import defaultdict
from pathlib import Path
from math import log
from typing import (
    Any,
    Dict,
    Literal,
    List,
    Optional,
    NamedTuple,
    NewType,
    Tuple, Iterable
)
from src.build_output.yaml_representers import enum_representer
from src.general_type_aliases import Prob
from src.monomer_names_helper.monomer_names_table import (
    MonomerNameFormat,
    MonomerType,
    MonomerTag,
    MonomerNamesTableSchema,
    MonomerNamesTable_df,
)
from src.monomer_names_helper.monomer_codes_table import MonomerCodesTable_df
from src.monomer_names_helper.monomer_name_parsing import monomer_from_name
# Re-exported: these used to live here, and the rest of the codebase imports
# them from this module.
from src.monomer_names_helper.monomer_types import (
    Chirality,
    MonCode,
    NerpaResidue,
    NRP_Monomer,
    SpecialResidues,
    antiSMASH_MonomerName,
    NorineMonomerName,
    PARAS_MonomerName,
)
import pandas as pd
import polars as pl
from dataclasses import dataclass
from enum import Enum, StrEnum, auto

import yaml

from src.pipeline.logging.logger import NerpaLogger


class NRP_Monomer_Modification(Enum):  # post-translational modification
    METHYLATION = auto()
    UNKNOWN = auto()

yaml.add_representer(Chirality, enum_representer)
yaml.add_representer(NRP_Monomer_Modification, enum_representer)

class MonomersDefaultFrequencies(NamedTuple):
    residue: Dict[NerpaResidue, Prob]
    methylation: Prob
    d_chirality: Prob


class MonomerNamesHelper:
    names_table: MonomerNamesTable_df
    codes_table: MonomerCodesTable_df
    supported_residues: List[NerpaResidue]
    special_residues: SpecialResidues

    _parsed_name_cache: Dict[Tuple[str, str], NRP_Monomer]

    mon_to_int: Dict[NRP_Monomer, MonCode]
    int_to_mon: List[NRP_Monomer]

    def __init__(
            self,
            names_table_path: Path,
            supported_residues: List[NerpaResidue],
            special_residues: SpecialResidues,
            codes_table_path: Path
    ):
        self._parsed_name_cache = {}
        self.names_table = MonomerNamesTable_df.from_tsv(names_table_path)
        self.supported_residues = supported_residues
        self.special_residues = special_residues

        # Check that all supported residues are present in the names table.
        table_residues = set(self.names_table.residues())
        assert all(res in table_residues for res in self.supported_residues), \
            f"Some supported residues are absent in the names table: " \
            f"{set(self.supported_residues) - table_residues}"

        # Monomer codes are read from a generated table instead of being derived
        # from a residue's position in supported_residues.
        self.codes_table = MonomerCodesTable_df.from_tsv(codes_table_path)
        self._check_codes_table_residues()
        self.mon_to_int = self.codes_table.mon_to_int()
        self.int_to_mon = self.codes_table.int_to_mon()

    def get_table_entry(
            self,
            name: str,
            name_format: MonomerNameFormat
    ) -> Optional[dict[MonomerNamesTableSchema, Any]]:
        return self.names_table.entry(name, name_format)

    def parsed_name(
            self, name: str,
            name_format: MonomerNameFormat,
            log: Optional[NerpaLogger] = None
    ) -> NRP_Monomer:
        """The monomer this name denotes, with unsupported residues as UNKNOWN."""
        if (name, name_format) in self._parsed_name_cache:
            return self._parsed_name_cache[(name, name_format)]

        mon = monomer_from_name(self.names_table, self.special_residues, name, name_format)
        if self.special_residues.is_special(mon.residue):
            return mon

        if mon.residue not in self.supported_residues:
            mon = mon._replace(residue=self.special_residues.unknown)

        self._parsed_name_cache[(name, name_format)] = mon
        return mon

    def all_residues(self) -> List[NerpaResidue]:
        return self.supported_residues + self.special_residues.all

    def _check_codes_table_residues(self) -> None:
        """The table is generated from supported_residues, so it has to agree."""
        expected = set(self.supported_residues + self.special_residues.all)
        actual = self.codes_table.residues()
        if actual != expected:
            raise ValueError(
                "The monomer codes table does not match the supported residues.\n"
                f"Only in the table: {sorted(actual - expected)}\n"
                f"Only in the config: {sorted(expected - actual)}\n"
                "Rerun scripts/generate_monomer_codes_table.py."
            )

    def is_proper_monomer(self, mon: NRP_Monomer) -> bool:
        return all([
            not mon.is_pks_hybrid,
            mon.chirality != Chirality.UNKNOWN,
            mon.residue not in self.special_residues.non_nrps
        ])

    def proper_monomers(self) -> Iterable[NRP_Monomer]:
        """
        Get a list of all proper monomers (excluding UNKNOWN and PKS).
        """
        return filter(self.is_proper_monomer, self.mon_to_int.keys())


