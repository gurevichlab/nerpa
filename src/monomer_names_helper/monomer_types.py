from __future__ import annotations

from enum import Enum, auto
from typing import List, Mapping, NamedTuple, NewType, Tuple

antiSMASH_MonomerName = NewType('antiSMASH_MonomerName', str)  # antiSMASH Short
NorineMonomerName = NewType('NorineMonomerName', str)
PARAS_MonomerName = NewType('PARAS_MonomerName', str)
NerpaResidue = NewType('NerpaResidue', str)

# Encoding of a monomer (including methylation, chirality, etc)
MonCode = NewType('MonCode', int)


class Chirality(Enum):
    L = auto()
    D = auto()
    UNKNOWN = auto()

    def __lt__(self, other):
        if not isinstance(other, Chirality):
            return NotImplemented
        order = {Chirality.L: 0, Chirality.D: 1, Chirality.UNKNOWN: 2}
        return order[self] < order[other]


class NRP_Monomer(NamedTuple):
    residue: NerpaResidue
    methylated: bool = False
    chirality: Chirality = Chirality.UNKNOWN
    is_pks_hybrid: bool = False

    def __hash__(self):
        return hash((self.residue, self.methylated, self.chirality, self.is_pks_hybrid))

    def __lt__(self, other):
        if other is None:
            return False
        return (self.residue, self.methylated, self.chirality.name, self.is_pks_hybrid) < \
               (other.residue, other.methylated, other.chirality.name, other.is_pks_hybrid)

    def to_str_short(self) -> str:
        return (
            f"{self.residue}"
            + ("_Me" if self.methylated else "")
            + f"_Chr-{self.chirality.name}"
            + ("_PKS" if self.is_pks_hybrid else "")
        )

    @classmethod
    def from_str_short(cls, s: str) -> NRP_Monomer:
        parts = s.split('_')
        # quick fix to handle special residues that start with '_'
        if s.startswith('_'):
            residue = NerpaResidue('_' + parts[1])
            rest = parts[2:]
        else:
            residue = NerpaResidue(parts[0])
            rest = parts[1:]

        methylated = any(part == "Me" for part in rest)
        chirality = next(
            (Chirality[part.split('-')[1]]
             for part in rest
             if part.startswith("Chr-")),
            Chirality.UNKNOWN
        )
        is_pks_hybrid = any(part == "PKS" for part in rest)
        return cls(
            residue=residue,
            methylated=methylated,
            chirality=chirality,
            is_pks_hybrid=is_pks_hybrid
        )


class SpecialResidues(NamedTuple):
    """The "residues" that aren't real amino acids. Loaded from monomers_config.yaml."""
    unknown: NerpaResidue    # monomer Nerpa couldn't recognize
    not_nrps: NerpaResidue   # residue that can't be attracted by an A domain
    pks: NerpaResidue        # PKS residue in a PKS-NRPS hybrid

    @classmethod
    def from_config(
            cls,
            special_residues_cfg: Mapping[str, str]
    ) -> SpecialResidues:
        missing = [
            field
            for field in cls._fields
            if field not in special_residues_cfg
        ]
        if missing:
            raise ValueError(
                "special_residues config is missing: "
                f"{', '.join(missing)}"
            )
        return cls(**{field: NerpaResidue(special_residues_cfg[field])
                      for field in cls._fields})

    @property
    def all(self) -> List[NerpaResidue]:
        return list(self)

    def is_special(self, residue: NerpaResidue) -> bool:
        return residue in self.all

    # residues an A domain can never be responsible for
    @property
    def non_nrps(self) -> Tuple[NerpaResidue, NerpaResidue]:
        return self.not_nrps, self.pks

    # TODO: should we have a separate UNKNOWN_METHYLATION?
    def unknown_monomer(self) -> NRP_Monomer:
        return NRP_Monomer(residue=self.unknown, methylated=False, chirality=Chirality.UNKNOWN)

    def pks_monomer(self) -> NRP_Monomer:
        return NRP_Monomer(residue=self.pks, methylated=False, chirality=Chirality.UNKNOWN)

    def not_nrps_monomer(self) -> NRP_Monomer:
        return NRP_Monomer(residue=self.not_nrps, methylated=False, chirality=Chirality.UNKNOWN)
