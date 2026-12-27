from __future__ import annotations

from dataclasses import dataclass
from typing import List, Optional

from src.antismash_parsing.bgc_variant_types import BGC_Variant_ID
from src.general_type_aliases import LogProb, Prob
from src.hmm.detailed_hmm import DetailedHMM
from src.hmm.hmm_auxiliary_types import StateIdx
from src.hmm.hmm_scoring_types import ScoringSchemeName
from src.matching.match_type import Match
from src.rban_parsing.nrp_variant_types import NRP_Variant, NRP_Variant_ID
from src.rban_parsing.rban_monomer import rBAN_idx


@dataclass
class HMM_Match:
    score: LogProb
    scoring_scheme: ScoringSchemeName
    bgc_variant_id: BGC_Variant_ID
    nrp_id: str
    nrp_linearization: List[rBAN_idx]
    optimal_path: List[StateIdx]
    p_value: Optional[Prob] = None
    match_id: int = -1  # assigned by the C++ matcher; -1 when unknown (e.g. the Python matcher)

    @classmethod
    def from_json(cls, json_data: dict) -> HMM_Match:
        if "nrp_linearization" in json_data:
            nrp_linearization = json_data["nrp_linearization"]
            optimal_path = json_data["optimal_path"]
        else:
            # Older results wrapped a single linearization and path in outer lists.
            (nrp_linearization,) = json_data["nrp_linearizations"]
            (optimal_path,) = json_data["optimal_paths"]

        p_value = json_data.get("p_value")
        return cls(match_id=int(json_data["match_id"]),
                   score=float(json_data["score"]),
                   scoring_scheme=ScoringSchemeName(json_data.get("scoring_scheme", ScoringSchemeName.NERPA.value)),
                   bgc_variant_id=BGC_Variant_ID.from_dict(json_data["bgc_variant_id"]),
                   nrp_id=json_data["nrp_id"],
                   nrp_linearization=nrp_linearization,
                   optimal_path=optimal_path,
                   p_value=Prob(float(p_value)) if p_value is not None else None)

    def to_detailed_match(
        self,
        hmm: DetailedHMM,
        nrp_variant: NRP_Variant,
    ) -> Match:
        monomers_by_idx = {
            monomer.rban_idx: monomer
            for fragment in nrp_variant.fragments
            for monomer in fragment.monomers
        }
        rban_monomers = [monomers_by_idx[idx] for idx in self.nrp_linearization]
        alignment = hmm.path_to_alignment(self.optimal_path, rban_monomers, self.scoring_scheme)
        return Match(
            match_id=self.match_id,
            genome_id=hmm.bgc_variant.get_genome_id(),
            bgc_variant_id=self.bgc_variant_id,
            nrp_variant_id=NRP_Variant_ID(nrp_id=self.nrp_id, variant_idx=0),
            score=self.score,
            p_value=self.p_value,
            alignment=alignment,
            nrp_linearization=self.nrp_linearization,
        )


def convert_to_detailed_matches(
        hmms: List[DetailedHMM],
        nrp_variants: List[NRP_Variant],
        hmm_matches: List[HMM_Match]
) -> List[Match]:
    hmm_by_bgc_id = {
        hmm.bgc_variant.bgc_variant_id: hmm
        for hmm in hmms
    }

    nrp_variant_by_id = {
        nrp_variant.nrp_variant_id.nrp_id: nrp_variant
        for nrp_variant in nrp_variants
    }

    return [
        hmm_match.to_detailed_match(
            hmm_by_bgc_id[hmm_match.bgc_variant_id],
            nrp_variant_by_id[hmm_match.nrp_id],
        )
        for hmm_match in hmm_matches
    ]
