from __future__ import annotations
from typing import List, Optional
from dataclasses import dataclass
from src.general_type_aliases import LogProb
from src.antismash_parsing.bgc_variant_types import BGC_Variant_ID
from src.matching.alignment_to_path_in_hmm import alignment_to_hmm_path
from src.hmm.hmm_auxiliary_types import StateIdx
from src.hmm.hmm_scoring_types import ScoringSchemeName
from src.matching.match_type import NRP_Variant_ID, Match
from src.hmm.detailed_hmm import DetailedHMM
from src.rban_parsing.rban_monomer import rBAN_idx
from src.rban_parsing.nrp_variant_types import NRP_Variant
from collections import defaultdict

@dataclass
class HMM_Match:
    score: LogProb
    hmm_score: LogProb
    scoring_scheme: ScoringSchemeName
    bgc_variant_id: BGC_Variant_ID
    score_vs_avg_bgc: Optional[LogProb]
    score_vs_avg_nrp: Optional[LogProb]
    nrp_id: str
    nrp_linearizations: List[List[rBAN_idx]]
    optimal_paths: List[List[StateIdx]]

    @classmethod
    def from_json(cls, json_data: dict) -> HMM_Match:
        hmm_score = (
            json_data["hmm_score"]
            if "hmm_score" in json_data
            else json_data["raw_score"]
        )
        return cls(score=json_data["score"],
                   hmm_score=float(hmm_score),
                   scoring_scheme=ScoringSchemeName(json_data.get("scoring_scheme", ScoringSchemeName.NERPA.value)),
                   score_vs_avg_nrp=json_data.get('score_vs_avg_nrp', None),
                   score_vs_avg_bgc=json_data.get('score_vs_avg_bgc', None),
                   bgc_variant_id=BGC_Variant_ID.from_dict(json_data['bgc_variant_id']),
                   nrp_id=json_data['nrp_id'],
                   nrp_linearizations=json_data['nrp_linearizations'],
                   optimal_paths=json_data['optimal_paths'])


def convert_to_detailed_matches(
        hmms: List[DetailedHMM],
        nrp_variants: List[NRP_Variant],
        hmm_matches: List[HMM_Match]
) -> List[Match]:
    debug = False
    hmm_by_bgc_info = {
        hmm.bgc_variant.bgc_variant_id: hmm
        for hmm in hmms
    }

    rban_idx_to_rban_mon = defaultdict(dict)
    for nrp_variant in nrp_variants:
        for fragment in nrp_variant.fragments:
            for rban_mon in fragment.monomers:
                rban_idx_to_rban_mon[nrp_variant.nrp_variant_id.nrp_id][rban_mon.rban_idx] = rban_mon

    matches = []
    for hmm_match in hmm_matches:
        #print('Reconstructing alignments for', hmm_match.bgc_variant_id, hmm_match.nrp_id)
        hmm = hmm_by_bgc_info[hmm_match.bgc_variant_id]
        alignments = []
        all_rban_monomers = []
        for nrp_linearization, optimal_path in zip(hmm_match.nrp_linearizations, hmm_match.optimal_paths):
            rban_monomers = [rban_idx_to_rban_mon[hmm_match.nrp_id][rban_idx]
                             for rban_idx in nrp_linearization]
            all_rban_monomers.extend(rban_monomers)

            alignments.append(hmm.path_to_alignment(optimal_path, rban_monomers, hmm_match.scoring_scheme))
            if debug:
                path_with_emissions = alignment_to_hmm_path(hmm, alignments[-1])
                path = [state for state, _ in path_with_emissions]
                assert path == optimal_path, f'Path mismatch: {path} != {optimal_path}'

        background_log_prob = hmm.score_vs_avg_bgc(all_rban_monomers)
        raw_log_prob = hmm_match.hmm_score + background_log_prob

        matches.append(Match(genome_id=hmm.bgc_variant.get_genome_id(),
                             bgc_variant_id=hmm_match.bgc_variant_id,
                             nrp_variant_id=NRP_Variant_ID(nrp_id=hmm_match.nrp_id, variant_idx=0),
                             raw_score=raw_log_prob,
                             log_odds_vs_avg_nrp=raw_log_prob - hmm.score_vs_avg_nrp(),
                             log_odds_vs_avg_bgc=hmm_match.hmm_score,
                             p_value=None,
                             alignments=alignments))

    return matches
