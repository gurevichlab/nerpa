from __future__ import annotations
from enum import StrEnum
from typing import TYPE_CHECKING, NamedTuple

from src.general_type_aliases import LogOdds, LogProb, Prob

if TYPE_CHECKING:
    from src.monomer_names_helper.monomer_names_helper import NRP_Monomer


class LogOddsScoreComponents(NamedTuple):
    residue_score: LogOdds
    methylation_score: LogOdds
    chirality_score: LogOdds

    def total_score(self) -> LogOdds:
        return (
            self.residue_score
            + self.methylation_score
            + self.chirality_score
        )

class LogProbScoreComponents(NamedTuple):
    residue_score: LogProb
    methylation_score: LogProb
    chirality_score: LogProb

    def total_score(self) -> LogProb:
        return (
            self.residue_score
            + self.methylation_score
            + self.chirality_score
        )

    def __sub__(self, other: LogProbScoreComponents) -> LogOddsScoreComponents:
        return LogOddsScoreComponents(
            residue_score=self.residue_score - other.residue_score,
            methylation_score=self.methylation_score - other.methylation_score,
            chirality_score=self.chirality_score - other.chirality_score,
        )


class ScoringSchemeName(StrEnum):
    LOG_PROBS = "LOG_PROBS"
    NERPA = "NERPA"
    NERPA_MS = "NERPA_MS"

    P_VALUES_LOG_PROBS = "P_VALUES_LOG_PROBS"
    P_VALUES_LOG_ODDS = "P_VALUES_LOG_ODDS"


class ScoringScheme(NamedTuple):
    # with False chirality is ignored in scoring
    include_chirality: bool  

    # with False, monomers with unknown chirality have probability zero (score = -inf)
    # this applies even if include_chirality is False,
    # though there're no scoring schemes with this interaction
    allow_unknown_chirality: bool  
    background_log_probs: dict[NRP_Monomer, LogProbScoreComponents] | None

    def background_log_prob_compts(self, monomer: NRP_Monomer) -> LogProbScoreComponents:
        if monomer.is_pks_hybrid:
            raise ValueError("Background log probabilities are not defined for PKS hybrid monomers.")
        if self.background_log_probs is None:
            return LogProbScoreComponents(0, 0, 0)
        return self.background_log_probs[monomer]
