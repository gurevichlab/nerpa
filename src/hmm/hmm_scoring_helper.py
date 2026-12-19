import math

from typing import (
    Dict,
    Tuple, Literal, Optional,
)

from copy import copy
from src.antismash_parsing.bgc_variant_types import (
    BGC_Module,
    BGC_Module_Modification,
)
from src.monomer_names_helper.monomer_names_helper import Chirality, NRP_Monomer
from src.general_type_aliases import (
    LogProb,
)
from src.hmm.hmm_scoring_config import (
    ChiralityMatch,
    MethylationMatch,
    HMMScoringConfig
)
from src.hmm.hmm_scoring_types import (
    LogOddsScoreComponents,
    LogProbScoreComponents,
    ScoringScheme,
    ScoringSchemeName,
)
from src.monomer_names_helper.monomer_names_helper import MonomerNamesHelper
from src.general_type_aliases import Prob
from src.training.hmm_parameters.emission_probabilities.modifications_schema import MODIFICATION_TYPE as MT

from dataclasses import dataclass
from math import log, isnan


@dataclass
class HMMScoringHelper:
    scoring_config: HMMScoringConfig
    monomer_names_helper: MonomerNamesHelper

    def resolve_hybrid_monomer(
            self,
            nrp_monomer: NRP_Monomer,
            pks_domains_in_bgc: bool
    ) -> NRP_Monomer:
        """Resolve PKS hybrid monomers to the unknown residue if there are no PKS domains in the BGC."""
        mon = copy(nrp_monomer)
        if nrp_monomer.is_pks_hybrid:
            mon = mon._replace(is_pks_hybrid=False)
            if not pks_domains_in_bgc:
                mon = mon._replace(residue=self.monomer_names_helper.special_residues.unknown)
        return mon

    def match_residue_score(
            self,
            bgc_module: BGC_Module,
            nrp_monomer: NRP_Monomer,
            pks_domains_in_bgc: bool
    ) -> LogProb:
        if nrp_monomer.residue in self.monomer_names_helper.special_residues.non_nrps:
            return float('-inf')  # PKS residues are never matched to BGC modules

        mon = self.resolve_hybrid_monomer(nrp_monomer, pks_domains_in_bgc)
        return bgc_module.residue_score[mon.residue]

    def match_methylation_score(
            self,
            bgc_module: BGC_Module,
            nrp_monomer: NRP_Monomer
    ) -> LogProb:
        mod_match = MethylationMatch(BGC_Module_Modification.METHYLATION in bgc_module.modifications,
                                     nrp_monomer.methylated)
        return self.scoring_config.methylation_score[mod_match]

    def match_chirality_score(
            self,
            bgc_module: BGC_Module,
            nrp_monomer: NRP_Monomer
    ) -> LogProb:
        chirality_match = ChiralityMatch(BGC_Module_Modification.EPIMERIZATION in bgc_module.modifications,
                                         nrp_monomer.chirality)
        return self.scoring_config.chirality_score[chirality_match]

    def match_log_prob_components(
            self,
            bgc_module: BGC_Module,
            nrp_monomer: NRP_Monomer,
            pks_domains_in_bgc: bool
    ) -> LogProbScoreComponents:
        residue_score = self.match_residue_score(
            bgc_module,
            nrp_monomer,
            pks_domains_in_bgc,
        )
        methylation_score = self.match_methylation_score(
            bgc_module,
            nrp_monomer,
        )
        chirality_score = self.match_chirality_score(
            bgc_module,
            nrp_monomer,
        )

        return LogProbScoreComponents(
            residue_score=residue_score,
            methylation_score=methylation_score,
            chirality_score=chirality_score,
        )

    def match_log_prob(
            self,
            bgc_module: BGC_Module,
            nrp_monomer: NRP_Monomer,
            pks_domains_in_bgc: bool
    ) -> LogProb:
        components = self.match_log_prob_components(
            bgc_module,
            nrp_monomer,
            pks_domains_in_bgc,
        )
        return components.total_score()

    def match_log_odds_components(
            self,
            bgc_module: BGC_Module,
            nrp_monomer: NRP_Monomer,
            scoring_scheme_name: ScoringSchemeName,
            pks_domains_in_bgc: bool
    ) -> LogOddsScoreComponents:
        """Return match components under the ordinary Nerpa scheme."""
        log_prob_components = self.match_log_prob_components(
            bgc_module,
            nrp_monomer,
            pks_domains_in_bgc,
        )
        score_components = self.normalize_score_components(
            log_prob_components,
            nrp_monomer,
            scoring_scheme_name,
            pks_domains_in_bgc=pks_domains_in_bgc
        )
        return score_components

    def normalize_score_components(
            self,
            log_prob_compts: LogProbScoreComponents,
            nrp_monomer: NRP_Monomer,
            scoring_scheme_name: ScoringSchemeName,
            pks_domains_in_bgc: bool
    ) -> LogOddsScoreComponents:
        mon = self.resolve_hybrid_monomer(nrp_monomer, pks_domains_in_bgc)
        scoring_scheme = self.scoring_config.scoring_schemes[
            scoring_scheme_name
        ]
        background_lp_compts: LogProbScoreComponents = (
            scoring_scheme.background_log_prob_compts(mon)
        )

        if not scoring_scheme.include_chirality:
            log_prob_compts = log_prob_compts._replace(chirality_score=0.0)
            background_lp_compts = background_lp_compts._replace(chirality_score=0.0)
        if (not scoring_scheme.allow_unknown_chirality
            and mon.chirality == Chirality.UNKNOWN):
            log_prob_compts = log_prob_compts._replace(chirality_score=float('-inf'))
                
        return log_prob_compts - background_lp_compts

    def get_match_emissions(
            self,
            bgc_module: BGC_Module,
            scoring_scheme_name: ScoringSchemeName,
            pks_domains_in_bgc: bool
    ) -> Dict[NRP_Monomer, LogProb]:
        emission_scores: Dict[NRP_Monomer, LogProb] = {}

        for nrp_monomer in self.monomer_names_helper.mon_to_int:
            log_prob_components = self.match_log_prob_components(
                bgc_module,
                nrp_monomer,
                pks_domains_in_bgc,
            )
            score_components = self.normalize_score_components(
                log_prob_components,
                nrp_monomer,
                scoring_scheme_name,
                pks_domains_in_bgc=pks_domains_in_bgc
            )
            emission_scores[nrp_monomer] = score_components.total_score()

        return emission_scores

    def insert_log_prob_components(
            self,
            nrp_monomer: NRP_Monomer,
            pks_domains_in_bgc: bool,
    ) -> LogProbScoreComponents:
        mon = self.resolve_hybrid_monomer(nrp_monomer, pks_domains_in_bgc)
        return self.scoring_config.insert_log_prob_components_for_monomer(mon)
            
    # TODO: precompute once and cache
    def get_insert_emissions(
            self,
            bgc_module: Optional[BGC_Module],
            scoring_scheme_name: ScoringSchemeName,
            pks_domains_in_bgc: bool
    ) -> Dict[NRP_Monomer, LogProb]:
        emission_scores: Dict[NRP_Monomer, LogProb] = {}

        for nrp_monomer in self.monomer_names_helper.mon_to_int:
            log_prob_components = self.insert_log_prob_components(
                nrp_monomer,
                pks_domains_in_bgc,
            )
            score_components = self.normalize_score_components(
                log_prob_components,
                nrp_monomer,
                scoring_scheme_name,
                pks_domains_in_bgc=pks_domains_in_bgc
            )
            emission_scores[nrp_monomer] = score_components.total_score()

        return emission_scores

    def get_insert_at_start_emissions(
            self,
            bgc_module: BGC_Module,
            scoring_scheme_name: ScoringSchemeName,
            pks_domains_in_bgc: bool
    ) -> Dict[NRP_Monomer, LogProb]:
        return self.get_insert_emissions(
            bgc_module,
            scoring_scheme_name=scoring_scheme_name,
            pks_domains_in_bgc=pks_domains_in_bgc,
        )


