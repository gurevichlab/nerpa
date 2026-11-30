from __future__ import annotations

from typing import (
    Dict,
    List,
    Tuple,
    Optional,
    Literal,
    cast,
    overload,
)
from dataclasses import dataclass

from src.hmm.hmm_constructor.hmm_constructor_state_edge_context_relations import INSERT_STATE_TYPES, MATCHING_STATE_TYPES
from src.antismash_parsing.bgc_variant_types import (
    BGC_Variant,
)
from src.hmm.hmm_constructor.hmm_constructor import HMM_Constructor
from src.monomer_names_helper.monomer_names_helper import NRP_Monomer
from src.general_type_aliases import (
    LogOdds,
    LogProb,
)
from src.hmm.hmm_auxiliary_types import (
    DetailedHMMStateType,
    DetailedHMMState,
    DetailedHMMEdge,
    StateIdx,
)
from src.hmm.hmm import HMM, HMM_LPUC
from src.matching.alignment_to_path_in_hmm import alignment_to_hmm_path
from src.matching.alignment_type import AlignmentLight, alignment_to_light_alignment
# from src._not_used.p_values_estimation import PValueEstimator
from src.monomer_names_helper.monomer_names_helper import Chirality
from src.rban_parsing.rban_monomer import rBAN_Monomer

from src.hmm.viterbi_algorithm import get_opt_path_with_score
from src.matching.hmm_to_alignment import hmm_path_to_alignment
from src.matching.alignment_type import Alignment
from src.hmm.hmm_scoring_helper import HMMScoringHelper
from src.hmm.hmm_scoring_types import ScoringSchemeName
from graphviz import Digraph
from pathlib import Path
from more_itertools import split_when


@dataclass
class DetailedHMM:
    states: List[DetailedHMMState]
    transitions: List[Dict[StateIdx, DetailedHMMEdge]]
    start_state_idx: StateIdx
    final_state_idx: StateIdx
    bgc_variant: BGC_Variant
    state_idx_to_module_idx: Dict[StateIdx, int]
    _module_idx_to_state_idx: List[StateIdx]  # points to MODULE_START state for each module. Used for building hmm from alignment
    _module_idx_to_match_state_idx: List[StateIdx]  # points to MATCH state for each module. Used for checkpoints heuristic

    hmm_helper: HMMScoringHelper  # should be class variable but that would break parallelization for some reason
    _hmms: Optional[Dict[ScoringSchemeName, HMM]] = None
    # _p_value_estimator: Optional[PValueEstimator] = None
    _score_vs_avg_nrp: Optional[LogProb] = None

    def score_vs_avg_bgc(
            self,
            nrp_monomers: List[rBAN_Monomer],
    ) -> LogProb:
        return sum(
            self.hmm_helper.background_log_prob(
                monomer.to_base_mon(),
                ScoringSchemeName.NERPA,
            )
            for monomer in nrp_monomers
        )

    def score_vs_avg_nrp(self) -> LogProb:
        '''
        Compute the null hypothesis score of the HMM, i.e.,
        the expected score of matching
        the BGC to an "average" NRP of the same length.
        '''
        if self._score_vs_avg_nrp is not None:
            return self._score_vs_avg_nrp

        total = 0
        for match_state in filter(lambda st: st.state_type == DetailedHMMStateType.MATCH,
                                  self.states):
            average_emission_score = sum(
                self.hmm_helper.average_nrp_monomer_probability(monomer)
                * match_state.emissions[monomer]
                for monomer
                in self.hmm_helper.monomer_names_helper.proper_monomers()
            )
            total += average_emission_score

        self._score_vs_avg_nrp = LogProb(total)
        return self._score_vs_avg_nrp

    @classmethod
    def from_bgc_variant(
            cls,
            bgc_variant: BGC_Variant,
            hmm_helper: HMMScoringHelper
    ) -> DetailedHMM:
        detailed_hmm = (
            HMM_Constructor(
                bgc_variant=bgc_variant,
                hmm_helper=hmm_helper
            )
            .build_hmm(DetailedHMM)
        )

        return detailed_hmm

    def get_emissions(
            self, 
            state_idx: StateIdx,
            scoring_scheme: ScoringSchemeName
    ) -> Dict[NRP_Monomer, LogProb]:
        state = self.states[state_idx]
        if state.state_type in MATCHING_STATE_TYPES:
            bgc_module_idx = self.state_idx_to_module_idx[state_idx]
            bgc_module = self.bgc_variant.modules[bgc_module_idx]
            return self.hmm_helper.get_match_emissions(
                bgc_module=bgc_module,
                scoring_scheme_name=scoring_scheme,
                pks_domains_in_bgc=self.bgc_variant.has_pks_domains()
            )
        elif state.state_type in INSERT_STATE_TYPES:
                return self.hmm_helper.get_insert_emissions(
                    bgc_module=None,
                    scoring_scheme_name=scoring_scheme,
                    pks_domains_in_bgc=self.bgc_variant.has_pks_domains()
                )
        else:
            return dict()

    def emission_scores_by_mon_code(
            self,
            state_idx: StateIdx,
            scoring_scheme: ScoringSchemeName
    ) -> list[LogProb]:
        emissions = self.get_emissions(state_idx, scoring_scheme)
        if not emissions:
            return []  # non-emitting state
        return [
            emissions[mon]
            for mon in self.hmm_helper.monomer_names_helper.mon_to_int
        ]

    # TODO: maybe rename unknown_chirality_allowed
    #  to improper_monomers_allowed or smth like that
    #  because it also affects PKS hybrids
    def to_hmm(
            self,
            scoring_scheme: ScoringSchemeName
    ) -> HMM:
        if self._hmms is None:
            self._hmms = {}
        if scoring_scheme in self._hmms:
            return self._hmms[scoring_scheme]
        num_states = len(self.states)

        adj_list = [[(edge_to, edge_data.weight)
                     for edge_to, edge_data in self.transitions[edge_from].items()]
                    for edge_from in range(num_states)]


        emission_scores: list[list[LogOdds]] = [
            self.emission_scores_by_mon_code(state_idx, scoring_scheme)
            for state_idx in range(num_states)
        ]
        emission_scores_for_p_values: list[list[LogProb]] = [
            self.emission_scores_by_mon_code(state_idx, ScoringSchemeName.P_VALUES_LOG_PROBS)
            for state_idx in range(num_states)
        ]
            
        module_names = [
            f'F{module.fragment_idx}:{module.gene_id}:{module.a_domain_idx}'
            for module in self.bgc_variant.modules
        ]

        self._hmms[scoring_scheme] = HMM(
            bgc_variant_id=self.bgc_variant.bgc_variant_id,
            transitions=adj_list,
            emissions=emission_scores,
            module_start_states=self._module_idx_to_state_idx,
            module_match_states=self._module_idx_to_match_state_idx,
            state_types=[
                state.state_type for state in self.states
            ],
            module_names=module_names,
            scoring_scheme=scoring_scheme,
            emission_log_probs_for_p_values=emission_scores_for_p_values
        )
        
        return self._hmms[scoring_scheme]

    def get_opt_path_with_emissions(
            self,
            start_state: StateIdx,
            finish_state: StateIdx,
            emitted_monomers: List[rBAN_Monomer],
            scoring_scheme: ScoringSchemeName
    ) -> List[Tuple[int, Optional[rBAN_Monomer]]]:
        monomer_codes = [self.hmm_helper.monomer_names_helper.mon_to_int[mon.to_base_mon()]
                         for mon in emitted_monomers]
        score, path = get_opt_path_with_score(hmm=self.to_hmm(scoring_scheme),
                                              observed_sequence=monomer_codes,
                                              start_state=start_state,
                                              finish_state=finish_state)

        emitted_monomers_iter = iter(emitted_monomers)
        path_with_emissions = []
        for state_idx in path:
            if self.states[state_idx].emissions:
                path_with_emissions.append((state_idx, next(emitted_monomers_iter)))
            else:
                path_with_emissions.append((state_idx, None))
        return path_with_emissions

    def path_to_alignment(self,
                          path: List[int],
                          nrp_monomers: List[rBAN_Monomer],
                          scoring_scheme: ScoringSchemeName) -> Alignment:
        #self.draw(Path(f'{self.bgc_variant.bgc_variant_id.bgc_id.genome_id}.png'), path)
        return hmm_path_to_alignment(self, path, nrp_monomers, scoring_scheme)

    @overload
    def alignment_to_path_with_emissions(
            self,
            alignment: Alignment,
            alignment_type: Literal["full"] = "full",
    ) -> List[Tuple[int, Optional[NRP_Monomer]]]:
        ...

    @overload
    def alignment_to_path_with_emissions(
            self,
            alignment: AlignmentLight,
            alignment_type: Literal["light"],
    ) -> List[Tuple[int, Optional[NRP_Monomer]]]:
        ...

    def alignment_to_path_with_emissions(
            self,
            alignment: Alignment | AlignmentLight,
            alignment_type: Literal["full", "light"] = "full",
    ) -> List[Tuple[int, Optional[NRP_Monomer]]]:
        if alignment_type == "full":
            full_alignment = cast(Alignment, alignment)
            return alignment_to_hmm_path(
                self,
                alignment_to_light_alignment(full_alignment),
            )

        light_alignment = cast(AlignmentLight, alignment)
        return alignment_to_hmm_path(self, light_alignment)

    # Backward-compatible alias for the old misspelling.
    alignment_to_path_with_emisions = alignment_to_path_with_emissions

    def draw(self,
             filename: Path,
             highlight_path: Optional[List[int]] = None,
             emission_names: Optional[List[str]] = None):
        self.to_hmm().draw(
            filename=filename,
            highlight_path=highlight_path,
            emission_names=emission_names
        )
