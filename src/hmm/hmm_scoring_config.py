from ast import literal_eval
from collections import defaultdict
import math
from math import log
from typing import (
    Dict,
    List,
    NamedTuple
)

import polars as pl
from src.aa_specificity_prediction_model.specificity_prediction_helper import SpecificityPredictionHelper
from src.general_type_aliases import (
    LogProb,
     Prob,
)
from src.antismash_parsing.genomic_context import (
    ModuleGenomicContext,
    ModuleGenomicContextFeature
)
from src.generic.numeric import safe_log
from src.hmm.hmm_auxiliary_types import DetailedHMMEdgeType, DetailedHMMStateType
from src.hmm.hmm_scoring_types import (
    LogProbScoreComponents,
    ScoringScheme,
    ScoringSchemeName,
)

from dataclasses import dataclass
from pathlib import Path
import yaml
from copy import deepcopy

from src.monomer_names_helper.monomer_names_helper import (
    Chirality,
    NRP_Monomer,
    NerpaResidue,
    MonomerNamesHelper,
    MonomersDefaultFrequencies,
)
from src.training.hmm_parameters.norine_monomers_info import NorineMonomersInfo
from src.training.hmm_parameters.emission_probabilities.modifications_schema import (
    ModificationsProbs_df,
    MODIFICATION_TYPE,
    ModificationsProbsSchema
)

from src.training.hmm_parameters.training_types import Estimated_Transition_Probs_Schema

ST = DetailedHMMStateType
ET = DetailedHMMEdgeType
MGF = ModuleGenomicContextFeature
GC = ModuleGenomicContext

class ChiralityMatch(NamedTuple):
    bgc_epim: bool
    nrp_chr: Chirality

class MethylationMatch(NamedTuple):
    bgc_meth: bool
    nrp_meth: bool


            
def load_methylation_score(
        mod_freqs_df: ModificationsProbs_df
) -> Dict[MethylationMatch, LogProb]:
    MT = MODIFICATION_TYPE
    MPS = ModificationsProbsSchema

    meth_freqs_df = mod_freqs_df.df.filter(
        pl.col(MPS.MODIFICATION) == MT.METHYLATION
    )
    return {
        MethylationMatch(
            bgc_meth=row[MPS.PRESENT_IN_BGC],
            nrp_meth=row[MPS.PRESENT_IN_NRP]
        ):
        log(row[MPS.PROBABILITY])

        for row in meth_freqs_df.iter_rows(named=True)
    }


def load_chirality_score(
        mod_freqs_df: ModificationsProbs_df,
        norine_monomers_info: NorineMonomersInfo,
) -> Dict[ChiralityMatch, LogProb]:
    MT = MODIFICATION_TYPE
    MPS = ModificationsProbsSchema

    chr_freqs_df = mod_freqs_df.df.filter(
        pl.col(MPS.MODIFICATION) == MT.EPIMERIZATION
    )

    chr_score: Dict[ChiralityMatch, LogProb] = {}
    # for known chirality, we use the estimated probabilities directly
    for row in chr_freqs_df.iter_rows(named=True):
        nrp_chr = (
            Chirality.D
            if row[MPS.PRESENT_IN_NRP]
            else Chirality.L
        )
        chr_match = ChiralityMatch(
            bgc_epim=row[MPS.PRESENT_IN_BGC],
            nrp_chr=nrp_chr
        )
        chr_score[chr_match] = log(row[MPS.PROBABILITY])

    # for unknown chirality, we compute the weighted average,
    # based on the adundance of D chirality in the Norine monomers database
    default_d_chr_freq = (
        norine_monomers_info
        .modification_frequencies()
        [MT.EPIMERIZATION]
    )

    for bgc_epim in (False, True):
        chr_match_unk = ChiralityMatch(
            bgc_epim=bgc_epim, nrp_chr=Chirality.UNKNOWN
        )
        chr_match_nrp_false = ChiralityMatch(
            bgc_epim=bgc_epim, nrp_chr=Chirality.L
        )
        chr_match_nrp_true = ChiralityMatch(
            bgc_epim=bgc_epim, nrp_chr=Chirality.D
        )
        chr_score[chr_match_unk] = (
            default_d_chr_freq * chr_score[chr_match_nrp_true]
            + (1 - default_d_chr_freq) * chr_score[chr_match_nrp_false]
        )

    return chr_score

import math
from src.generic.numeric import clamp

def load_edge_weight_params(
        path: Path,
) -> Dict[
    DetailedHMMStateType,
    Dict[
        ModuleGenomicContext,
        Dict[DetailedHMMEdgeType, LogProb],
    ],
]:
    edge_weights_cfg = pl.read_csv(path, separator="\t")
    columns = Estimated_Transition_Probs_Schema
    min_allowed_log_prob = -3  # a quick fix because I am too lazy to update training right now
    max_allowed_log_prob = math.log(1 - math.e ** min_allowed_log_prob)

    parsed_data: Dict[
        DetailedHMMStateType,
        Dict[
            ModuleGenomicContext,
            Dict[DetailedHMMEdgeType, LogProb],
        ],
    ] = defaultdict(lambda: defaultdict(dict))

    for row in edge_weights_cfg.iter_rows(named=True):
        state_type = DetailedHMMStateType[row[columns.STATE_TYPE]]
        edge_type = DetailedHMMEdgeType[row[columns.EDGE_TYPE]]
        gc = frozenset(
            ModuleGenomicContextFeature[feature_str]
            for feature_str in literal_eval(row[columns.RELEVANT_GC])
        )

        prob: float = row[columns.PROB]
        match prob:
            case 0.0:
                log_prob = -math.inf
            case 1.0:
                log_prob = 0.0
            case _:
                log_prob = clamp(
                    math.log(prob),
                    min_allowed_log_prob,
                    max_allowed_log_prob,
                )

        parsed_data[state_type][gc][edge_type] = log_prob

    return parsed_data


def compute_average_paras_log_probs(
        average_bgc_residue_probs: Dict[NerpaResidue, Prob],
        methylation_score: Dict[MethylationMatch, LogProb],
        chirality_score: Dict[ChiralityMatch, LogProb],
        methylation_freq: Prob,
        epimerization_freq: Prob
) -> Dict[NRP_Monomer, LogProbScoreComponents]:
    average_paras_logprobs: Dict[
        NRP_Monomer,
        LogProbScoreComponents
    ] = {}
    for residue, residue_freq in average_bgc_residue_probs.items():
        for nrp_meth in (False, True):
            for nrp_chr in Chirality:
                methylation_prob = (
                    methylation_freq
                    * math.exp(
                        methylation_score[
                            MethylationMatch(
                                bgc_meth=True,
                                nrp_meth=nrp_meth,
                            )
                        ]
                    )
                    + (1 - methylation_freq)
                    * math.exp(
                        methylation_score[
                            MethylationMatch(
                                bgc_meth=False,
                                nrp_meth=nrp_meth,
                            )
                        ]
                    )
                )
                chirality_prob = (
                    epimerization_freq
                    * math.exp(
                        chirality_score[
                            ChiralityMatch(
                                bgc_epim=True,
                                nrp_chr=nrp_chr,
                            )
                        ]
                    )
                    + (1 - epimerization_freq)
                    * math.exp(
                        chirality_score[
                            ChiralityMatch(
                                bgc_epim=False,
                                nrp_chr=nrp_chr,
                            )
                        ]
                    )
                )

                monomer = NRP_Monomer(
                    residue=residue,
                    methylated=nrp_meth,
                    chirality=nrp_chr
                )
                average_paras_logprobs[monomer] = (
                    LogProbScoreComponents(
                        residue_score=log(residue_freq),
                        methylation_score=log(methylation_prob),
                        chirality_score=log(chirality_prob),
                    )
                )

    return average_paras_logprobs


def load_paras_avg_residue_scores(
        paras_results_tsv: Path,
        specificity_prediction_helper: SpecificityPredictionHelper,
) -> Dict[NerpaResidue, Prob]:
    assert specificity_prediction_helper.DEFAULT_MODEL == 'paras', \
        'PARAS residue frequencies can be loaded only if PARAS is used as the default specificity prediction model.'
    paras_results: pl.DataFrame = (
        pl.read_csv(paras_results_tsv, separator='\t')
    )
    predictions_by_id_df: pl.DataFrame = (
        paras_results
        .group_by("id", maintain_order=True)
        .agg(
            substrates=pl.col("substrate"),
            scores=pl.col("score"),
        )
    )
    paras_predictions: List[Dict[str, float]] = [
        dict(zip(row["substrates"], row["scores"]))
        for row in predictions_by_id_df.iter_rows(named=True)
    ]

    predictions = [
        specificity_prediction_helper.paras_predictions_to_nerpa_predictions(a_domain_prediction)
        for a_domain_prediction in paras_predictions
    ]

    calibrated_predictions = [
        specificity_prediction_helper.calibrate_scores(
            prediction,
            specificity_prediction_helper._calibration_step_function_paras
        )
        for prediction in predictions
    ]

    residues = calibrated_predictions[0].keys()
    averaged_predictions = {
        res: (
            sum(pred[res] for pred in calibrated_predictions)
            / len(calibrated_predictions)
        )
        for res in residues
    }

    assert math.isclose(sum(averaged_predictions.values()), 1.0, rel_tol=1e-4), \
        f'Total score of averaged PARAS predictions is {sum(averaged_predictions.values())}, expected 1.0'

    return averaged_predictions


def compute_insert_log_prob_components(
        insert_residue_probabilities: Dict[NerpaResidue, Prob],
        norine_mods_freqs: Dict[MODIFICATION_TYPE, Prob],
) -> dict[NRP_Monomer, LogProbScoreComponents]:
    insert_log_prob_components: dict[NRP_Monomer, LogProbScoreComponents] = {}
    for residue in insert_residue_probabilities:
        for methylated in (False, True):
            for chirality in Chirality:
                residue_score = log(
                    insert_residue_probabilities[residue]
                )

                methylation_freq = norine_mods_freqs[
                    MODIFICATION_TYPE.METHYLATION
                ]
                methylation_score = log(
                    methylation_freq
                    if methylated
                    else 1 - methylation_freq
                )

                d_chirality_freq = norine_mods_freqs[
                    MODIFICATION_TYPE.EPIMERIZATION
                ]
                match chirality:
                    case Chirality.D:
                        chirality_score = log(d_chirality_freq)
                    case Chirality.L:
                        chirality_score = log(1 - d_chirality_freq)
                    case Chirality.UNKNOWN:
                        chirality_score = (
                            d_chirality_freq * log(d_chirality_freq)
                            + (1 - d_chirality_freq) * log(1 - d_chirality_freq)
                        )

                monomer = NRP_Monomer(
                    residue=residue,
                    methylated=methylated,
                    chirality=chirality,
                )

                insert_log_prob_components[monomer] = LogProbScoreComponents(
                    residue_score=residue_score,
                    methylation_score=methylation_score,
                    chirality_score=chirality_score,
                )

    return insert_log_prob_components


class HMMScoringConfig:
    methylation_score: Dict[MethylationMatch, LogProb]
    chirality_score: Dict[ChiralityMatch, LogProb]
    scoring_schemes: Dict[ScoringSchemeName, ScoringScheme]

    edge_weight_parameters: Dict[
        DetailedHMMStateType,
        Dict[
            ModuleGenomicContext,
            Dict[DetailedHMMEdgeType, LogProb],
        ],
    ]

    # probability that an inserted monomer has unknown residue
    insert_unknown_freq: Prob
    insert_residue_probabilities: Dict[NerpaResidue, Prob]
    _insert_log_prob_components: Dict[NRP_Monomer, LogProbScoreComponents]

    # residue frequencies estimated from the Norine database
    norine_residue_freqs: Dict[NerpaResidue, Prob]
    # METHYLATION and EPIMERIZATION frequencies estimated from the Norine database
    norine_mods_freqs: Dict[MODIFICATION_TYPE, Prob]

    def __init__(
            self,
            nerpa_dir: Path,
            path_to_config: Path,
            specificity_prediction_helper: SpecificityPredictionHelper,
            norine_monomers_info: NorineMonomersInfo,
    ):
        cfg = yaml.safe_load(path_to_config.read_text())
        mod_freqs_df = ModificationsProbs_df(
            pl.read_csv(
                path_to_config.parent / cfg["emission_parameters"]["modification_likelihoods"],
                separator="\t",
            )
        )

        self.methylation_score: Dict[MethylationMatch, LogProb] = (
            load_methylation_score(mod_freqs_df)
        )
        self.chirality_score: Dict[ChiralityMatch, LogProb] = (
            load_chirality_score(mod_freqs_df, norine_monomers_info)
        )

        paras_prediction_tsv: Path = nerpa_dir / cfg['paras_predictions_table']
        average_paras_residue_probs: Dict[NerpaResidue, Prob] = (
            load_paras_avg_residue_scores(
                paras_prediction_tsv,
                specificity_prediction_helper,
            )
        )
        average_paras_log_probs: dict[NRP_Monomer, LogProbScoreComponents] = (
            compute_average_paras_log_probs(
                average_bgc_residue_probs=average_paras_residue_probs,
                methylation_freq=cfg["emission_parameters"]["mibig_methylation_freq"],
                epimerization_freq=cfg["emission_parameters"]["mibig_epimerization_freq"],
                methylation_score=self.methylation_score,
                chirality_score=self.chirality_score,
            )
        )

        monomer_names_helper: MonomerNamesHelper = (
            specificity_prediction_helper.monomer_names_helper
        )
        self.norine_residue_freqs: Dict[NerpaResidue, Prob] = (
            norine_monomers_info.residue_frequencies(
                unknown_residue=monomer_names_helper.special_residues.unknown,
                allowed_residues=set(monomer_names_helper.all_residues()),
                min_allowed_freq=0.01, # TODO: put in config
            )
        )
        self.norine_mods_freqs: Dict[MODIFICATION_TYPE, Prob] = (
            norine_monomers_info.modification_frequencies()
        )
        self.insert_unknown_freq = Prob(
            cfg["emission_parameters"]["insert_unknown_freq"]
        )
        insert_residue_scale = (
            (1 - self.insert_unknown_freq)
            / (1 - self.norine_residue_freqs[monomer_names_helper.special_residues.unknown])
        )
        self.insert_residue_probabilities = {
            residue: probability * insert_residue_scale
            for residue, probability in self.norine_residue_freqs.items()
        }
        self.insert_residue_probabilities[monomer_names_helper.special_residues.unknown] = (
            self.insert_unknown_freq
        )

        assert math.isclose(
            sum(self.insert_residue_probabilities.values()),
            1.0,
        )

        self._insert_log_prob_components = compute_insert_log_prob_components(
            insert_residue_probabilities=self.insert_residue_probabilities,
            norine_mods_freqs=self.norine_mods_freqs,
        )

        monomer_residues = {
            monomer.residue
            for monomer in monomer_names_helper.mon_to_int
        }
        assert (
            set(self.insert_residue_probabilities) == monomer_residues
        ), (
            "Insertion residue probabilities do not match the monomer "
            "alphabet.\n"
            "Probably some Nerpa residues are missing in Norine.\n"
            f"insert - alphabet: "
            f"{set(self.insert_residue_probabilities) - monomer_residues}\n"
            f"alphabet - insert: "
            f"{monomer_residues - set(self.insert_residue_probabilities)}"
        )

        self.edge_weight_parameters = load_edge_weight_params(
            path_to_config.parent / cfg["edge_weight_parameters"]
        )

        # Fill in background probabilities for special monomers like PKS and NOT_NRPS from the insert log prob components, since they are not present in the average PARAS log probabilities.
        paras_derived_background_logprobs = deepcopy(average_paras_log_probs)
        for monomer, lp_components in self._insert_log_prob_components.items():
            if monomer not in paras_derived_background_logprobs:
                paras_derived_background_logprobs[monomer] = lp_components
            
        self.scoring_schemes = {
            ScoringSchemeName.LOG_PROBS: ScoringScheme(
                include_chirality=True,
                allow_unknown_chirality=True,
                background_log_probs=None,
            ),
            ScoringSchemeName.NERPA: ScoringScheme(
                include_chirality=True,
                allow_unknown_chirality=True,
                background_log_probs=paras_derived_background_logprobs
            ),
            ScoringSchemeName.NERPA_MS: ScoringScheme(
                include_chirality=False,
                allow_unknown_chirality=True,
                background_log_probs=paras_derived_background_logprobs
            ),

            ScoringSchemeName.P_VALUES_LOG_PROBS: ScoringScheme(
                include_chirality=True,
                allow_unknown_chirality=False,
                background_log_probs=None,
            ),
            ScoringSchemeName.P_VALUES_LOG_ODDS: ScoringScheme(
                include_chirality=True,
                allow_unknown_chirality=False,
                background_log_probs=paras_derived_background_logprobs
            ),
        }

    def insert_log_prob_components_for_monomer(
            self,
            monomer: NRP_Monomer
    ) -> LogProbScoreComponents:
        if monomer.is_pks_hybrid:
            raise ValueError(
                f"Cannot compute insert log prob components for PKS hybrid monomer: {monomer}"
            )
        return self._insert_log_prob_components[monomer]

    def average_nrp_monomer_probability(
            self,
            nrp_monomer: NRP_Monomer,
    ) -> Prob:
        residue_probability = self.norine_residue_freqs[
            nrp_monomer.residue
        ]

        methylation_frequency = self.norine_mods_freqs[
            MODIFICATION_TYPE.METHYLATION
        ]
        methylation_probability = (
            methylation_frequency
            if nrp_monomer.methylated
            else 1 - methylation_frequency
        )

        d_chirality_frequency = self.norine_mods_freqs[
            MODIFICATION_TYPE.EPIMERIZATION
        ]
        match nrp_monomer.chirality:
            case Chirality.D:
                chirality_probability = d_chirality_frequency
            case Chirality.L:
                chirality_probability = 1 - d_chirality_frequency
            case Chirality.UNKNOWN:
                raise ValueError(
                    "Average-NRP probability requires known chirality"
                )

        return (
            residue_probability
            * methylation_probability
            * chirality_probability
        )
