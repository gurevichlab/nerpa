from collections import defaultdict, Counter
from itertools import chain, islice
from typing import (
    Dict,
    List,
    Optional,
    Tuple
)

from joblib import delayed, Parallel

from src.antismash_parsing.antismash_parser_types import BGC_ID
from src.config import MatchingConfig
from src.hmm.detailed_hmm import DetailedHMM
from src.hmm.hmm import HMM
from src.hmm.hmm_scoring_types import ScoringSchemeName
from src.matching.hmm_match import HMM_Match
from src.hmm.viterbi_algorithm import get_opt_path_with_score
from src.monomer_names_helper.monomer_names_helper import MonomerNamesHelper
from src.pipeline.logging.logger import NerpaLogger
from src.rban_parsing.get_linearizations import (
    Linearization,
    NRP_Linearizations,
    num_linearizations,
    to_mon_codes,
)


def get_best_match_for_nrp(hmm: HMM,
                           nrp_linearizations: NRP_Linearizations,
                           monomer_names_helper: MonomerNamesHelper) -> HMM_Match:

    def match_for_linearization(linearization: Linearization) -> HMM_Match:
        mon_codes, rban_idxs = to_mon_codes(linearization, monomer_names_helper)
        score, opt_path = get_opt_path_with_score(hmm, mon_codes)
        return HMM_Match(score=score,
                         scoring_scheme=hmm.scoring_scheme,
                         bgc_variant_id=hmm.bgc_variant_id,
                         nrp_id=nrp_linearizations.nrp_id,
                         nrp_linearization=rban_idxs,
                         optimal_path=opt_path)

    return max((match_for_linearization(linearization)
                for linearization in nrp_linearizations.non_iterative),
               key=lambda match: match.score)


def get_matches_for_hmm(detailed_hmm: DetailedHMM,
                        nrp_linearizations_all: List[NRP_Linearizations],
                        matching_cfg: MatchingConfig,
                        log=None) -> List[HMM_Match]:
    if log is not None:
        log.info(f'Processing BGC {detailed_hmm.bgc_variant.bgc_variant_id.bgc_id.antiSMASH_file} '
                 f'variant {detailed_hmm.bgc_variant.bgc_variant_id.variant_idx}')

    max_num_matches_per_bgc_variant = matching_cfg.max_num_matches_per_bgc \
        if matching_cfg.max_num_matches_per_bgc != 0 else None

    hmm = detailed_hmm.to_hmm(ScoringSchemeName.NERPA)
    matches = [get_best_match_for_nrp(hmm, nrp_linearizations,
                                      detailed_hmm.hmm_helper.monomer_names_helper)
               for nrp_linearizations in nrp_linearizations_all]

    return list(islice(sorted(matches, key=lambda match: match.score, reverse=True),
                       max_num_matches_per_bgc_variant))



def get_matches_for_nrp(nrp_linearization: NRP_Linearizations,
                        detailed_hmms: List[DetailedHMM],
                        matching_cfg: MatchingConfig,
                        log=None) -> List[HMM_Match]:
    if log is not None:
        log.info(f'Processing NRP {nrp_linearization.nrp_id}')

    max_num_matches_per_nrp = matching_cfg.max_num_matches_per_nrp \
        if matching_cfg.max_num_matches_per_nrp != 0 else None

    matches = [get_best_match_for_nrp(detailed_hmm.to_hmm(ScoringSchemeName.NERPA),
                                      nrp_linearization,
                                      detailed_hmm.hmm_helper.monomer_names_helper)
               for detailed_hmm in detailed_hmms]

    return list(islice(sorted(matches, key=lambda match: match.score, reverse=True),
                       max_num_matches_per_nrp))


def get_all_hmm_matches(hmms: List[DetailedHMM],
                        nrp_linearizations: List[NRP_Linearizations],
                        matching_cfg: MatchingConfig,
                        num_threads: int = 1,
                        log: Optional[NerpaLogger] = None) -> List[HMM_Match]:
    if log is not None:
        total_linearizations = sum(num_linearizations(nrp_linearization)
                                   for nrp_linearization in nrp_linearizations)
        log.info(f'Matching {len(hmms)} BGC variants against {total_linearizations} NRP linearizations')

    matches_for_hmms = list(
        chain(*Parallel(n_jobs=num_threads,  backend="loky")(
            delayed(get_matches_for_hmm)(hmm, nrp_linearizations,
                                         matching_cfg,
                                         log=None)
            for hmm in hmms))
    )
    matches_for_nrps = list(
        chain(*Parallel(n_jobs=num_threads,  backend="loky")(
            delayed(get_matches_for_nrp)(nrp_linearization,
                                         hmms,
                                         matching_cfg,
                                         log=None)
            for nrp_linearization in nrp_linearizations))
    )
    return matches_for_hmms + matches_for_nrps


NRP_ID = str

def filter_and_sort_matches(
        matches: List[HMM_Match],
        config: MatchingConfig
) -> List[HMM_Match]:
    # Step 0: Keep only the top match per (BGC, NRP) pair
    matches_map: Dict[Tuple[BGC_ID, NRP_ID], List[HMM_Match]] = defaultdict(list)

    for m in matches:
        nrp_id = m.nrp_id
        bgc_id = m.bgc_variant_id.bgc_id
        matches_map[(bgc_id, nrp_id)].append(m)

    unique_matches: list[HMM_Match] = [
        max(matches_for_bgc_nrp, key=lambda m: m.score)
        for matches_for_bgc_nrp in matches_map.values()
    ]

    # Step 1: Sort all matches by descending score
    sorted_matches: list[HMM_Match] = sorted(
        unique_matches,
        key=lambda m: m.score,
        reverse=True
    )

    # Step 2: Keep only top matches per BGC and top matches per NRP
    bgc_counts: Dict[BGC_ID, int] = Counter()
    nrp_counts: Dict[NRP_ID, int] = Counter()
    top_matches: list[HMM_Match] = []

    for m in sorted_matches:
        bgc_id = m.bgc_variant_id.bgc_id
        nrp_id = m.nrp_id

        can_add_for_bgc = bgc_counts[bgc_id] < config.max_num_matches_per_bgc or config.max_num_matches_per_bgc == 0
        can_add_for_nrp = nrp_counts[nrp_id] < config.max_num_matches_per_nrp or config.max_num_matches_per_nrp == 0
        should_add_for_bgc = bgc_counts[bgc_id] < config.min_num_matches_per_nrp
        should_add_for_nrp = nrp_counts[nrp_id] < config.min_num_matches_per_bgc

        if (can_add_for_bgc and can_add_for_nrp) or should_add_for_bgc or should_add_for_nrp:
            top_matches.append(m)
            bgc_counts[bgc_id] += 1
            nrp_counts[nrp_id] += 1

    # Step 3: Limit total number of matches
    if config.max_num_matches > 0:
        top_matches = top_matches[:config.max_num_matches]

    return top_matches


def get_hmm_matches(hmms: List[DetailedHMM],
                    nrp_linearizations: List[NRP_Linearizations],
                    matching_cfg: MatchingConfig,
                    num_threads: int = 1,
                    log: Optional[NerpaLogger] = None) -> List[HMM_Match]:
    matches = get_all_hmm_matches(hmms, nrp_linearizations, matching_cfg, num_threads, log)

    if log is not None:
        log.info('Matches obtained.')

    matches = filter_and_sort_matches(matches, matching_cfg)

    """
    if log is not None:
        log.info('Estimating p-values for matches...')
    # Estimate p-values for the matches
    bgc_variants_in_matches = {match.bgc_variant_id: match for match in matches}
    DetailedHMM.set_p_value_estimators_for_hmms([hmm for hmm in hmms
                                                 if hmm.bgc_variant.bgc_variant_id in bgc_variants_in_matches],
                                                num_threads)
    
    if log is not None:
        log.info('P-values obtained. Filtering and sorting matches...')
    """


    if log is not None:
        log.info(f'Obtained {len(matches)} matches after filtering and sorting.')

    return matches
