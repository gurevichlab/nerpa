from pathlib import Path

import yaml

from src.aa_specificity_prediction_model.specificity_prediction_helper import SpecificityPredictionHelper
from src.antismash_parsing.bgc_variant_types import BGC_Variant_ID, BGC_Variants_Info
from src.config import load_config
from src.hmm.detailed_hmm import DetailedHMM
from src.hmm.hmm_scoring_config import HMMScoringConfig
from src.hmm.hmm_scoring_helper import HMMScoringHelper
from src.hmm.hmm_scoring_types import ScoringSchemeName
from src.monomer_names_helper.monomer_names_helper import MonomerNamesHelper
from src.rban_parsing.rban_parser import Parsed_rBAN_Record
from src.rban_parsing.retrieve_nrp_variants import build_monomer
from src.training.hmm_parameters.norine_monomers_info import NorineMonomersInfo


def get_candidate_alignments(
    groups: dict[str, dict],
    bgc_variants_info: BGC_Variants_Info,
    monomer_names_helper: MonomerNamesHelper,
    results_dir: Path,
) -> dict[str, list[dict]]:
    if not groups:
        return {}

    config = load_config()
    saved_scoring_config = results_dir / "configs" / config.hmm_scoring_config.name
    norine_path = config.nerpa_dir / yaml.safe_load(config.monomers_config.read_text())["norine_monomers_info"]
    scoring_helper = HMMScoringHelper(
        HMMScoringConfig(
            config.nerpa_dir,
            saved_scoring_config if saved_scoring_config.is_file() else config.hmm_scoring_config,
            SpecificityPredictionHelper(config.specificity_prediction_config, monomer_names_helper),
            NorineMonomersInfo.from_tsv(norine_path),
        ),
        monomer_names_helper,
    )
    bgc_variants = {variant.bgc_variant_id: variant for variant in bgc_variants_info.bgc_variants}
    hmms: dict[BGC_Variant_ID, DetailedHMM] = {}
    alignments: dict[str, list[dict]] = {}
    for group in groups.values():
        for candidate_id, candidate in group["new_variants"].items():
            bgc_id = BGC_Variant_ID.from_dict(candidate["bgc_variant_id"])
            if bgc_id not in hmms:
                hmms[bgc_id] = DetailedHMM.from_bgc_variant(bgc_variants[bgc_id], scoring_helper)
            record = Parsed_rBAN_Record.from_dict(candidate["new_record"])
            monomers = [
                build_monomer(record.monomers[idx], idx, monomer_names_helper)
                for idx in candidate["linearization"]
            ]
            alignment = hmms[bgc_id].path_to_alignment(candidate["hmm_path"], monomers, ScoringSchemeName.NERPA_MS)
            alignments[candidate_id] = [step.to_dict() for step in alignment]
    return alignments
