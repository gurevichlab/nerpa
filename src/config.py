import time
from typing import (
    Dict,
    List,
    NamedTuple,
    Optional,
    Tuple
)
from dataclasses import dataclass
from pathlib import Path
import yaml
import dacite
from datetime import datetime
from argparse import Namespace as CommandLineArgs
import pandas as pd
import polars as pl
from collections import defaultdict

from src.general_type_aliases import AA10, AA34, Prob
from src.monomer_names_helper.monomer_names_helper import (
    antiSMASH_MonomerName,
    NerpaResidue,
    MonomerNamesHelper,
    SpecialResidues,
)
from src.monomer_names_helper.monomer_names_helper import MonomerNamesHelper
from src.pipeline.logging.logger import LoggingConfig
from src.training.hmm_parameters.norine_monomers_info import NorineMonomersInfo

@dataclass
class antiSMASH_Processing_Config:
    ANTISMASH_DOMAINS_NAMES_MAPPING: Dict[str, str]
    MAX_DISTANCE_BETWEEN_GENES: int
    MAX_VARIANTS_PER_BGC: int
    MAX_PERMUTATIONS_PER_BGC: int
    MAX_BGC_SPLITS_INTO_FRAGMENTS: int
    MAX_DISTANCE_BETWEEN_GENES_IN_THE_SAME_BLOCK: int
    DEBUG_MODE: bool
    MIN_FILES_PER_THREAD: int

    def __init__(self,
                 cfg_dict: dict,
                 args: Optional[CommandLineArgs]):
        for k, v in cfg_dict.items():
            setattr(self, k, v)
        if args is not None:
            self.DEBUG_MODE = args.debug

class AACodes(NamedTuple):
    aa10_codes: Dict[NerpaResidue, List[AA10]]
    aa34_codes: Dict[NerpaResidue, List[AA34]]

def get_aa_codes(
        aa_codes_tsv: Path,
        monomer_names_helper: MonomerNamesHelper
) -> AACodes:
    aa_codes = pd.read_csv(aa_codes_tsv, sep='\t')
    aa10_codes = defaultdict(list)
    aa34_codes = defaultdict(list)
    for _, row in aa_codes.iterrows():
        as_names: List[antiSMASH_MonomerName] = row['predictions_loose'].split('|')
        residues = {
            monomer_names_helper.parsed_name(as_name, 'antiSMASH_short').residue
            for as_name in as_names
        }

        non_nrps = monomer_names_helper.special_residues.non_nrps
        assert not any(residue in non_nrps for residue in residues), \
            f'Non-NRP residues provided as A domain specificities: {row["predictions_loose"]}'

        for residue in residues:
            aa10_codes[residue].append(AA10(row['aa10']))
            aa34_codes[residue].append(AA34(row['aa34']))
    return AACodes(aa10_codes=aa10_codes, aa34_codes=aa34_codes)


@dataclass
class SpecificityPredictionConfig:
    nerpa_specificity_prediction_model: Path
    paras_model: Optional[Path]
    paras_model_sklearn_version: Optional[str]
    a_domains_signatures: Path
    norine_monomers_info_tsv: Path
    KNOWN_AA10_CODES: Dict[NerpaResidue, List[AA10]]
    KNOWN_AA34_CODES: Dict[NerpaResidue, List[AA34]]
    SVM_SUBSTRATES: List[str]
    SVM_NOT_SUPPORTED_SCORE: float
    SVM_NO_PREDICTION_SCORE: float
    SCORING_TABLE_INDEX: str
    SCORING_TABLE_COLUMNS: List[str]
    APRIORI_RESIDUE_PROB: Dict[NerpaResidue, Prob]
    CALIBRATION_STEP_FUNCTION_STEPS_NERPA: List[Prob]
    CALIBRATION_STEP_FUNCTION_STEPS_PARAS: List[Prob]
    PSEUDO_COUNT_FRACTION: float

    ENABLE_DICTIONARY_LOOKUP: bool  # if True, use the dictionary lookup for known aa34 codes
    ENABLE_CALIBRATION: bool

    def __init__(
            self,
            nerpa_dir: Path,
            cfg_dict: dict,
            monomer_names_helper: MonomerNamesHelper,
            args: Optional[CommandLineArgs] = None
    ):
        for k, v in cfg_dict.items():
            setattr(self, k, v)
        self.nerpa_specificity_prediction_model = nerpa_dir / Path(cfg_dict['nerpa_specificity_prediction_model'])
        self.paras_model = nerpa_dir / Path(cfg_dict['paras_model'])
        self.a_domains_signatures = nerpa_dir / Path(cfg_dict['a_domains_signatures'])
        self.KNOWN_AA10_CODES, self.KNOWN_AA34_CODES = get_aa_codes(self.a_domains_signatures,
                                                                    monomer_names_helper)
        self.norine_monomers_info_tsv = nerpa_dir / Path(cfg_dict['norine_monomers_info'])
        norine_monomers_info = NorineMonomersInfo.from_tsv(self.norine_monomers_info_tsv)
        self.APRIORI_RESIDUE_PROB = (
            norine_monomers_info.residue_frequencies(
                unknown_residue=monomer_names_helper.special_residues.unknown,
                allowed_residues=monomer_names_helper.supported_residues,
                min_allowed_freq=0.01
            )
        )

        if args is not None and args.disable_dictionary_lookup is not None:
            self.ENABLE_DICTIONARY_LOOKUP = not args.disable_dictionary_lookup
        if args is not None and args.disable_calibration is not None:
            self.ENABLE_CALIBRATION = not args.disable_calibration


@dataclass
class rBAN_Config:
    rban_jar: Path
    nerpa_monomers: Path

    def __init__(self,
                 rban_cfg_dict: dict,
                 nerpa_dir: Path):
        self.rban_jar = nerpa_dir / Path(rban_cfg_dict['rban_jar'])
        self.nerpa_monomers = nerpa_dir / Path(rban_cfg_dict['nerpa_monomers'])


@dataclass
class rBAN_Output_Config:
    default_monomers_file: Path
    default_input_file: Path
    default_output_file_name: str
    putative_hybrids_input_file: Path
    putative_hybrids_output_file_name: str
    rban_output_dir: Path

    def __init__(self,
                 rban_output_cfg_dict: dict,
                 main_out_dir: Path):
        for k, v in rban_output_cfg_dict.items():
            if not k.endswith('_name'):
                setattr(self, k, main_out_dir / Path(v))

        self.default_output_file_name = rban_output_cfg_dict['default_output_file_name']
        self.putative_hybrids_output_file_name = rban_output_cfg_dict['putative_hybrids_output_file_name']


@dataclass
class rBAN_Processing_Config:
    MIN_RECOGNIZED_NODES: int
    PNP_BONDS: List[str]


@dataclass
class CppIOConfig:
    hmms_json: Path
    nrp_linearizations_json: Path
    cpp_output_json: Path

    def __init__(self,
                 cpp_cfg_dict: dict,
                 main_out_dir: Path):
            for k, v in cpp_cfg_dict.items():
                setattr(self, k, main_out_dir / Path(v))

    def to_dict(self):
        return {k: str(v) for k, v in self.__dict__.items()}


@dataclass
class MatchingConfig:
    max_num_matches_per_bgc: int
    max_num_matches_per_nrp: int  # 0 means no limit
    min_num_matches_per_bgc: int
    min_num_matches_per_nrp: int  # 0 means no limit
    max_num_matches: int
    checkpoints_heuristic: bool

    def __init__(self,
                 cfg_dict: dict,
                 args: Optional[CommandLineArgs]):
        for k, v in cfg_dict.items():
            setattr(self, k, v)
        if args is None:
            return

        for field_name in cfg_dict:
            arg_value = getattr(args, field_name, None)
            if arg_value is not None:
                setattr(self, field_name, arg_value)


@dataclass
class OutputConfig:
    main_out_dir: Path
    symlink_to_latest: Optional[Path]
    configs_output: Path
    antismash_out_dir: Path
    bgcs: Path
    bgc_variants: Path
    bgc_representatives: Path
    nrp_variants: Path
    nrp_representatives: Path
    nrp_images_dir: Path
    rban_graphs: Path
    parsed_rban_records: Path
    draw_molecules: bool
    matches_details: Path
    report: Path
    html_report: Path
    logo: Path  # seems a bit out of place here
    rban_output_config: rBAN_Output_Config
    cpp_io_config: CppIOConfig
    hmms_nerpa_ms_json: Path
    for_nerpa_ms_dir: Path  # data only Nerpa-MS needs after the Nerpa run

    bgc_variants_no_calibration_dir: Path  # for debugging

    def __init__(self,
                 output_cfg_dict: dict,
                 nerpa_dir: Path,
                 main_out_dir: Path,
                 args: Optional[CommandLineArgs]):
        for k, v in output_cfg_dict.items():
            if k not in ('rban_output_config',
                         'draw_molecules',
                         'cpp_io_config'):
                setattr(self, k, main_out_dir / Path(v))
        self.rban_output_config = rBAN_Output_Config(output_cfg_dict['rban_output_config'],
                                                     main_out_dir)
        self.cpp_io_config = CppIOConfig(output_cfg_dict['cpp_io_config'],
                                         main_out_dir)
        if args is not None and args.skip_molecule_drawing is not None:
            self.draw_molecules = not args.skip_molecule_drawing
        else:
            self.draw_molecules = True

        self.main_out_dir = main_out_dir
        self.logo = nerpa_dir / Path(output_cfg_dict['logo'])
        self.symlink_to_latest = main_out_dir.parent / Path(output_cfg_dict['symlink_to_latest']) \
            if args is None or args.output_dir is None \
            else None  # no symlink if output directory is specified
        if self.symlink_to_latest == self.main_out_dir:
            raise ValueError(f'Invalid output directory: the path {self.symlink_to_latest} is reserved')


@dataclass
class Config:
    nerpa_dir: Path
    configs_dir: Path
    monomers_config: Path
    antismash_processing_config: antiSMASH_Processing_Config
    specificity_prediction_config: SpecificityPredictionConfig
    rban_config: rBAN_Config
    rban_processing_config: rBAN_Processing_Config
    hmm_scoring_config: Path
    matching_config: MatchingConfig
    cpp_matcher_exec: Path
    output_config: OutputConfig
    logging_config: LoggingConfig


def get_default_output_dir(cfg: dict) -> Path:
    while (out_dir := (Path.cwd() / Path(cfg['default_results_root_dirname']) /
              Path(datetime.now().strftime('%Y-%m-%d_%H-%M-%S')))).exists():
        time.sleep(1)
    return out_dir


def load_monomer_names_helper(
        monomers_cfg_file: Path,
        nerpa_dir: Path
) -> MonomerNamesHelper:
    monomers_cfg = yaml.safe_load(monomers_cfg_file.open('r'))

    return MonomerNamesHelper(
        names_table_path=nerpa_dir / monomers_cfg['monomer_names_table'],
        supported_residues=monomers_cfg['supported_residues'],
        special_residues=SpecialResidues.from_config(monomers_cfg['special_residues']),
        codes_table_path=nerpa_dir / monomers_cfg['monomer_codes_table']
    )


def load_config(args: Optional[CommandLineArgs] = None) -> Config:
    nerpa_dir = Path(__file__).parent.parent.resolve()
    custom_configs_dir: Path | None = getattr(args, "configs_dir", None)
    configs_dir = (
        custom_configs_dir.resolve() if custom_configs_dir is not None else nerpa_dir / "configs"
    )
    cfg = yaml.safe_load((configs_dir / "config.yaml").read_text())

    def config_path(key: str) -> Path:
        path = Path(cfg[key])
        # The bundled config.yaml uses a leading "configs/" for sibling files.
        if path.is_relative_to("configs"):
            path = path.relative_to("configs")
        return configs_dir / path

    main_out_dir = args.output_dir.resolve() \
        if args is not None and args.output_dir is not None \
        else get_default_output_dir(cfg)
    monomer_names_helper = load_monomer_names_helper(
        config_path("monomers_config"),
        nerpa_dir
    )

    antismash_processing_cfg_dict = yaml.safe_load((nerpa_dir / cfg['antismash_processing_config']).open('r'))
    antismash_processing_cfg = antiSMASH_Processing_Config(antismash_processing_cfg_dict,
                                                           args)

    specificity_prediction_cfg_dict = yaml.safe_load((nerpa_dir / cfg['specificity_prediction_config']).open('r'))
    specificity_prediction_cfg = SpecificityPredictionConfig(nerpa_dir,
                                                             specificity_prediction_cfg_dict,
                                                             monomer_names_helper,
                                                             args)

    rban_cfg_dict = yaml.safe_load((nerpa_dir / cfg['rban_config']).open('r'))
    rban_cfg = rBAN_Config(rban_cfg_dict, nerpa_dir)

    rban_processing_cfg_dict = yaml.safe_load((nerpa_dir / cfg['rban_processing_config']).open('r'))
    rban_processing_cfg = dacite.from_dict(rBAN_Processing_Config, rban_processing_cfg_dict)

    output_cfg_dict = yaml.safe_load((nerpa_dir / cfg['output_config']).open('r'))
    output_cfg = OutputConfig(output_cfg_dict, nerpa_dir, main_out_dir, args)

    logging_cfg_dict = yaml.safe_load((nerpa_dir / cfg['logging_config']).open('r'))
    logging_cfg = LoggingConfig(logging_cfg_dict, nerpa_dir, main_out_dir)

    matching_cfg_dict = yaml.safe_load((nerpa_dir / cfg['matching_config']).open('r'))
    matching_cfg = MatchingConfig(matching_cfg_dict, args)

    return Config(
        antismash_processing_config=antismash_processing_cfg,
        configs_dir=configs_dir,
        nerpa_dir=nerpa_dir,
        specificity_prediction_config=specificity_prediction_cfg,
        rban_config=rban_cfg,
        rban_processing_config=rban_processing_cfg,
        hmm_scoring_config=nerpa_dir / cfg['hmm_scoring_config'],
        output_config=output_cfg,
        logging_config=logging_cfg,
        monomers_config=nerpa_dir / cfg['monomers_config'],
        matching_config=matching_cfg,
        cpp_matcher_exec=nerpa_dir / cfg['cpp_matcher_exec']
    )
