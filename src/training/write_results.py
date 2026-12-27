from pathlib import Path
import shutil

import polars as pl
import yaml

from src.build_output.write_results import write_yaml
from src.build_output.json_io import write_json
from src.training.hmm_parameters.emission_probabilities.hmm_infer_emission_params import EmissionParams
from src.training.hmm_parameters.training_types import (
    HMM_Chosen_Steps_df,
    Estimated_Transition_Probs,
)


def create_new_configs(
        old_configs_dir: Path,
        config_updates_dir: Path,
        new_configs_dir: Path,
) -> None:
    new_configs_dir.mkdir(exist_ok=True, parents=True)
    for old_config in old_configs_dir.iterdir():
        target = new_configs_dir / old_config.name
        update = config_updates_dir / old_config.name
        if not update.is_file():
            shutil.copy2(old_config, target)
        elif target.suffix in (".yml", ".yaml"):
            config = yaml.safe_load(old_config.read_text())
            config.update(yaml.safe_load(update.read_text()))
            write_yaml(config, target)
        else:
            shutil.copy2(update, target)

    for update in config_updates_dir.iterdir():
        if not (old_configs_dir / update.name).exists():
            shutil.copy2(update, new_configs_dir / update.name)


def write_params(
        estimated_transition_probs: Estimated_Transition_Probs,
        emission_params: EmissionParams,
        data_for_training: HMM_Chosen_Steps_df,
        old_configs_dir: Path,
        output_dir: Path
):
    output_dir.mkdir(exist_ok=True, parents=True)
    data_for_training.write_tsv(output_dir / 'data_for_training.tsv')
    estimated_transition_probs.write_tsv(output_dir / 'estimated_transition_probs.tsv')

    write_json(emission_params._asdict(), output_dir / 'emission_params.json')

    config_updates_dir = output_dir / 'config_updates'
    config_updates_dir.mkdir(exist_ok=True, parents=True)

    write_yaml(
        {
        'CALIBRATION_STEP_FUNCTION_STEPS_PARAS': emission_params.step_function
        },
        config_updates_dir / 'specificity_prediction_config.yaml'
    )
    transition_table = "hmm_transition_weights.tsv"
    modification_table = "modification_likelihoods.tsv"
    estimated_transition_probs.write_tsv(config_updates_dir / transition_table)
    pl.DataFrame(emission_params.modifications_frequences).write_csv(
        config_updates_dir / modification_table, separator="\t"
    )

    scoring_config_name = "hmm_scoring_config.yaml"
    scoring_config = yaml.safe_load((old_configs_dir / scoring_config_name).read_text())
    emission_config = scoring_config["emission_parameters"]
    emission_config.pop("modification_frequencies", None)
    emission_config["modification_likelihoods"] = modification_table
    write_yaml(
        {
            "edge_weight_parameters": transition_table,
            "emission_parameters": emission_config,
        },
        config_updates_dir / scoring_config_name,
    )

    new_configs_dir = output_dir / "new_configs"

    create_new_configs(
        old_configs_dir,
        config_updates_dir,
        new_configs_dir
    )
