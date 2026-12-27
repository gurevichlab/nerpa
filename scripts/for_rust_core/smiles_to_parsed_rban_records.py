"""Run Nerpa's rBAN preprocessing for JSON records and write parsed records as JSON."""

import argparse
import json
import logging
from pathlib import Path
import sys

import yaml

NERPA_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(NERPA_ROOT))

from src.config import load_monomer_names_helper, rBAN_Config, rBAN_Output_Config
from src.pipeline.rban_helper import rBAN_Helper
from src.rban_parsing.rban_parser import NRP_metadata, Parsed_rBAN_Record, parsed_chiralities


class StrictRbanLogger(logging.Logger):
    def error(self, msg, *args, **kwargs):
        # sys_call reports nonzero subprocess exits via the logger.
        raise RuntimeError(msg % args if args else msg)


def load_yaml(path: Path):
    return yaml.safe_load(path.read_text(encoding="utf-8"))


def parse_structures(structures: list[dict], work_dir: Path) -> list[dict]:
    config = load_yaml(NERPA_ROOT / "configs/config.yaml")
    rban_config = rBAN_Config(load_yaml(NERPA_ROOT / config["rban_config"]), NERPA_ROOT)
    output_config = load_yaml(NERPA_ROOT / config["output_config"])
    rban_output = rBAN_Output_Config(output_config["rban_output_config"], work_dir)
    names = load_monomer_names_helper(NERPA_ROOT / config["monomers_config"], NERPA_ROOT)
    custom_monomers = json.loads(rban_config.nerpa_monomers.read_text(encoding="utf-8"))
    helper = rBAN_Helper(rban_config, rban_output, custom_monomers)
    log = StrictRbanLogger("verify_monomer_smiles", level=logging.WARNING)

    metadata = {row["id"]: NRP_metadata.from_dict(row) for row in structures}
    raw_records = helper.run_rban(structures, log)
    hybrids = helper.get_hybrid_monomers_per_record(raw_records, log)
    # Chirality is not part of the requested combination or the stored DB entry.
    return [
        Parsed_rBAN_Record(
            raw_record, hybrids[i], parsed_chiralities({}), metadata,
            monomer_names_helper=names,
        ).to_dict(monomer_names_helper=names)
        for i, raw_record in enumerate(raw_records)
    ]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("input", type=Path)
    args = parser.parse_args()
    structures = json.loads(args.input.read_text(encoding="utf-8"))
    records = parse_structures(structures, args.output.resolve().parent)
    args.output.write_text(json.dumps(records, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
