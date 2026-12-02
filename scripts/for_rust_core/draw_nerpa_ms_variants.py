#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import List, Optional, Tuple, Any, NamedTuple
from src.antismash_parsing.bgc_variant_types import BGC_ID
from src.rban_parsing.rban_parser import (
    Parsed_rBAN_Record,
    MonomerIdx,
)
from src.general_type_aliases import LogProb
from collections import defaultdict
from src.config import load_monomer_names_helper
from src.build_output.draw_graph import (
    GraphDrawingHelper,
    MoleculeDrawingHelper,
    draw_molecule_diff,
    draw_monomer_graph_diff,
)

def _parse_opt_int(x: Any) -> Optional[int]:
    if x is None:
        return None
    if isinstance(x, bool):
        raise ValueError(f"Expected int or None, got bool: {x!r}")
    if isinstance(x, int):
        return x
    if isinstance(x, float):
        if x.is_integer():
            return int(x)
        raise ValueError(f"Expected integer-valued float or None, got: {x!r}")
    if isinstance(x, str):
        s = x.strip()
        if s == "" or s.lower() in {"none", "null"}:
            return None
        return int(s)
    raise ValueError(f"Expected int/str/None, got: {type(x).__name__}: {x!r}")


class Altered_rBAN_Record(NamedTuple):
    score: LogProb
    new_record: Parsed_rBAN_Record
    old_to_new_mon_map: List[Tuple[Optional[MonomerIdx], Optional[MonomerIdx]]]

    @classmethod
    def from_dict(cls, d: dict) -> Altered_rBAN_Record:
        score = float(d["score"])
        new_record = Parsed_rBAN_Record.from_dict(d["new_record"])

        raw_map = d.get("old_to_new_mon_map", [])
        old_to_new_mon_map: List[Tuple[Optional[int], Optional[int]]] = [
            (_parse_opt_int(pair[0]), _parse_opt_int(pair[1]))
            for pair in raw_map
        ]

        return cls(
            score=score,
            new_record=new_record,
            old_to_new_mon_map=old_to_new_mon_map,
        )


class ItemForDrawingTemplateBased(NamedTuple):
    bgc_id: BGC_ID
    original: Parsed_rBAN_Record
    original_score: LogProb
    new_variant: Altered_rBAN_Record

    @classmethod
    def from_dict(cls, d: dict) -> ItemForDrawingTemplateBased:
        original = Parsed_rBAN_Record.from_dict(d["original"])
        new_variant = Altered_rBAN_Record.from_dict(d["new_variant"])
        bgc_id = BGC_ID.from_dict(d["bgc_id"])
        original_score = float(d["original_score"])
        return cls(original=original,
                   new_variant=new_variant,
                   original_score=original_score,
                   bgc_id=bgc_id)


class ItemForDrawingTemplateFree(NamedTuple):
    bgc_id: BGC_ID
    new_variant: Altered_rBAN_Record

    @classmethod
    def from_dict(cls, d: dict) -> ItemForDrawingTemplateFree:
        new_variant = Altered_rBAN_Record.from_dict(d["new_variant"])
        bgc_id = BGC_ID.from_dict(d["bgc_id"])
        return cls(new_variant=new_variant,
                   bgc_id=bgc_id)


ItemForDrawing = ItemForDrawingTemplateBased | ItemForDrawingTemplateFree


def item_for_drawing_from_dict(d: dict) -> ItemForDrawing:
    """
    The dict should have a single key, either "TemplateBased" or "TemplateFree"
    and the value should be a dict representing the corresponding ItemForDrawingTemplateBased or ItemForDrawingTemplateFree.
    """
    if not isinstance(d, dict):
        raise ValueError(f"Expected dict, got: {type(d).__name__}: {d!r}")
    if len(d) != 1:
        raise ValueError(f"Expected dict with a single key, got: {len(d)} keys: {list(d.keys())}")
    key = next(iter(d))
    value = d[key]
    match key:
        case "TemplateBased":
            return ItemForDrawingTemplateBased.from_dict(value)
        case "TemplateFree":
            return ItemForDrawingTemplateFree.from_dict(value)
        case _:
            raise ValueError(f"Expected key to be 'TemplateBased' or 'TemplateFree', got: {key!r}")


def draw_template_based_item(
        item: ItemForDrawingTemplateBased,
        item_idx: int,
        monomer_names_helper,
        out_dir: Path
) -> None:
    print(f"Modifications: {item.new_variant.old_to_new_mon_map}")
    draw_monomer_graph_diff(
        original=item.original,
        original_score=item.original_score,
        modified_score=item.new_variant.score,
        modified=item.new_variant.new_record,
        old_to_new_map=item.new_variant.old_to_new_mon_map,
        monomer_names_helper=monomer_names_helper,
        output=out_dir / f"monomer_graph_diff_{item_idx:03d}.svg",
    )

    draw_molecule_diff(
        original=item.original,
        modified=item.new_variant.new_record,
        original_score=item.original_score,
        modified_score=item.new_variant.score,
        old_to_new_map=item.new_variant.old_to_new_mon_map,
        monomer_names_helper=monomer_names_helper,
        output=out_dir / f"molecule_diff_{item_idx:03d}.svg",
    )


def draw_template_free_item(
        item: ItemForDrawingTemplateFree,
        item_idx: int,
        monomer_names_helper,
        out_dir: Path
) -> None:
    GraphDrawingHelper(
        record=item.new_variant.new_record,
        monomer_names_helper=monomer_names_helper,
    ).save_fig(out_dir / f"monomer_graph_template_free_{item_idx:03d}.svg")

    MoleculeDrawingHelper(
        record=item.new_variant.new_record,
        monomer_names_helper=monomer_names_helper,
    ).render(output_path=out_dir / f"molecule_template_free_{item_idx:03d}.svg")


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input_json",
                        required=True,
                        type=Path,
                        help="Path to items_for_drawing.json")
    parser.add_argument("--output_dir",
                        required=True,
                        type=Path,
                        help="Directory to write drawings")
    return parser.parse_args()


def main() -> None:
    nerpa_dir = Path(__file__).parents[2]
    assert (nerpa_dir / "nerpa.py").exists(), f"Invalid nerpa_dir: {nerpa_dir}"
    monomers_cfg_file = nerpa_dir / "configs/monomers_config.yaml"
    monomer_names_helper = load_monomer_names_helper(monomers_cfg_file, nerpa_dir)

    args = parse_arguments()

    data = json.loads(args.input_json.read_text(encoding="utf-8"))
    if not isinstance(data, list):
        raise ValueError("Expected input JSON to be a list")
    items_for_drawing: list[ItemForDrawing] = [
        item_for_drawing_from_dict(item)
        for item in data
    ]

    def get_label(item: ItemForDrawing) -> str:
        """
        Get a label for the item, which will be used as the subdirectory name for drawings.
        """
        match item:
            case ItemForDrawingTemplateBased():
                return f'{item.bgc_id.to_str_short()}_{item.original.compound_id}'
            case ItemForDrawingTemplateFree():
                return f'{item.bgc_id.to_str_short()}_template_free'
            case _:
                raise ValueError(f"Unexpected item type: {type(item).__name__}")

    items_by_label = defaultdict(list)
    for item in items_for_drawing:
        items_by_label[get_label(item)].append(item)

    for label, items in items_by_label.items():
        out_dir = args.output_dir / label
        out_dir.mkdir(parents=True, exist_ok=True)

        for i, item in enumerate(items):
            print(f"Drawing {label} variant {i}")
            match item:
                case ItemForDrawingTemplateBased():
                    draw_template_based_item(item, i, monomer_names_helper, out_dir)
                case ItemForDrawingTemplateFree():
                    draw_template_free_item(item, i, monomer_names_helper, out_dir)
                case _:
                    raise ValueError(f"Unexpected item type: {type(item).__name__}")

    print(f"Drawings saved to {args.output_dir}")


if __name__ == "__main__":
    main()
