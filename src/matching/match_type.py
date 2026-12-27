from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path
from typing import List, Optional

from more_itertools import split_at

from src.antismash_parsing.bgc_variant_types import BGC_ID, BGC_Variant_ID
from src.general_type_aliases import LogProb, Prob
from src.matching.alignment_step_type import AlignmentStep
from src.matching.alignment_type import Alignment, alignment_from_str, show_alignment
from src.rban_parsing.nrp_variant_types import NRP_Variant_ID
from src.rban_parsing.rban_monomer import rBAN_idx


@dataclass
class Match:
    match_id: int  # ID assigned by the C++ matcher; -1 when unknown
    genome_id: str
    bgc_variant_id: BGC_Variant_ID
    nrp_variant_id: NRP_Variant_ID
    score: LogProb
    p_value: Optional[Prob]
    alignment: Alignment
    nrp_linearization: Optional[List[rBAN_idx]] = None  # the matched linearization; Nerpa-MS needs it

    def to_dict(self) -> dict:
        return {
            "match_id": self.match_id,
            "genome_id": self.genome_id,
            "bgc_variant_id": self.bgc_variant_id.to_dict(),
            "nrp_variant_id": self.nrp_variant_id._asdict(),
            "score": self.score,
            "p_value": self.p_value,
            "alignment": [dict(step.to_dict()) for step in self.alignment],
            "nrp_linearization": self.nrp_linearization,
        }

    @classmethod
    def from_dict(cls, data: dict) -> Match:
        # Older reports stored fragment alignments and the displayed score separately.
        alignment_data = data["alignment"] if "alignment" in data else [
            step for fragment in data["alignments"] for step in fragment
        ]
        return cls(match_id=data["match_id"],
                   genome_id=data["genome_id"],
                   bgc_variant_id=BGC_Variant_ID.from_dict(data["bgc_variant_id"]),
                   nrp_variant_id=NRP_Variant_ID(**data["nrp_variant_id"]),
                   score=data["score"] if "score" in data else data["log_odds_vs_avg_bgc"],
                   p_value=data.get("p_value"),
                   alignment=[AlignmentStep.from_dict(step) for step in alignment_data],
                   nrp_linearization=data.get("nrp_linearization"))

    def __str__(self) -> str:
        return "\n".join([
            f"Match_ID: {self.match_id}",
            f"Genome: {self.genome_id}",
            f"antiSMASH_file: {self.bgc_variant_id.bgc_id.antiSMASH_file}",
            f"Contig_idx: {self.bgc_variant_id.bgc_id.contig_idx}",
            f"BGC_idx: {self.bgc_variant_id.bgc_id.bgc_idx}",
            f"BGC_variant: {self.bgc_variant_id.variant_idx}",
            f"NRP: {self.nrp_variant_id.nrp_id}",
            f"NRP_variant: {self.nrp_variant_id.variant_idx}",
            f"Score: {self.score}",
            f"P-value: {self.p_value}",
            f"NRP_linearization: {json.dumps(self.nrp_linearization)}",
            "Alignment:",
            show_alignment(self.alignment),
            "",
        ])

    @classmethod
    def from_str(cls, match_str: str, print_warnings: bool = False) -> Match:
        fields, _, alignment_text = match_str.strip().partition("\nAlignment:")
        data = dict(line.split(": ", 1) for line in fields.splitlines())

        def optional_float(value: Optional[str]) -> Optional[float]:
            if value is None or value == "None":
                return None
            try:
                return float(value)
            except ValueError:
                if print_warnings:
                    print(f"Could not parse optional numeric field: {value}")
                return None

        bgc_variant = data.get("BGC_variant", data.get("BGC_variant_idx", "0"))
        nrp_variant = data.get("NRP_variant", data.get("NRP_variant_idx", "0"))
        score = data.get("Score") or data.get("LogOdds_vs_avg_BGC") or data["RawScore"]

        # Each fragment in an older report starts a new alignment table.
        alignment = [
            step
            for block in split_at(alignment_text.strip().splitlines(), lambda line: line.startswith("Fragment_"))
            if block
            for step in alignment_from_str("\n".join(block))
        ]
        return cls(match_id=int(data["Match_ID"]),
                   genome_id=data["Genome"],
                   bgc_variant_id=BGC_Variant_ID(
                       bgc_id=BGC_ID(antiSMASH_file=Path(data["antiSMASH_file"]),
                                     contig_idx=int(data["Contig_idx"]),
                                     bgc_idx=int(data["BGC_idx"])),
                       variant_idx=int(bgc_variant)),
                   nrp_variant_id=NRP_Variant_ID(nrp_id=data["NRP"], variant_idx=int(nrp_variant)),
                   score=float(score),
                   p_value=optional_float(data.get("P-value")),
                   alignment=alignment,
                   # older text files don't have this line
                   nrp_linearization=json.loads(data.get("NRP_linearization", "null")))
