import json
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock

from src.build_output.html_reporter import _create_match_dicts
from src.build_output.write_results import build_report
from src.hmm.hmm_scoring_types import ScoringSchemeName
from src.matching.hmm_match import HMM_Match, convert_to_detailed_matches
from src.matching.match_type import Match


FIXTURE = (Path(__file__).resolve().parents[1] / "src/nerpa_ms/nerpa_ms_core/fixtures"
           / "nerpa_results_example")
BGC_VARIANT = {
    "bgc_id": {"antiSMASH_file": "genome.json", "contig_idx": 1, "bgc_idx": 1},
    "variant_idx": 0,
}


class MatchSchemaTests(unittest.TestCase):
    def test_native_match_reconstructs_one_alignment_and_keeps_score(self) -> None:
        hmm_match = HMM_Match.from_json({
            "match_id": 7,
            "score": 4.25,
            "scoring_scheme": "NERPA_MS",
            "bgc_variant_id": BGC_VARIANT,
            "nrp_id": "nrp",
            "nrp_linearization": [13, 8],
            "optimal_path": [0, 1, 2, 3],
        })
        monomer_a = SimpleNamespace(rban_idx=8)
        monomer_b = SimpleNamespace(rban_idx=13)
        nrp_variant = SimpleNamespace(nrp_variant_id=SimpleNamespace(nrp_id="nrp"), fragments=[
            SimpleNamespace(monomers=[monomer_a, monomer_b]),
        ])
        hmm = Mock()
        hmm.bgc_variant.bgc_variant_id = hmm_match.bgc_variant_id
        hmm.bgc_variant.get_genome_id.return_value = "genome"
        hmm.path_to_alignment.return_value = []

        (match,) = convert_to_detailed_matches([hmm], [nrp_variant], [hmm_match])
        hmm.path_to_alignment.assert_called_once_with([0, 1, 2, 3], [monomer_b, monomer_a],
                                                      ScoringSchemeName.NERPA_MS)
        self.assertEqual(set(match.to_dict()), {
            "match_id", "genome_id", "bgc_variant_id", "nrp_variant_id", "score", "p_value", "alignment",
            "nrp_linearization",
        })
        self.assertEqual(match.nrp_linearization, [13, 8])
        self.assertEqual(match.match_id, 7)
        self.assertEqual(_create_match_dicts([match], debug_output=False)[0]["Match_ID"], "007")
        self.assertEqual(_create_match_dicts([match], debug_output=False)[0]["score"], 4.25)
        self.assertTrue(build_report([match]).splitlines()[1].startswith("4.25\t"))
        self.assertEqual(Match.from_str(str(match)), match)

    def test_legacy_cpp_output_loads_as_flat_match(self) -> None:
        native_match = HMM_Match.from_json({
            "match_id": 0,
            "score": 1.0,
            "bgc_variant_id": BGC_VARIANT,
            "nrp_id": "nrp",
            "nrp_linearizations": [[3, 1]],
            "optimal_paths": [[0, 2]],
        })
        self.assertEqual(native_match.optimal_path, [0, 2])
        self.assertEqual(native_match.nrp_linearization, [3, 1])

    def test_fixture_matches_json_roundtrip(self) -> None:
        detailed_output = json.loads((FIXTURE / "matches_details/matches.json").read_text())
        match = Match.from_dict(detailed_output[0])
        self.assertEqual(match.score, detailed_output[0]["score"])
        self.assertEqual(match.nrp_linearization, detailed_output[0]["nrp_linearization"])
        self.assertTrue(match.alignment)
        self.assertEqual(Match.from_dict(match.to_dict()).to_dict(), match.to_dict())
        self.assertEqual(Match.from_str(str(match)).bgc_variant_id, match.bgc_variant_id)
