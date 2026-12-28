from __future__ import annotations
from src.nerpa_ms.cli import load_nerpa_ms_defaults
from src.nerpa_ms.candidate_generation_runs import CANDIDATE_GENERATION_DIR_NAME
import json
import math
import os
import shutil
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import (
    List,
    Dict,
    Literal,
    NamedTuple,
    Optional,
    Tuple,
    Iterable
)
from src.config import OutputConfig, Config
from src.matching.match_type import Match
from src.antismash_parsing.bgc_variant_types import BGC_Variants_Info
from src.rban_parsing.nrp_variant_types import NRP_Variants_Info
from src.monomer_names_helper.monomer_names_helper import MonomerNamesHelper
from src.build_output.extract_data_for_report import GeneratedNRPs_DataForReport
from src.build_output.candidate_alignments import get_candidate_alignments
from src.build_output.mgf_metadata import read_mgf_metadata
from src.generic.combinatorics import sort_groupby
from itertools import islice
import polars as pl


def format_alignment_for_html(alignment: list[dict], debug_output: bool = False) -> list[dict]:
    cleaned_alignment = []
    for step in alignment:
        # Omit auxiliary HMM transitions unless --debug was requested.
        if step["A-domain_idx"] == step["rBAN_idx"] == "---" and not debug_output:
            continue
        cleaned_alignment.append({
            **step,
            "Modifying_domains": step["Modifying_domains"].replace("EPIMERIZATION", "E").replace("METHYLATION", "MT"),
            "NRP_chirality": step["NRP_chirality"].replace("UNKNOWN", "unk"),
            "NRP_modifications": "MT" if step["NRP_methylated"] == "True" else "---",
        })
    return cleaned_alignment


def _create_match_dicts(matches: List[Match], debug_output: bool) -> List[Dict]:

    # TODO: think if we need some minimal leading_zeros always, e.g., at least 3
    # Determine the number of digits needed based on the length of matches
    min_leading_zeros = 3
    leading_zeros = max(min_leading_zeros,
                        math.ceil(math.log10(len(matches))) if matches else 1)

    match_dicts = []
    for match in matches:
        match_dict = match.to_dict()
        match_dict["alignment"] = format_alignment_for_html(match_dict["alignment"], debug_output)
        match_dict["Match_ID"] = f"{match.match_id:0{leading_zeros}d}"
        match_dicts.append(match_dict)
    return match_dicts


def _create_serializable_bgc_metadata(bgc_variants_info: BGC_Variants_Info):
    # Include variant-level values alongside the optional antiSMASH metadata.
    bgc_metadata = []
    for variant in bgc_variants_info.bgc_variants:
        variant_id = variant.bgc_variant_id.to_dict()
        bgc_metadata.append({
            "bgc_id": variant_id["bgc_id"],
            "variant_idx": variant_id["variant_idx"],
            "prediction_uncertainty": variant.prediction_uncertainty,
            "metadata": variant.metadata.to_dict() if variant.metadata else {},
        })

    return bgc_metadata


def _create_serializable_nrp_metadata(nrp_variants_info: NRP_Variants_Info):
    # Collect only the metadata we need for NRPs (JSON-serializable)
    nrp_metadata = []
    for v in nrp_variants_info.nrp_variants:
        meta = getattr(v, 'metadata', None)
        if not meta:
            continue
        nrp_metadata.append({
            'nrp_id': v.nrp_variant_id.nrp_id,
            'variant_idx': v.nrp_variant_id.variant_idx,
            'metadata': asdict(v.metadata)
        })

    return nrp_metadata


def _create_serializable_bgc_representatives(bgc_variants_info: BGC_Variants_Info):
    groups = {}
    for member_id, repr_id in bgc_variants_info.bgc_id_to_repr_id.items():
        groups.setdefault(repr_id, []).append(member_id)

    out = []
    for repr_id, member_ids in groups.items():
        # TODO: thnk of it, see below. Ensure representative itself is not included
        # member_ids = [m for m in member_ids if m != repr_id]
        out.append({
            "repr": repr_id.to_dict(),
            "members": [m.to_dict() for m in sorted(member_ids,
                                                    key=lambda x: (x.bgc_id.antiSMASH_file,
                                                                   x.bgc_id.contig_idx,
                                                                   x.bgc_id.bgc_idx,
                                                                   x.variant_idx))]
        })
    return out


def _create_serializable_nrp_representatives(nrp_variants_info: NRP_Variants_Info):
    """
    Reverse nrp_id_to_repr_id into JSON-serializable list of groups:
    [
        { "repr": {...}, "members": [{...}, ...] },
        ...
    ]
    Note: the representative itself is also a part of the members
    """
    groups = {}
    for member_id, repr_id in nrp_variants_info.nrp_id_to_repr_id.items():
        groups.setdefault(repr_id, []).append(member_id)

    out = []
    for repr_id, member_ids in groups.items():
        # TODO: think how it is better to do with or without representative
        #  Ensure representative itself is not included (robust to potential self-maps)
        # member_ids = [m for m in member_ids if m != repr_id]
        out.append({
            "repr": repr_id._asdict(),
            "members": [m._asdict() for m in sorted(
                member_ids, key=lambda x: (x.nrp_id, x.variant_idx)
            )]
        })
    return out


def _apply_substitutions(template: str, substitutions: Dict[str, str]) -> str:
    for placeholder, value in substitutions.items():
        template = template.replace(placeholder, value)
    return template


def _create_module_dicts(
        module_data: list[dict],
        bgc_variants_info: BGC_Variants_Info,
) -> list[dict]:
    module_distributions: dict[
        tuple[str, int, int],
        dict[tuple[str, int], dict[str, float]],
    ] = {}

    for variant in bgc_variants_info.bgc_variants:
        bgc_id = variant.bgc_variant_id.bgc_id
        bgc_key = (
            str(bgc_id.antiSMASH_file),
            bgc_id.contig_idx,
            bgc_id.bgc_idx,
        )
        distributions = module_distributions.setdefault(bgc_key, {})
        for module in variant.modules:
            distributions[(module.gene_id, module.a_domain_idx)] = {
                residue: math.exp(log_probability)
                for residue, log_probability in module.residue_score.items()
            }

    module_array: list[dict] = []
    for bgc in module_data:
        bgc_id = bgc["bgc_id"]
        bgc_key = (
            bgc_id["antiSMASH_file"],
            bgc_id["contig_idx"],
            bgc_id["bgc_idx"],
        )
        distributions = module_distributions.get(bgc_key, {})

        for gene in bgc["genes"]:
            a_domain_idx = -1
            for module in gene["modules"]:
                if module["a_domain"] is None:
                    module["specificity_distribution"] = None
                    continue

                a_domain_idx += 1
                module["specificity_distribution"] = distributions.get(
                    (gene["gene_id"], a_domain_idx),
                    {},
                )

        module_array.append({
            "bgc_id": bgc_id,
            "genes": bgc["genes"],
        })

    return module_array

def _create_graph_dicts(monomer_graph_data) -> Dict:
    
    graph_dict = {}
    for compID, graph in monomer_graph_data.items():
        graphJson = json.loads(graph.pipe(format='json0').decode('utf-8'))
        entry = {}
        entry["nodes"] = []
        entry["edges"] = []
        for node in graphJson["objects"]:
            entry["nodes"].append({
                "id": node["name"],
                "label": node["label"],
                "monomer_key": node["monomer_key"],
                "color" : node["color"],
                "font" : node["fontsize"],
                "borderWidthSelected": 4,
                "x": float(node["pos"].split(",")[0]),
                "y": - float(node["pos"].split(",")[1]),
            })

        for edge in graphJson["edges"]:
            entry["edges"].append({
                "id": edge["_gvid"],
                "from": next(filter(lambda n: n["_gvid"] == edge["tail"], graphJson["objects"]))["name"],
                "to" : next(filter(lambda n: n["_gvid"] == edge["head"], graphJson["objects"]))["name"],
                "color" : edge["color"],
                "width": edge["penwidth"],
                "selectionWidth": edge["penwidth"],
                "hoverWidth": edge["penwidth"], 
                "arrows": '' if (edge["color"] == "red") else 'to',
            })

        graph_dict[compID] = entry

    return graph_dict


@dataclass(frozen=True)
class SpecifityPredictionsViewConfig:
    max_events: int = 4
    min_probability: float = 0.05


@dataclass(frozen=True)
class MatchClassificationConfig:
    likely_product_p_value: float = 0.01
    likely_unrelated_p_value: float = 0.05
    max_prediction_uncertainty: float = 0.7

class SpectraMatchesFilteringConfig(NamedTuple):
    max_spectra_matches_per_nrp_candidate: Optional[int] = None
    max_spectra_matches_per_candidate_class: Optional[int] = None
    max_spectra_matches_per_nerpa_match: Optional[int] = 10


class HTMLReportConfig:
    nerpa_root: Path
    match_classification_config: MatchClassificationConfig
    mode: Literal['nerpa', 'nerpa-ms']
    
    main_out_dir: Path  # Nerpa results; the reports read their data from here
    report_out_dir: Path  # where this report is written; same as main_out_dir for plain Nerpa
    report_path: Path
    html_aux_dir: Path
    report_data_js: Path
    interaction_js: Path
    antismash_results_dir: Path
    antismash_bgcs_json: Path

    nerpa_logo_path: Path
    report_template_path: Path
    chemdoodle_dir: Path
    version: str

    monomer_graph_data_path: Path
    molecule_data_path: Path

    specificity_predictions_view_config: SpecifityPredictionsViewConfig

    # nerpa-ms specific fields. Should be not None if mode == 'nerpa-ms', otherwise None
    generated_candidate_nrps_path: Optional[Path]
    mass_spec_matching_results_dir: Optional[Path]
    spectra_matches_filtering_config: SpectraMatchesFilteringConfig
    spectra: Optional[Path]

    report_ms_path: Path
    report_ms_template_path: Optional[Path]
    report_data_ms_js: Optional[Path]
    interaction_ms_js: Optional[Path]


    def __init__(
            self,
            main_out_dir: Path,
            nerpa_root: Path,
            mode: Literal['nerpa', 'nerpa-ms'],
            antismash_out_dir: Path,
            antismash_bgcs_json: Path,
            for_nerpa_ms_dir: Path,
            report_out_dir: Optional[Path] = None,
            generated_candidate_nrps_path: Optional[Path] = None,
            mass_spec_matching_results_dir: Optional[Path] = None,
            spectra_matches_filtering_config: Optional[SpectraMatchesFilteringConfig] = None,
            specificity_predictions_view_config: Optional[
                SpecifityPredictionsViewConfig
            ] = None,
            match_classification_config: MatchClassificationConfig = MatchClassificationConfig(),
            spectra: Optional[Path] = None,
    ):
        self.mode = mode
        self.nerpa_root = nerpa_root.resolve()
        self.match_classification_config = match_classification_config
        self.version = (nerpa_root / 'VERSION.txt').read_text().strip()

        self.main_out_dir = main_out_dir.resolve()
        self.report_out_dir = (report_out_dir or main_out_dir).resolve()
        self.html_aux_dir = (
            self.report_out_dir / 'html_aux'
            if mode == 'nerpa'
            else self.report_out_dir / 'nerpa_ms_html_aux'
        )
        self.report_data_js = self.html_aux_dir / 'report_data.js'
        self.interaction_js = (
            nerpa_root
            / 'src'
            / 'build_output'
            / 'static'
            / 'interaction.js'
        )
        self.antismash_results_dir = antismash_out_dir.resolve()
        self.antismash_bgcs_json = antismash_bgcs_json
        self.report_path = (
            main_out_dir / 'report.html'
        )

        self.report_template_path = (
            nerpa_root
            / 'src'
            / 'build_output'
            / 'main_report_template.html'
        )
        self.chemdoodle_dir = (
            nerpa_root
            / 'src'
            / 'build_output'
            / 'static'
            / 'chemdoodle'
        )
        logo_filename = 'nerpa-logo.png' if mode == 'nerpa' else 'nerpa-ms-logo.png'
        self.nerpa_logo_path = nerpa_root / 'docs' / 'img' / logo_filename

        self.monomer_graph_data_path = for_nerpa_ms_dir / 'graph.json'
        self.molecule_data_path = for_nerpa_ms_dir / 'molecule.json'

        self.specificity_predictions_view_config = (
            specificity_predictions_view_config
            or SpecifityPredictionsViewConfig()
        )

        self.generated_candidate_nrps_path = generated_candidate_nrps_path
        self.mass_spec_matching_results_dir = mass_spec_matching_results_dir

        self.spectra = spectra

        self.report_ms_path = (
            self.report_out_dir / 'nerpa_ms_report.html'
        )
        
        self.report_ms_template_path = None if mode == 'nerpa' else (
            nerpa_root
            / 'src'
            / 'build_output'
            / 'ms_report_template.html'
        )
        self.report_data_ms_js = None if mode == 'nerpa' else self.html_aux_dir / 'report_data_ms.js'
        self.interaction_ms_js = None if mode == 'nerpa' else (
            nerpa_root
            / 'src'
            / 'build_output'
            / 'static'
            / 'interaction_ms.js'
        )

        self.spectra_matches_filtering_config = (
            SpectraMatchesFilteringConfig()
            if spectra_matches_filtering_config is None
            else spectra_matches_filtering_config
        )


def create_html_report(
        bgc_variants_info: BGC_Variants_Info,
        nrp_variants_info: NRP_Variants_Info,
        matches: List[Match],
        cfg: HTMLReportConfig,
        monomer_names_helper: MonomerNamesHelper,
        debug_output: bool = False,
):
    with open(cfg.antismash_bgcs_json, 'r', encoding='utf-8') as f:
        module_data = json.load(f) 

    # TODO: Maybe add these paths directly to config_paths?
    cfg.html_aux_dir.mkdir()
    match_dicts = _create_match_dicts(matches, debug_output)
    bgc_metadata = _create_serializable_bgc_metadata(bgc_variants_info)
    nrp_metadata = _create_serializable_nrp_metadata(nrp_variants_info)
    bgc_representatives = _create_serializable_bgc_representatives(bgc_variants_info)
    nrp_representatives = _create_serializable_nrp_representatives(nrp_variants_info)
    modules = _create_module_dicts(module_data, bgc_variants_info)

    # the main (root) HTML report and associated JSON
    with open(cfg.report_data_js, 'w') as json_file:
        json_file.write('var version = ')
        json.dump(cfg.version, json_file)
        json_file.write(';\n')

        json_file.write('var specificity_predictions_view_config = ')
        json.dump(
            asdict(cfg.specificity_predictions_view_config),
            json_file,
            indent=4,
        )
        json_file.write(';\n')
         
        json_file.write('var data = ')
        json.dump(match_dicts, json_file, indent=4)
        json_file.write(';\n')

        json_file.write('var bgc_metadata = ')
        json.dump(bgc_metadata, json_file, indent=4)
        json_file.write(';\n')

        json_file.write('var nrp_metadata = ')
        json.dump(nrp_metadata, json_file, indent=4)
        json_file.write(';\n')

        json_file.write('var bgc_representatives = ')
        json.dump(bgc_representatives, json_file, indent=4)
        json_file.write(';\n')

        json_file.write('var nrp_representatives = ')
        json.dump(nrp_representatives, json_file, indent=4)
        json_file.write(';\n')

        json_file.write('var monomer_graph = ')
        json_file.write(cfg.monomer_graph_data_path.read_text(encoding="utf-8"))
        json_file.write(';\n')

        json_file.write('var molecule_image  = ')
        json_file.write(cfg.molecule_data_path.read_text(encoding="utf-8"))
        json_file.write(';\n')

        json_file.write('var candidateGenerationConfig = ')
        json.dump(candidate_generation_config(cfg), json_file, indent=4)
        json_file.write(';\n')

        json_file.write('var modules_data  = ')
        json.dump(modules, json_file, indent=4)
        json_file.write(';\n') 

    if cfg.mode == 'nerpa-ms':
        create_html_report_ms(cfg, monomer_names_helper, bgc_variants_info)
    else:
        with open(cfg.report_template_path, 'r') as f:
            main_report_html_template = f.read()

        substitutions = {
            "{{HTML_AUX_DIR}}": str(cfg.html_aux_dir.relative_to(cfg.main_out_dir)),
            "{{CANDIDATE_GENERATION_DIR}}": CANDIDATE_GENERATION_DIR_NAME,
            "{{ANTISMASH_OUT_DIR}}": str(cfg.antismash_results_dir.relative_to(cfg.main_out_dir)),
            "{{MATCH_CLASSIFICATION_CONFIG}}": json.dumps(asdict(cfg.match_classification_config)),
        }
        main_html_report = _apply_substitutions(main_report_html_template, substitutions)
        with open(cfg.report_path, 'w') as f:
            f.write(main_html_report)   
    
    # copying logo to be embedded in the HTML report
    shutil.copy(cfg.nerpa_logo_path, cfg.html_aux_dir)
    # copying chemdoodle dependencies to output folder
    chemdoodle_out_path = cfg.html_aux_dir / 'chemdoodle'
    shutil.copytree(cfg.chemdoodle_dir,  chemdoodle_out_path,  dirs_exist_ok=True)

    # copying interaction.js to output folder
    shutil.copyfile(cfg.interaction_js,  cfg.html_aux_dir / 'interaction.js')
    # sql-wasm-inline.js is the unmodified sql.js 1.17.0 npm build (Wasm embedded for file://).
    # vis-network.min.js is the unmodified vis-network 9.1.9 standalone UMD build (bundled so reports work offline).
    for asset in ("match_list.js", "sql_filter.js", "sql-wasm-inline.js", "sql.js.LICENSE",
                  "candidate_generation.js", "vis-network.min.js", "vis-network.LICENSE"):
        shutil.copy(cfg.interaction_js.with_name(asset), cfg.html_aux_dir)
    
def filter_kakapo_results(
        results_data_all: list[dict],
        cfg: SpectraMatchesFilteringConfig
) -> list[dict]:
    # build a polars DataFrame to filter the results based on the provided limits
    rows: list[tuple[int, str, str, str | None, str | None, str]] = []
    for idx, result in enumerate(results_data_all):
        # Structure ID format is one of the following:
        # - "MODE-TEMPLATE_FREE___BGC_ID-{}___NRP_ID-{}___SCAFFOLD_ID-{}___RANK-{}"
        # - "MODE-TEMPLATE_BASED___BGC_ID-{}___NRP_ID-{}___NUM_MODS-{}___RANK-{}"
        segments = dict(
            segment.split("-", 1)
            for segment in result["structure_id"].split("___")
        )
        rows.append((
            idx,
            segments["BGC_ID"],
            segments["NRP_ID"],
            segments.get("SCAFFOLD_ID"),
            segments.get("NUM_MODS"),
            segments["RANK"],
        ))

    table = pl.DataFrame(
        rows,
        schema={
            "IDX": pl.Int64,
            "BGC_ID": pl.String,
            "NRP_ID": pl.String,
            "SCAFFOLD_ID": pl.String,
            "NUM_MODS": pl.String,
            "RANK": pl.String,
        },
        orient="row",
    )

    match_keys = ["BGC_ID", "NRP_ID"]
    class_keys = [*match_keys, "SCAFFOLD_ID", "NUM_MODS"]
    candidate_keys = [*class_keys, "RANK"]

    # Count only rows that survived the previous cap, in input order.
    for group_keys, limit in (
        (candidate_keys, cfg.max_spectra_matches_per_nrp_candidate),
        (class_keys, cfg.max_spectra_matches_per_candidate_class),
        (match_keys, cfg.max_spectra_matches_per_nerpa_match),
    ):
        if limit is not None:
            table = table.filter(pl.col("IDX").cum_count().over(group_keys) <= limit)

    return [
        results_data_all[idx]
        for idx in table["IDX"].to_list()
    ]
    

def candidate_generation_config(cfg: HTMLReportConfig) -> dict:
    """Prefilled values for the report's "Generate candidates" panel."""
    return {
        "nerpa_root": str(cfg.nerpa_root),
        "nerpa_results_dir": str(cfg.main_out_dir),
        "defaults": load_nerpa_ms_defaults(cfg.nerpa_root),
    }


def path_relative_to_report(path: Path, cfg: HTMLReportConfig) -> str:
    """Relative link from the report folder, e.g. '../../report.html' for a candidate generation run."""
    return os.path.relpath(path, cfg.report_out_dir)


def create_html_report_ms(
        cfg: HTMLReportConfig,
        monomer_names_helper: MonomerNamesHelper,
        bgc_variants_info: BGC_Variants_Info,
) -> None:
    with open(cfg.report_ms_template_path, 'r') as f:
        main_report_ms_html_template = f.read()

    results_data_all: list[dict] = (
        json.loads((cfg.mass_spec_matching_results_dir / 'results.json').read_text(encoding="utf-8"))
    )

    # TODO (!) a more intelligent filtering of results -- take into account Nerpa score, etc
    results_data: list[dict] = (
        filter_kakapo_results(results_data_all, cfg.spectra_matches_filtering_config)
    )
    nrp_ids_with_results: set[str] = {item["structure_id"] for item in results_data}
    spectra_with_results: set[str] = {item["spectrum_id"] for item in results_data}

    spectra_data_all: dict = (
        json.loads((cfg.mass_spec_matching_results_dir / 'spectra.json').read_text(encoding="utf-8"))
    )
    spectra_data: dict = {
        item_id: item
        for item_id, item in spectra_data_all.items()
        if item_id in spectra_with_results
    }
    if cfg.spectra is not None and spectra_data:
        for spectrum_id, metadata in read_mgf_metadata(cfg.spectra, spectra_data).items():
            spectra_data[spectrum_id].update(metadata)

    generated_nrps_data = GeneratedNRPs_DataForReport(
        cfg.generated_candidate_nrps_path,
        ids_to_keep=nrp_ids_with_results,
        monomer_names_helper=monomer_names_helper
    )

    generated_nrps_graph_data_dict = _create_graph_dicts(generated_nrps_data.generated_nrps_graph_data)

    candidate_alignments = get_candidate_alignments(
        generated_nrps_data.raw_data_filtered, bgc_variants_info,
        monomer_names_helper, cfg.main_out_dir,
    )

    # the main (root) HTML report and associated JSON
    with open(cfg.report_data_ms_js, 'w') as json_file:
        json_file.write('var candidate_alignments = ')
        json.dump({key: format_alignment_for_html(rows) for key, rows in candidate_alignments.items()}, json_file)
        json_file.write(';\n')

        json_file.write('var candidate_NRPs = ')
        json.dump(generated_nrps_data.raw_data_filtered, json_file)
        json_file.write(';\n')

        json_file.write('var spectra_matching_results = ')
        json.dump(results_data, json_file)
        json_file.write(';\n')

        json_file.write('var spectra = ')
        json.dump(spectra_data, json_file)
        json_file.write(';\n')

        json_file.write('var molecule_image_variants = ')
        json.dump(generated_nrps_data.generated_nrps_molecule_data, json_file)
        json_file.write(';\n')

        json_file.write('var monomer_graph_variants = ')
        json.dump(generated_nrps_graph_data_dict, json_file)
        json_file.write(';\n')

    path_substitutions = {
        '{{HTML_AUX_DIR}}': path_relative_to_report(cfg.html_aux_dir, cfg),
        '{{ANTISMASH_OUT_DIR}}': path_relative_to_report(cfg.antismash_results_dir, cfg),
        '{{NERPA_REPORT_PATH}}': path_relative_to_report(cfg.report_path, cfg),
    }
    main_html_report_ms = _apply_substitutions(main_report_ms_html_template, path_substitutions)
    with open(cfg.report_ms_path, 'w') as f:
        f.write(main_html_report_ms)
    # copying interaction_ms.js to output folder
    shutil.copyfile(cfg.interaction_ms_js,  cfg.html_aux_dir / 'interaction_ms.js')
    shutil.copy(cfg.interaction_ms_js.with_name("score_scatter.js"), cfg.html_aux_dir)
    

    
