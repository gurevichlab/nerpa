from typing import (
    Callable,
    List,
    Optional,
    Set,
    Tuple,
)

from src.hmm.detailed_hmm import DetailedHMM
from src.matching.hmm_match import HMM_Match
from src.matching.match_type import Match
from src.config import OutputConfig
from src.antismash_parsing.bgc_variant_types import BGC_Variants_Info, BGC_Variant_ID
from src.monomer_names_helper.monomer_names_helper import MonomerNamesHelper
from src.rban_parsing.nrp_variant_types import NRP_Variants_Info, NRP_Variant_ID
from src.generic.combinatorics import sort_groupby
from src.rban_parsing.rban_parser import Parsed_rBAN_Record
from src.build_output.html_reporter import (
    create_html_report,
    HTMLReportConfig
)
from src.build_output.draw_graph import (
    GraphDrawingHelper,
    MoleculeDrawingHelper
)
from src.pipeline.logging.logger import NerpaLogger
from pathlib import Path
from io import StringIO
import csv
import yaml
import json
import graphviz
from src.build_output.json_io import write_json


def write_yaml(data, out_file: Path):
    # dirty hack to erase information about types and make output less verbose
    # https://github.com/yaml/pyyaml/issues/408
    yaml.emitter.Emitter.prepare_tag = lambda self, tag: ''

    # another hack (albeit less dirty) to forbid yaml creating references
    # https://stackoverflow.com/questions/13518819/avoid-references-in-pyyaml
    yaml.Dumper.ignore_aliases = lambda *args: True

    out_file.parent.mkdir(parents=True, exist_ok=True)
    with open(out_file, 'w') as out:
        yaml.dump(data, out,
                  default_flow_style=None, sort_keys=False)


def verify_interaction_data(graph_dict, mol_dict):
    """Verify graph-to-molecule links used by interaction.js."""
    graph_ids = set(graph_dict)
    molecule_ids = set(mol_dict)
    if graph_ids != molecule_ids:
        raise ValueError(
            "Graph/molecule compound ID mismatch: "
            f"missing molecule data={sorted(graph_ids - molecule_ids)}, "
            f"missing graph data={sorted(molecule_ids - graph_ids)}"
        )

    for compID in graph_ids:
        graph_labels = [
            node.get("monomer_key", node["label"])
            for node in graph_dict[compID]["nodes"]
        ]

        seen_labels = set()
        duplicate_labels = set()
        for label in graph_labels:
            if label in seen_labels:
                duplicate_labels.add(label)
            seen_labels.add(label)

        if duplicate_labels:
            raise ValueError(
                f"Duplicate graph monomer labels for {compID}: "
                f"{sorted(duplicate_labels)}"
            )

        molecule_labels = list(mol_dict[compID]["monomers"])
        if len(molecule_labels) != len(graph_labels):
            raise ValueError(
                f"Graph/molecule monomer count mismatch for {compID}: "
                f"{len(graph_labels)} graph nodes, "
                f"{len(molecule_labels)} molecule mappings"
            )

        graph_label_set = set(graph_labels)
        molecule_label_set = set(molecule_labels)
        if graph_label_set != molecule_label_set:
            raise ValueError(
                f"Graph/molecule monomer label mismatch for {compID}: "
                f"missing from molecule="
                f"{sorted(graph_label_set - molecule_label_set)}, "
                f"missing from graph="
                f"{sorted(molecule_label_set - graph_label_set)}"
            )


def create_interaction_json(monomer_graph_data, molecule_data, output_cfg):

    graph_dict = {}
    for compID, graph in monomer_graph_data:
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

    mol_dict = {}
    for compID, mol in molecule_data:
        mol_dict[compID] = mol

    verify_interaction_data(graph_dict, mol_dict)
    
    output_cfg.for_nerpa_ms_dir.mkdir(parents=True, exist_ok=True)
    with open(output_cfg.for_nerpa_ms_dir / 'graph.json', "w", encoding="utf-8") as f:
            json.dump(graph_dict, f, indent=4)

    with open(output_cfg.for_nerpa_ms_dir / 'molecule.json', "w", encoding="utf-8") as f:
                json.dump(mol_dict, f, indent=4)


def draw_hmms_with_optimal_paths(hmms: List[DetailedHMM],
                                 rban_records: List[Parsed_rBAN_Record],
                                 hmm_matches: List[HMM_Match],
                                 main_out_dir: Path):
    bgc_variant_to_hmm = {
        detailed_hmm.bgc_variant.bgc_variant_id: detailed_hmm
        for detailed_hmm in hmms
    }
    compound_id_to_rban_record = {
        rban_record.compound_id: rban_record
        for rban_record in rban_records
    }
    for hmm_match in hmm_matches:
        detailed_hmm = bgc_variant_to_hmm[hmm_match.bgc_variant_id]
        rban_record = compound_id_to_rban_record[hmm_match.nrp_id]
        fname = f'{hmm_match.bgc_variant_id.bgc_id.to_str_short()}_{hmm_match.nrp_id}_al0.svg'
        monomer_labels = [
            f'{rban_record.monomers[mon_idx].name}.{mon_idx}'
            for mon_idx in hmm_match.nrp_linearization
        ]
        detailed_hmm.to_hmm(hmm_match.scoring_scheme).draw(
            main_out_dir / 'HMMs_with_paths' / fname,
            highlight_path=hmm_match.optimal_path,
            emission_names=monomer_labels,
        )


def build_report(matches: List[Match]) -> str:
    result = StringIO()
    csv_writer = csv.DictWriter(result,
                                fieldnames=('Score',
                                            'antiSMASH_input', 'Contig_idx', 'BGC_idx', 'BGC_Variant_Idx',
                                            'NRP_ID', 'NRP_Variant_Idx', 'P-value'),
                                delimiter='\t')
    csv_writer.writeheader()
    csv_writer.writerows({'Score': match.score,
                          'NRP_ID': match.nrp_variant_id.nrp_id,
                          'NRP_Variant_Idx': match.nrp_variant_id.variant_idx,
                          'antiSMASH_input': match.bgc_variant_id.bgc_id.antiSMASH_file,
                          'BGC_idx': match.bgc_variant_id.bgc_id.bgc_idx,
                          'Contig_idx': match.bgc_variant_id.bgc_id.contig_idx,
                          'BGC_Variant_Idx': match.bgc_variant_id.variant_idx,
                          'P-value': match.p_value}
                         for match in matches)
    return result.getvalue()


def write_matches_per_id(matches: List[Match],
                         output_dir: Path,
                         get_id: Callable[[Match], str]):
    for id_, id_matches in sort_groupby(matches, get_id):  # python sort is stable so groups will be sorted by score
        (output_dir / Path(id_)).write_text('\n\n'.join(map(str, id_matches)))


def write_nrp_variants(
        nrp_variants_info: NRP_Variants_Info,
        nrp_ids_to_write: Set[NRP_Variant_ID],
        output_cfg: OutputConfig,
        rban_records: Optional[List[Parsed_rBAN_Record]] = None,
        log: Optional[NerpaLogger] = None,
        monomer_names_helper: Optional[MonomerNamesHelper] = None,
):
    if rban_records is None:
        rban_records = []

    compound_ids_to_write = {nrp_id.nrp_id for nrp_id in nrp_ids_to_write}

    write_json([
        nrp_variant.to_dict()
        for nrp_variant in nrp_variants_info.nrp_variants
        if nrp_variant.nrp_variant_id in nrp_ids_to_write
    ],
        output_cfg.nrp_variants)

    write_json([
        {
            'nrp_id': nrp_id,
            'representative_id': repr_id
        }
        for nrp_id, repr_id in nrp_variants_info.nrp_id_to_repr_id.items()
        if repr_id in nrp_ids_to_write
    ],
        output_cfg.nrp_representatives)

    monomer_graph_data: List[Tuple[str, graphviz.Digraph]] = []
    molecule_data: List[Tuple[str, dict]] = []
    if rban_records:
        write_json([rban_record.to_dict(monomer_names_helper=monomer_names_helper)
                    for rban_record in rban_records
                    if rban_record.compound_id in compound_ids_to_write],
                   output_cfg.parsed_rban_records)
        if output_cfg.draw_molecules:
            for rban_record in filter(lambda r: r.compound_id in compound_ids_to_write,
                                      rban_records):
                try:
                    graph: graphviz.Digraph = GraphDrawingHelper(
                        rban_record,
                        with_rban_indexes=True,
                        monomer_names_helper=monomer_names_helper
                    ).save_fig(
                        output_cfg.nrp_images_dir / f'graphs/{rban_record.compound_id}.svg',
                    )
                        

                    monomer_graph_data.append(
                        (
                            rban_record.compound_id,
                            graph
                        )
                    )
                except Exception as e:
                    if log is not None:
                        log.info(f'Failed to draw monomer graph for {rban_record.compound_id}: {e}')

                try:
                    drawing_helper = MoleculeDrawingHelper(
                        rban_record,
                        monomer_names_helper=monomer_names_helper,
                        # Required for linking graph nodes to molecule monomers.
                        # Names alone are not unique when a residue is repeated.
                        with_rban_indexes=True,
                        with_monomer_labels=True,
                        with_colors=True
                    ) 
                    drawing_helper.render(
                        output_path=(
                            output_cfg.nrp_images_dir
                            / f'molecules/{rban_record.compound_id}.svg'
                        )
                    )
                    molecule_data.append(
                        (
                            rban_record.compound_id,
                            drawing_helper.get_drawing_data()
                        )
                    )

                except Exception as e:
                    if log is not None:
                        log.info(f'Failed to draw molecule for {rban_record.compound_id}: {e}')
    else:
        if log is not None:
            log.info('rBAN records not provided, skipping writing rBAN graphs and drawing molecules')

    create_interaction_json(monomer_graph_data, molecule_data, output_cfg)


def write_bgc_variants(bgc_variants_info: BGC_Variants_Info,
                       bgc_ids_to_write: Set[BGC_Variant_ID],
                       cfg: OutputConfig):
    write_json([
        bgc_variant.to_dict()
        for bgc_variant in sorted(bgc_variants_info.bgc_variants,
                                  key=lambda bgc_id_variant: bgc_id_variant.bgc_variant_id)
        if bgc_variant.bgc_variant_id in bgc_ids_to_write
    ],
        cfg.bgc_variants)

    write_json([
        {
            'bgc_id': bgc_id.to_dict(),
            'representative_id': repr_id.to_dict()
        }
        for bgc_id, repr_id in bgc_variants_info.bgc_id_to_repr_id.items()
        if repr_id in bgc_ids_to_write
    ],
        cfg.bgc_representatives)

def write_matches_details(matches: List[Match],
                          matches_details_output_dir: Path):
    matches_details_output_dir.mkdir()
    with open(matches_details_output_dir / 'matches.json', 'w', encoding='utf-8') as f:
        json.dump([match.to_dict() for match in matches], f, indent=2)

    (matches_details_output_dir / Path('per_BGC')).mkdir()
    write_matches_per_id(matches, matches_details_output_dir / Path('per_BGC'),
                         get_id=lambda match: f'{match.bgc_variant_id.bgc_id.to_str_short()}')

    (matches_details_output_dir / Path('per_NRP')).mkdir()
    write_matches_per_id(matches, matches_details_output_dir / Path('per_NRP'),
                         get_id=lambda match: match.nrp_variant_id.nrp_id)


def write_results(
        matches: List[Match],
        bgc_variants_info: BGC_Variants_Info,
        nrp_variants_info: NRP_Variants_Info,
        output_cfg: OutputConfig,
        monomer_names_helper: MonomerNamesHelper,
        nerpa_root: Path,
        matches_details: bool = True,
        html_report: bool = True,
        debug_output: bool = False,
        write_only_what_is_matched: bool = True,
        log: Optional[NerpaLogger] = None,
):
    output_cfg.report.write_text(build_report(matches))

    if write_only_what_is_matched:
        bgc_ids_to_write = {match.bgc_variant_id for match in matches}
        nrp_ids_to_write = {match.nrp_variant_id for match in matches}
    else:
        bgc_ids_to_write = bgc_variants_info.bgc_id_to_repr_id.keys()
        nrp_ids_to_write = nrp_variants_info.nrp_id_to_repr_id.keys()

    output_cfg.bgc_variants.parent.mkdir(exist_ok=True, parents=True)
    write_bgc_variants(
        bgc_variants_info,
        bgc_ids_to_write,
        output_cfg
    )

    output_cfg.nrp_variants.parent.mkdir(exist_ok=True, parents=True)
    write_nrp_variants(
        nrp_variants_info,
        nrp_ids_to_write,
        rban_records=nrp_variants_info.rban_records,
        output_cfg=output_cfg,
        log=log,
        monomer_names_helper=monomer_names_helper
    )

    if matches_details:
        write_matches_details(matches, output_cfg.matches_details)

    if html_report:
        html_report_cfg = HTMLReportConfig(
            main_out_dir=output_cfg.main_out_dir,
            nerpa_root=nerpa_root,
            mode='nerpa',
            antismash_out_dir=output_cfg.antismash_out_dir,
            antismash_bgcs_json=output_cfg.bgcs,
            for_nerpa_ms_dir=output_cfg.for_nerpa_ms_dir,
        )
        create_html_report(
            bgc_variants_info=bgc_variants_info,
            nrp_variants_info=nrp_variants_info,
            matches=matches,
            cfg=html_report_cfg,
            monomer_names_helper=monomer_names_helper,
            debug_output=debug_output
        )
