from __future__ import annotations

from collections.abc import Callable
from pathlib import Path
import subprocess
from typing import Any
import yaml

from snakemake.exceptions import WorkflowError

NERPA_ROOT = Path(workflow.basedir)
PATHS_TO_EXTERNAL_DATA = "paths_to_external_data.yaml"


def ext_path(key: str) -> Path:
    config_path = NERPA_ROOT / PATHS_TO_EXTERNAL_DATA

    if not config_path.exists():
        raise WorkflowError(
            f"External data configuration does not exist: {config_path}"
        )

    with config_path.open() as config_file:
        config: dict[str, Any] = yaml.safe_load(config_file) or {}

    value = config.get(key)
    if value in (None, ""):
        raise WorkflowError(
            f'Missing external data path: config["{key}"] is not set.\n'
            f'Edit/Create {config_path} and set "{key}: /path/to/data".'
        )

    return Path(str(value)).expanduser()


# Wrap external data paths in a function
# which is called only when a rule requires the path.
# This is done so that if some external data is missing,
# the rules that don't require it can still work
def external_input(key: str) -> Callable[[Any], Path]:
    # Input functions are evaluated only if Snakemake needs the rule.
    def resolve_path(_wildcards: Any) -> Path:
        return ext_path(key)

    return resolve_path


# ===== Source data files -- these are not produced by any rule
MONOMER_NAMES_TABLE = NERPA_ROOT / 'data' / 'nerpa_internal' / 'monomer_names_table.tsv'
MONOMERS_CONFIG = NERPA_ROOT / 'configs' / 'monomers_config.yaml'
# Generated from MONOMERS_CONFIG. A rule that reads it must say so: depending on
# the config alone puts no edge to this file in the DAG, so the rule would just
# read whatever stale table happens to be checked out.
MONOMER_CODES_TABLE = NERPA_ROOT / 'configs' / 'monomer_codes.tsv'
CURATED_ALIGNMENTS = NERPA_ROOT / 'data/for_training_and_testing/curated_alignments.json'
PNRPDB2_RAW = NERPA_ROOT / 'data' / 'input' / 'pnrpdb2_raw.tsv'
NORINE_GRAPHS = NERPA_ROOT / 'data/for_training_and_testing/norine_graphs.csv'
ANTISMASH_RESULTS = external_input('antiSMASH results on MIBiG 4')
BIGSCAPE_RESULTS_ON_MIBIG = external_input('BiG-SCAPE clustering of MIBiG 4')
MIBIG3_JSONS = external_input('MIBiG 3 JSONs')

NERPA1_RESULTS_ON_MIBIG = NERPA_ROOT / 'data' / 'for_training_and_testing' / 'nerpa1_report_mibig4_vs_mibig_norine.csv'
BIOCAT_RESULTS_ON_MIBIG = external_input('BioCAT results on MIBiG 4 vs MIBiG+NORINE NRPs')

# ===== Important intermediate files (not to rewrite paths in the rules)
# information about the monomers in the Norine database
NORINE_INFO = NERPA_ROOT / 'data/nerpa_internal/norine_monomers_info.tsv'
MIBIG_INFO = NERPA_ROOT / 'data' / 'for_training_and_testing' / 'mibig_bgcs_info.tsv'
# PNRPDB2 without the compounds Nerpa is unable to process
PNRPDB2 = NERPA_ROOT / 'data' / 'input' / 'pnrpdb2.tsv'
# PNRPDB2 with alternative IDs expanded, so that each ID has its own row, and each compound has a unique ID
PNRPDB2_EXPANDED = NERPA_ROOT / 'data' / 'input' / 'pnrpdb2_expanded.tsv'
# Deduplicated compounds from MIBiG and Norine, aka "confirmed NRPs"
PNRPDB2_MIBIG_NORINE = NERPA_ROOT / 'data' / 'input' / 'pnrpdb2_mibig_norine_deduplicated.tsv'
MIBIG_NORINE_PREPROCESSED = NERPA_ROOT / 'data' / 'input' / 'preprocessed' / 'pnrpdb2_mibig_norine_deduplicated_parsed_rban_records.yaml'
MIBIG_NORINE_PREPROCESSED_NO_DEDUP = NERPA_ROOT / 'data' / 'input' / 'preprocessed' / 'pnrpdb2_mibig_norine_parsed_rban_records.yaml'

# Inputs and output for the Nerpa-MS candidate-generation monomer database.
NERPA_MS_CORE = NERPA_ROOT / 'src' / 'nerpa_ms' / 'nerpa_ms_core'
PNRPDB2_PREPROCESSED = PNRPDB2.parent / 'preprocessed' / f'{PNRPDB2.stem}_parsed_rban_records.yaml'
MONOMERS_OVERRIDES = NERPA_MS_CORE / 'data' / 'monomers_overrides.tsv'
MONOMERS_OVERRIDES_PREPROCESSED = PNRPDB2_PREPROCESSED.with_name('monomers_overrides_parsed_rban_records.yaml')

# Clustering and stats on PNRPDB2 compounds
PNRPDB2_INFO = NERPA_ROOT / 'data' / 'for_training_and_testing' / 'pnrpdb2_info.tsv'
PNRPDB2_COMPOUND_SIMILARITY = (
    NERPA_ROOT / 'data' / 'for_training_and_testing' / 'pnrpdb2_compound_similarity.tsv'
)
NERPA2_RESULTS_ON_MIBIG_NO_CALIBRATION = NERPA_ROOT / 'nerpa_results' / 'mibig_no_calibration'
NERPA2_RESULTS_ON_MIBIG_VS_MIBIG_NORINE = NERPA_ROOT / 'nerpa_results' / 'mibig_vs_mibig_norine' 

# ===== BGC and NRP sets for training and testing
MIN_NUM_A_DOMAINS = 3
MIN_NUM_NRPS_MONOMERS = 3

TRAINING_BGCs_AS_RESULTS_PATHS = NERPA_ROOT / 'data' / 'for_training_and_testing' / 'training_bgcs_as_results_paths.txt'
TRAINING_NRPs = NERPA_ROOT / 'data' / 'for_training_and_testing' / 'training_nrps.tsv'
TEST_BGCs_AS_RESULTS_PATHS = NERPA_ROOT / 'data' / 'for_training_and_testing' / 'test_bgcs_as_results_paths.txt'
TEST_NRPs = NERPA_ROOT / 'data' / 'for_training_and_testing' / 'test_nrps.tsv'

NERPA2_RESULTS_ON_TRAINING_BGCs_vs_their_NRPs = (
    NERPA_ROOT
    / 'nerpa_results'
    / f'training_bgcs_vs_their_nrps'
)
NERPA2_RESULTS_ON_TRAINING_BGCs_vs_MIBIG_NORINE = (
    NERPA_ROOT
    / 'nerpa_results'
    / f'training_bgcs_vs_mibig_norine'
)

# ===== Important directories
TEST_RESULTS_DIR = NERPA_ROOT / 'test_results'
TRAINING_RESULTS_DIR = NERPA_ROOT / 'training_results'
BENCHMARKING_PLOTS_DIR = NERPA_ROOT / 'benchmarking_results'
SMILES_DIR = NERPA_ROOT / 'data' / 'input'
NRP_PREPROCESSED_DIR = NERPA_ROOT / 'data' / 'input' / 'preprocessed'


def render_release_readme(
    version_file: Path,
    template: Path,
    render_script: Path,
    output: Path,
) -> None:
    commit_tags = subprocess.run(
        ["git", "tag", "--points-at", "HEAD"],
        cwd=NERPA_ROOT,
        check=True,
        stdout=subprocess.PIPE,
        text=True,
    ).stdout.splitlines()

    if len(commit_tags) > 1:
        tags = "\n".join(f"  {tag}" for tag in commit_tags)
        raise WorkflowError(f"Multiple tags are attached to HEAD:\n{tags}")

    command = [
        "python",
        str(render_script),
        "--template",
        str(template),
        "--version-file",
        str(version_file),
        "--output",
        str(output),
    ]
    if commit_tags:
        command.extend(["--release-tag", commit_tags[0]])

    subprocess.run(command, cwd=NERPA_ROOT, check=True)


rule all:
    input:
        TEST_RESULTS_DIR / '.done',
        TEST_RESULTS_DIR / 'simplified_alignment_conversion.done',
        TRAINING_RESULTS_DIR / '.done',
        BENCHMARKING_PLOTS_DIR / 'mibig4_wo_training_bgcs' / '.done',
        BENCHMARKING_PLOTS_DIR / 'training_bgcs' / '.done',
        PNRPDB2_COMPOUND_SIMILARITY,
        NERPA2_RESULTS_ON_TRAINING_BGCs_vs_their_NRPs / '.done',

rule update_readme:
    input:
        version=NERPA_ROOT / "VERSION.txt",
        readme_template=NERPA_ROOT / "docs" / "README_template.md",
        render_readme_script=(
            NERPA_ROOT
            / "scripts"
            / "make_release"
            / "render_readme.py"
        ),
    params:
        generated_readme=NERPA_ROOT / "tmp" / "update_readme" / "README.md",
        readme=NERPA_ROOT / "README.md",
    run:
        render_release_readme(
            version_file=input.version,
            template=input.readme_template,
            render_script=input.render_readme_script,
            output=params.generated_readme,
        )
        Path(params.readme).write_bytes(
            Path(params.generated_readme).read_bytes()
        )


rule release:
    input:
        version=NERPA_ROOT / "VERSION.txt",
        make_release_script=(
            NERPA_ROOT
            / "scripts"
            / "make_release"
            / "make_release.sh"
        ),
        readme_template=NERPA_ROOT / "docs" / "README_template.md",
        render_readme_script=(
            NERPA_ROOT
            / "scripts"
            / "make_release"
            / "render_readme.py"
        ),
        readme=NERPA_ROOT / "README.md",
    params:
        generated_readme=NERPA_ROOT / "tmp" / "release" / "README.md",
    run:
        render_release_readme(
            version_file=input.version,
            template=input.readme_template,
            render_script=input.render_readme_script,
            output=params.generated_readme,
        )

        generated_readme = Path(params.generated_readme)
        current_readme = Path(input.readme)

        if generated_readme.read_bytes() != current_readme.read_bytes():
            subprocess.run(
                ["diff", "--unified", str(current_readme), str(generated_readme)],
                check=False,
            )
            raise WorkflowError(
                "README.md is not up to date. Run "
                "'snakemake update_readme' and commit the result first."
            )

        subprocess.run(
            [
                "bash",
                str(input.make_release_script),
                str(input.version),
            ],
            cwd=NERPA_ROOT,
            check=True,
        )

rule create_training_bgcs_nrps:
    params:
        script=(
            NERPA_ROOT
            / "scripts"
            / "build_training_and_testing_sets"
            / "get_training_bgcs_nrps.py"
        ),
    input:
        curated_alignments=CURATED_ALIGNMENTS,
        pnrpdb_expanded=PNRPDB2_EXPANDED,
        antismash_results=ANTISMASH_RESULTS,
    output:
        bgc_paths=TRAINING_BGCs_AS_RESULTS_PATHS,
        nrps=TRAINING_NRPs
    shell:
        r"""
        PYTHONPATH={NERPA_ROOT:q} python {params.script:q} \
          --curated-alignments {input.curated_alignments:q} \
          --antismash-results {input.antismash_results:q} \
          --pnrpdb-expanded {input.pnrpdb_expanded:q} \
          --output-bgcs {output.bgc_paths:q} \
          --output-nrps {output.nrps:q}
        """

rule create_test_bgcs_as_results_paths:
    params:
        script=(
            NERPA_ROOT
            / "scripts"
            / "build_training_and_testing_sets"
            / "get_testing_bgcs.py"
        ),
    input:
        curated_alignments=CURATED_ALIGNMENTS,
        antismash_results=ANTISMASH_RESULTS,
        pnrpdb_info=PNRPDB2_INFO,
        mibig_info=MIBIG_INFO,
    output:
        paths=TEST_BGCs_AS_RESULTS_PATHS,
    shell:
        r"""
        PYTHONPATH={NERPA_ROOT:q} python {params.script:q} \
          --curated-alignments {input.curated_alignments:q} \
          --antismash-results {input.antismash_results:q} \
          --pnrpdb-info {input.pnrpdb_info:q} \
          --mibig-bgcs-info {input.mibig_info:q} \
          --min-a-domains {MIN_NUM_A_DOMAINS} \
          --min-nrps-monomers {MIN_NUM_NRPS_MONOMERS} \
          --output {output.paths:q}
        """

rule create_test_nrps:
    params:
        script=(
            NERPA_ROOT
            / "scripts"
            / "build_training_and_testing_sets"
            / "get_testing_nrps.py"
        ),
    input:
        pnrpdb_expanded=PNRPDB2_RAW,
        pnrpdb_info=PNRPDB2_INFO,
    output:
        nrps=TEST_NRPs,
    shell:
        r"""
        PYTHONPATH={NERPA_ROOT:q} python {params.script:q} \
          --pnrpdb-expanded {input.pnrpdb_expanded:q} \
          --pnrpdb-info {input.pnrpdb_info:q} \
          --min-nrps-monomers {MIN_NUM_NRPS_MONOMERS} \
          --output {output.nrps:q}
        """

rule run_nerpa_on_training_bgcs_vs_their_nrps:
    params:
        script=NERPA_ROOT / "scripts/nerpa_runs/training_bgcs_vs_their_nrps.py",
        output_dir=NERPA2_RESULTS_ON_TRAINING_BGCs_vs_their_NRPs,
    input:
        antismash=TRAINING_BGCs_AS_RESULTS_PATHS,
        nrps=TRAINING_NRPs,
        mibig_info=MIBIG_INFO,
    output:
        done=NERPA2_RESULTS_ON_TRAINING_BGCs_vs_their_NRPs / '.done',
    threads: 8
    log:
        NERPA2_RESULTS_ON_TRAINING_BGCs_vs_their_NRPs / 'run.log',
    shell:
        r"""
        mkdir -p {params.output_dir:q}
        PYTHONPATH={NERPA_ROOT:q} python {params.script:q} \
          --output-dir {params.output_dir:q} \
          --num-threads {threads} \
          --antismash-results {input.antismash:q} \
          --nrps {input.nrps:q} \
          --mibig-bgcs-info {input.mibig_info:q} \
          > {log:q} 2>&1
        touch {output.done:q}
        """

rule nerpa2_on_training_bgs_vs_mibig_norine:
    params:
        nerpa_exec=NERPA_ROOT / 'nerpa.py',
        outdir=NERPA2_RESULTS_ON_TRAINING_BGCs_vs_MIBIG_NORINE,
    input:
        antismash=TRAINING_BGCs_AS_RESULTS_PATHS,
        # confirmed NRPs (MIBiG+Norine), already parsed by rBAN
        parsed_rban_records=MIBIG_NORINE_PREPROCESSED,
    output:
         NERPA2_RESULTS_ON_TRAINING_BGCs_vs_MIBIG_NORINE / 'report.tsv',
    shell:
        r"""
        python {params.nerpa_exec} \
          --antismash-paths-file {input.antismash} \
          --parsed-rban-records {input.parsed_rban_records} \
          --output-dir {params.outdir} \
          --force-output-dir \
          --min-num-matches-per-bgc 50 \
          --max-num-matches-per-bgc 50 \
          --min-num-matches-per-nrp 0 \
          --max-num-matches-per-nrp 0 \
          --max-num-matches 0 \
          --disable-bgc-deduplication \
          --process-hybrids \
          --threads 8 \
          --dump-all-preprocessed
        """

rule test_nerpa:
    params:
        output_dir=TEST_RESULTS_DIR,
        nerpa_results_individual=NERPA2_RESULTS_ON_TRAINING_BGCs_vs_their_NRPs,
        nerpa_results_combined=NERPA2_RESULTS_ON_TRAINING_BGCs_vs_MIBIG_NORINE,
    input:
        curated_alignments=CURATED_ALIGNMENTS,
        nerpa_results_individual_done=NERPA2_RESULTS_ON_TRAINING_BGCs_vs_their_NRPs / ".done",
        nerpa_results_combined_report=NERPA2_RESULTS_ON_TRAINING_BGCs_vs_MIBIG_NORINE / "report.tsv",
        pnrpdb_info=PNRPDB2_INFO,
    output:
        test_nerpa_done=TEST_RESULTS_DIR / ".done",
    log:
        TEST_RESULTS_DIR / "test_nerpa.log",
    shell:
        r"""
        mkdir -p {params.output_dir:q}
        python test_nerpa.py \
          --curated-alignments {input.curated_alignments:q} \
          --nerpa-results-individual {params.nerpa_results_individual:q} \
          --nerpa-results-combined {params.nerpa_results_combined:q} \
          --pnrpdb-info {input.pnrpdb_info:q} \
          --output-dir {params.output_dir:q} \
          > {log:q} 2>&1
        touch {output.test_nerpa_done:q}
        """

# creates several tables by filtering PNRPDB2_RAW,
# and corresponding preprocessed rBAN records for each of the tables
rule preprocess_pnrpdb2:
    params:
        tables_dir=NERPA_ROOT / 'data' / 'input',
        preprocessed_dir=NERPA_ROOT / 'data' / 'input' / 'preprocessed',
        preprocess_script=(
            NERPA_ROOT
            / 'scripts'
            / 'data_preprocessing'
            / 'preprocess_pnrpdb2.py'
        ),
        nerpa_output_dir=NERPA_ROOT / 'nerpa_results' / 'preprocessed_pnrpdb2',

        # some antiSMASH results just to give Nerpa something to work with, so that it can produce preprocessed rBAN records
        # Any would work
        antismash_results_example=NERPA_ROOT / 'test_data' / 'nerpa' / 'antismash',
    input:
        pnrpdb2_raw=PNRPDB2_RAW,
        monomers_config=MONOMERS_CONFIG,
        codes_table=MONOMER_CODES_TABLE,
        names_table=MONOMER_NAMES_TABLE,
    output:
        # no filtering
        NRP_PREPROCESSED_DIR / f'{PNRPDB2_RAW.stem}_parsed_rban_records.yaml',

        # expanded alternative IDs, so that each ID has its own row, and each compound has a unique ID
        PNRPDB2_EXPANDED,
        NRP_PREPROCESSED_DIR / f'{PNRPDB2_EXPANDED.stem}_parsed_rban_records.yaml',

        # filter out compounds for which Nerpa is unable build NRP variants
        PNRPDB2,
        PNRPDB2_PREPROCESSED,

        # only one compound per isomorphic NRP_Variant group (deduplicated)
        SMILES_DIR / 'pnrpdb2_deduplicated.tsv',
        NRP_PREPROCESSED_DIR / 'pnrpdb2_deduplicated_parsed_rban_records.yaml',

        # only compounds that are present in MIBiG and/or Norine (confirmed NRPs)
        mibig_norine=SMILES_DIR / 'pnrpdb2_mibig_norine.tsv',
        mibig_norine_readme=SMILES_DIR / "pnrpdb2_mibig_norine.tsv.readme",
        mibig_norine_preprocessed=MIBIG_NORINE_PREPROCESSED_NO_DEDUP,

        # copies of non-deduplicated MIBiG+Norine table and its README with user-friendly names, for convenience
        friendly_mibig_norine=SMILES_DIR / "mibig_norine.tsv",
        friendly_mibig_norine_readme=SMILES_DIR / "mibig_norine.tsv.readme",

        # only one compound per isomorphic NRP_Variant group (deduplicated) among the confirmed NRPs
        dedup_mibig_norine=PNRPDB2_MIBIG_NORINE,
        dedup_mibig_norine_preprocessed=MIBIG_NORINE_PREPROCESSED,
    shell:
        r"""
        PYTHONPATH={NERPA_ROOT} python {params.preprocess_script}  \
          --pnrpdb2-raw {input.pnrpdb2_raw} \
          --antismash-results {params.antismash_results_example} \
          --filtered-tables-dir {params.tables_dir} \
          --preprocessed-dir {params.preprocessed_dir} \
          --output-for-nerpa-run {params.nerpa_output_dir}

       cp {output.mibig_norine:q} {output.friendly_mibig_norine:q}
       cp {output.mibig_norine_readme:q} {output.friendly_mibig_norine_readme:q}
        """

rule compute_pnrpdb2_info:
    params:
        build_pnrpdb2_info_script=(
            NERPA_ROOT
            / 'scripts'
            / 'data_preprocessing'
            / 'pnrpdb_info.py'
        ),
    input:
        pnrpdb2_expanded=PNRPDB2_EXPANDED,
        pnrpdb2_preprocessed=NRP_PREPROCESSED_DIR / 'pnrpdb2_expanded_parsed_rban_records.yaml',
    output:
        pnrpdb2_info=PNRPDB2_INFO,
    shell:
        r"""
        PYTHONPATH={NERPA_ROOT} python {params.build_pnrpdb2_info_script} \
            --pnrpdb2-preprocessed {input.pnrpdb2_preprocessed} \
            --pnrpdb2-expanded {input.pnrpdb2_expanded} \
            --out {output.pnrpdb2_info}
        """

rule preprocess_mibig_no_calibration:
    params:
        nerpa_exec=NERPA_ROOT / 'nerpa.py',
        output_dir=NERPA2_RESULTS_ON_MIBIG_NO_CALIBRATION,
    input:
        ANTISMASH_RESULTS
    output:
        NERPA2_RESULTS_ON_MIBIG_NO_CALIBRATION / 'preprocessed_input' / 'BGC_variants.yaml',
    shell:
        r"""
        python {params.nerpa_exec} \
            --antismash {input} \
            --smiles "CC(=O)OC1=CC=CC=C1C(=O)O" \
            --output-dir {params.output_dir} \
            --force-output-dir \
            --min-num-matches-per-bgc 1 \
            --max-num-matches 0 \
            --disable-calibration \
            --dump-all-preprocessed \
            --let-it-crash
        """
        
    
rule check_simplified_alignment_conversion:
    params:
        script=NERPA_ROOT / 'scripts' / 'check_simplified_alignment_conversion.py',
        nerpa_results=NERPA2_RESULTS_ON_MIBIG_NO_CALIBRATION,
    input:
        script=NERPA_ROOT / 'scripts' / 'check_simplified_alignment_conversion.py',
        curated_alignments=CURATED_ALIGNMENTS,
        bgc_variants=(
            NERPA2_RESULTS_ON_MIBIG_NO_CALIBRATION
            / 'preprocessed_input'
            / 'BGC_variants.yaml'
        ),
        parsed_rban_records=MIBIG_NORINE_PREPROCESSED,
    output:
        done=TEST_RESULTS_DIR / 'simplified_alignment_conversion.done',
    log:
        TEST_RESULTS_DIR / 'simplified_alignment_conversion.log',
    shell:
        r"""
        mkdir -p {TEST_RESULTS_DIR:q}
        PYTHONPATH={NERPA_ROOT:q} python {params.script:q} \
          --nerpa-results {params.nerpa_results:q} \
          --curated-alignments {input.curated_alignments:q} \
          --parsed-rban-records {input.parsed_rban_records:q} \
          > {log:q} 2>&1
        touch {output.done:q}
        """


rule train_nerpa:
    params:
        train_script=NERPA_ROOT / 'train_nerpa.py',
        nerpa_results_on_mibig_no_calibration=NERPA2_RESULTS_ON_MIBIG_NO_CALIBRATION,
        output_dir=TRAINING_RESULTS_DIR,
    input:
        curated_alignments=CURATED_ALIGNMENTS,
        # ensure we have preprocessed BGC variants available for training
        mibig_no_calib_variants=NERPA2_RESULTS_ON_MIBIG_NO_CALIBRATION / 'preprocessed_input' / 'BGC_variants.yaml',
        pnrpdb2_info=PNRPDB2_INFO,
        mibig_norine_preprocessed=MIBIG_NORINE_PREPROCESSED,
        norine_monomers_info=NORINE_INFO,
    output:
        train_nerpa_done=NERPA_ROOT / 'training_results' / '.done',
    shell:
        r"""
        PYTHONPATH={NERPA_ROOT} python {params.train_script} \
          --curated-alignments {input.curated_alignments} \
          --nerpa-results-on-mibig-no-calibration {params.nerpa_results_on_mibig_no_calibration} \
          --pnrpdb2-info {input.pnrpdb2_info} \
          --mibig-norine-preprocessed {input.mibig_norine_preprocessed} \
          --norine-monomers-info {input.norine_monomers_info} \
          --output-dir {params.output_dir}

        touch {output.train_nerpa_done}
        """
   
rule nerpa2_on_mibig_vs_mibig_norine:
    params:
        nerpa_exec=NERPA_ROOT / 'nerpa.py',
        outdir=NERPA2_RESULTS_ON_MIBIG_VS_MIBIG_NORINE,
    input:
        antismash=ANTISMASH_RESULTS,
        # confirmed NRPs (MIBiG+Norine), already parsed by rBAN
        parsed_rban_records=MIBIG_NORINE_PREPROCESSED,
    output:
        NERPA2_RESULTS_ON_MIBIG_VS_MIBIG_NORINE / 'report.tsv',
    shell:
        r"""
        python {params.nerpa_exec} \
          --antismash {input.antismash} \
          --parsed-rban-records {input.parsed_rban_records} \
          --output-dir {params.outdir} \
          --force-output-dir \
          --min-num-matches-per-bgc 10 \
          --max-num-matches-per-bgc 10 \
          --min-num-matches-per-nrp 0 \
          --max-num-matches-per-nrp 0 \
          --max-num-matches 0 \
          --disable-bgc-deduplication \
          --process-hybrids \
          --threads 8 \
          --skip-molecule-drawing \
          --dump-all-preprocessed
        """

rule benchmarking_plots:
    params:
        benchmarking_script=NERPA_ROOT / 'benchmarking_plots.py',
        outdir=lambda wildcards: BENCHMARKING_PLOTS_DIR / wildcards.bgc_test_set,
    input:
        curated_alignments=CURATED_ALIGNMENTS,
        nerpa1_report=NERPA1_RESULTS_ON_MIBIG,
        nerpa2_report=NERPA2_RESULTS_ON_MIBIG_VS_MIBIG_NORINE / 'report.tsv',
        biocat_report=BIOCAT_RESULTS_ON_MIBIG,
        pnrpdb2_info=PNRPDB2_INFO,
        pnrpdb2_compound_similarity=PNRPDB2_COMPOUND_SIMILARITY,
        mibig_info=MIBIG_INFO,
    output:
        benchmarking_done=BENCHMARKING_PLOTS_DIR / '{bgc_test_set}' / '.done',
    log:
        BENCHMARKING_PLOTS_DIR / '{bgc_test_set}' / 'benchmarking_plots.log',
    shell:
        r"""
         mkdir -p {params.outdir}
         MPLBACKEND=Agg PYTHONPATH={NERPA_ROOT} python {params.benchmarking_script} \
           --nerpa1-report {input.nerpa1_report} \
           --nerpa2-report {input.nerpa2_report} \
           --biocat-report {input.biocat_report} \
           --mibig-bgcs-info {input.mibig_info} \
           --pnrpdb2-info {input.pnrpdb2_info} \
           --pnrpdb2-compound-similarity {input.pnrpdb2_compound_similarity} \
           --curated-alignments {input.curated_alignments} \
           --output-dir {params.outdir} \
           --bgc-test-set {wildcards.bgc_test_set} \
           > {log} 2>&1
         touch {output.benchmarking_done}
        """
        
rule compute_compound_similarity:
    params:
        compound_similarity_script=(
            NERPA_ROOT
            / 'scripts'
            / 'data_preprocessing'
            / 'pnrpdb_compound_similarity.py'
        ),
        nerpa_root=NERPA_ROOT,
    input:
        # Use the preprocessed PNRPDB2 rBAN records
        preprocessed_nrps=MIBIG_NORINE_PREPROCESSED_NO_DEDUP,
    output:
        out=PNRPDB2_COMPOUND_SIMILARITY,
    shell:
        r"""
        PYTHONPATH={params.nerpa_root} python {params.compound_similarity_script} \
            --preprocessed-nrps {input.preprocessed_nrps} \
            --out {output.out}
        """

rule compute_mibig_info:
    params:
        mibig_info_script=(
            NERPA_ROOT
            / 'scripts'
            / 'data_preprocessing'
            / 'mibig_bgcs_info.py'
        ),
        nerpa_root=NERPA_ROOT,
    input:
        mibig3_jsons=MIBIG3_JSONS,
        bigscape_results_on_mibig4=BIGSCAPE_RESULTS_ON_MIBIG,
        pnrpdb2_info=PNRPDB2_EXPANDED,
        preprocessed_bgcs=NERPA2_RESULTS_ON_MIBIG_NO_CALIBRATION / 'preprocessed_input' / 'BGC_variants.yaml',
    output:
        mibig_info=MIBIG_INFO,
    shell:
        r"""
        PYTHONPATH={params.nerpa_root} python {params.mibig_info_script} \
            --bigscape-results-dir {input.bigscape_results_on_mibig4} \
            --preprocessed-bgcs {input.preprocessed_bgcs} \
            --nrps-info {input.pnrpdb2_info} \
            --mibig3-jsons {input.mibig3_jsons} \
            --out {output.mibig_info}
        """
        
rule compute_norine_monomers_info:
    params:
        script=NERPA_ROOT / 'scripts' / 'data_preprocessing' / 'compute_norine_monomers_info.py',
    input:
        names_table=MONOMER_NAMES_TABLE,
        norine_graphs=NORINE_GRAPHS,
        monomers_config=MONOMERS_CONFIG,
    output:
        norine_info=NORINE_INFO,
    shell:
        r"""
        PYTHONPATH={NERPA_ROOT} python {params.script} \
            --norine-graphs {input.norine_graphs} \
            --monomer-names-table {input.names_table} \
            --monomers-config {input.monomers_config} \
            --out {output.norine_info}
        """
    

rule parse_monomers_overrides:
    input:
        overrides=MONOMERS_OVERRIDES,
        script=NERPA_ROOT / 'scripts' / 'for_rust_core' / 'monomers_overrides_to_parsed_rban_records.py',
        parser=NERPA_ROOT / 'scripts' / 'for_rust_core' / 'smiles_to_parsed_rban_records.py',
        configs=expand(str(NERPA_ROOT / 'configs' / '{name}.yaml'),
                       name=['config', 'rban_config', 'output_config', 'monomers_config']),
        names=MONOMER_NAMES_TABLE,
        codes_table=MONOMER_CODES_TABLE,
        jar=NERPA_ROOT / 'external_tools' / 'rBAN' / 'rBAN-1.0.jar',
        custom_monomers=NERPA_ROOT / 'data' / 'nerpa_internal' / 'monomersdb_nerpa.json',
    output:
        MONOMERS_OVERRIDES_PREPROCESSED,
    shell:
        r"""
        python {input.script:q} --input {input.overrides:q} --out {output:q}
        """


rule generate_monomer_codes_table:
    params:
        script='scripts.generate_monomer_codes_table',
    input:
        monomers_config=MONOMERS_CONFIG,
        generator=NERPA_ROOT / 'scripts' / 'generate_monomer_codes_table.py',
    output:
        MONOMER_CODES_TABLE,
    shell:
        r"""
        PYTHONPATH={NERPA_ROOT} python -m {params.script} \
          --monomers-config {input.monomers_config:q} \
          --out {output:q}
        """


rule create_monomers_db:
    input:
        base_records=[PNRPDB2_PREPROCESSED],
        overrides=MONOMERS_OVERRIDES,
        override_records=MONOMERS_OVERRIDES_PREPROCESSED,
        codes_table=MONOMER_CODES_TABLE,
        # The builder reads the special residue names straight from the config.
        monomers_config=MONOMERS_CONFIG,
        manifest=NERPA_MS_CORE / 'Cargo.toml',
        lockfile=NERPA_MS_CORE / 'Cargo.lock',
        builder=NERPA_MS_CORE / 'src' / 'bin' / 'create_monomers_db.rs',
        db_logic=NERPA_MS_CORE / 'src' / 'data_types' / 'monomers_db.rs',
        overrides_logic=NERPA_MS_CORE / 'src' / 'data_types' / 'monomers_overrides.rs',
        codes_logic=NERPA_MS_CORE / 'src' / 'data_types' / 'monomer_codes_table.rs',
        special_residues_logic=NERPA_MS_CORE / 'src' / 'data_types' / 'special_residues.rs',
    output:
        NERPA_MS_CORE / 'data' / 'monomers_db.json',
    shell:
        r"""
        cargo run --release --manifest-path {input.manifest:q} --bin create_monomers_db -- \
          --base-rban-records {input.base_records:q} \
          --overrides-table {input.overrides:q} \
          --override-rban-records {input.override_records:q} \
          --monomer-codes-table {input.codes_table:q} \
          --monomers-config {input.monomers_config:q} \
          --out {output:q}
        """
