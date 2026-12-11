I call this scripts from the Rust core to reuse Nerpa Python logic.

## Verify a monomer SMILES

From the repository root (requires Java, Cargo, and the Nerpa Python environment):

```sh
cargo run --quiet --manifest-path src/nerpa_ms/nerpa_ms_core/Cargo.toml \
  --bin verify_monomer_smiles -- --python envs/nerpa/bin/python \
  Ala false AMINO_CN_PROFILE 'NCC(=O)N[C@@H](C)C(=O)NCC(=O)O'
```

Pass the residue, `true` or `false` for methylation, the profile name (or its
JSON array from a database key), and the SMILES of the **whole structure**.
Profiles describe the bonds rBAN finds between monomers, not the functional
groups on an isolated residue. The command prints the observed monomers and
returns `0` for a match, `1` for no match, or `2` for invalid input or a
processing error. It does not modify the monomer database.
### Batch verification

Use `--batch FILE` in place of the four positional arguments. The input TSV
must have `residue`, `methylated`, `profile`, and `smiles` columns. Extra
columns are ignored. The output TSV has one row per input with a `status` and
an `observed_json` array. A missing rBAN record is reported as
`no_rban_record`, separately from `no_match`. The exit code is `0` if all
rows match, `1` if any row does not match, or `2` if any row has no rBAN record
or the batch cannot be processed.

To recheck the first-pass candidates (excluding rows with no candidate):

```sh
awk -F '\t' 'NR == 1 || $5 != ""' missing_monomers_first_pass.tsv > /tmp/nerpa_candidates.tsv
cargo run --quiet --manifest-path src/nerpa_ms/nerpa_ms_core/Cargo.toml \
  --bin verify_monomer_smiles -- --python envs/nerpa/bin/python \
  --batch /tmp/nerpa_candidates.tsv > /tmp/nerpa_verification.tsv
```

The first-pass table preserves all targets. `verified_review` means the
probe matches, but uses a bundled derivative worth reviewing before import.
Neither `verified` nor `verified_review` implies that the whole test scaffold
is a naturally occurring NRP.