# kira-spliceqc Pipeline

This document describes the actual runtime flow and artifacts produced by the current code.

## CLI execution modes

Relevant flags:
- `--run-mode standalone|pipeline` (default: `standalone`)
- `--mode cell|sample` (currently implemented: only `cell`; `sample` returns an error)
- `--extended` enables stages 8-13 (stage 14 is currently not wired in runtime context)
- `--json`, `--tsv` control stage-7 outputs (`both` by default if neither flag is passed)
- `--experimental-signatures` includes composite signatures in stage-7 outputs (implied by `--run-mode pipeline`; `pipeline_step.json` carries `signature_status: "experimental"` and `contract_version`)

## Input resolution (Stage 0)

Order of resolution:

1. If `--run-mode pipeline` and `--cache` provided:
- use the cache file directly (validated via shared-cache dimension checks).

2. If `--run-mode pipeline` and `--input` is a directory:
- detect dataset prefix (if any) and resolve expected shared cache filename:
  - default: `kira-organelle.bin`
  - prefixed dataset: `<PREFIX>.kira-organelle.bin`
- if cache exists and is valid: use shared cache input mode.
- if cache file is missing: log warning and fall back to regular input discovery.
- if cache exists but invalid: hard error (no fallback).

3. Fallback regular detection:
- directory => 10x/MatrixMarket layout via `kira_scio::discover`
- file with `.h5ad` extension => H5AD input

Shared cache spec: [kira-shared-sc-cache/CACHE_FILE.md](https://github.com/ARyaskov/kira-shared-sc-cache/blob/main/CACHE_FILE.md)

Shared caches must use the KORG v1 layout written by `kira-shared-sc-cache`
0.3.0. Rebuild older caches even when the version field says v1. Every row
must have an explicit `Gene Expression` type. Select RNA before caching a
mixed assay so that library sizes only include RNA counts. The reader uses
a validated private snapshot and preserves stable feature IDs when present.

## Spliced/unspliced layers (input level L1)

Stage 0 records a layer source in `InputDescriptor.layers`:

1. `--layers PATH` if given (directory with `spliced.mtx`/`unspliced.mtx`, or an `.h5ad` with `layers/`).
2. `spliced.mtx[.gz]` + `unspliced.mtx[.gz]` inside the input directory.
3. STARsolo sibling: `<root>/Gene/<subset>` -> `<root>/Velocyto/<subset>` (also `GeneFull`).
4. `.h5ad`: `layers/spliced` + `layers/unspliced` (+ optional `layers/ambiguous`).

Stage 1 reads the layers in the raw index space, reindexes them with the same
gene/cell sort as the main matrix and keeps them in memory as CSC
(`expression::layers::SplicedUnspliced`). A layer directory with its own
`barcodes.tsv` is matched by barcode (cells absent from it get zero layer counts
and are counted in `cells_without_layers`); otherwise the layers must have the
main matrix's dimensions and order. Gene count mismatches are hard errors.

## Junction matrix (input level L2)

Stage 0 records a junction source in `InputDescriptor.junctions`: `--junctions DIR`
if given, else the STARsolo sibling `<root>/SJ/<subset>` of `<root>/Gene/<subset>`.
Stage 1 reads `features.tsv` (STARsolo `chrom start end strand motif annotated` or
`chrom:start-end[:strand]` lines), matches cells by barcode and keeps the counts as
CSC (`expression::junctions::JunctionSet`); stage 19 computes the Tier B metrics.

## Cell metadata and reference strata

Cells below `--min-counts` / `--min-genes` (LOW_DEPTH) or marked as doublets
by a metadata column (DOUBLET) are excluded from every reference norm and get
undefined deviations; the flags are written to `cells.tsv`/`cells.json` and the
contract `flags` column.

Stage 1 also loads per-cell metadata: `--metadata PATH`, else `metadata.tsv[.gz]`
next to a 10x directory or shared cache, else the `obs` columns of an AnnData
input (string and categorical). Columns are aligned to the canonical cell
order. `Strata::from_metadata` then picks the stratification column
(`--stratify-by`, else cell-type aliases, else cluster aliases) and folds strata
under 50 cells into `global`; `summary.json.reference` and `cells.json.reference`
record the mode, the column, the strata and (in cells.json) the per-cell label.

## External reference

`kira-spliceqc reference build` runs stages 0, 1, 16 and 17 on a control
dataset (layers required) and writes `ref.json` with the per-stratum Tier A
norms. `run --reference ref.json` assigns cells to the reference strata
(`Strata` in `external` mode) and stages 16/17 take their norms from the file;
`summary.json.reference.external_file` / `external_metrics` record it.

## Stage order

Runtime order in `run_pipeline`:

- Stage 0: input detection/validation
- Stage 1: expression matrix materialization/opening
- Stage 2: geneset activity aggregation (control-gene corrected) and depth-binned, stratified standardization
- Stage 3: isoform entropy/dispersion
- Stage 4: missplicing metrics
- Stage 5: spliceosome imbalance metrics
- Stage 6: SIS (splice integrity score)
- Stage 15: splicing instability proxies (SOS/RLR/SII, expression-only mode)
- Stage 16: Tier A unspliced fraction, stratum deviation and nuclear-fraction flag (only when spliced/unspliced layers were loaded)
- Stage 17: Tier A intron retention index (same condition)
- Stage 18: cell-cycle S/G2M scores, phase and `cycling` flag (always)
- Stage 19: Tier B junction metrics (only when a junction matrix was loaded)
- Stages 8-13: only when `--extended`
  - 8 coupling stress
  - 9 exon/intron bias
  - 10 assembly phase imbalance
  - 11 splicing noise
  - 12 cryptic risk
  - 13 spliceosome collapse
- Stage 14: currently not populated in pipeline context (logged as skipped when `--extended`)
- Stage 7: final output serialization
- Pipeline contract generation (`summary.json`, `pipeline_step.json`, `panels_report.tsv`, contract `spliceqc.tsv`) only in `--run-mode pipeline`

## Provenance

`summary.json.provenance` and `cells.json.provenance` carry the tool version
and SIMD backend, the command (input, run mode, flags, paths), the geneset
catalog source and CRC-64/ECMA, the stage-15 panel version, the reference file
hash when one was used, the input levels, the reference mode/column/strata,
every model constant (control genes per panel gene, minimum stratum size,
depth bins, deviation threshold, FDR, Tier A thresholds and prior) and the
number of cells with undefined values per metric.

## Output directories and artifacts

### Standalone mode

`--out <DIR>` is used directly.

Outputs from stage 7:
- `cells.json` (if `--json` or no explicit format flags)
- `cells.tsv` (if `--tsv` or no explicit format flags)
- `cells.tsv` columns (see the naming convention in METRICS.md):
  - experimental composites: `sis`, `class`, `p_*`
  - expression signatures: `regulator_entropy_expr`, `regulator_dispersion_expr`, `missplicing_burden_expr`, `spliceosome_imbalance_expr`, `coupling_stress_expr`, `exon_definition_bias_expr`, `ea_phase_imbalance_expr`, `b_phase_imbalance_expr`, `catalytic_phase_imbalance_expr`
  - panel cores: `spliceosome_core_expr`, `splicing_rbp_expr`, `rloop_resolution_expr`, `conflict_risk_expr`, `nmd_factor_expr`
  - Tier A (empty without layers): `spliced_umis`, `unspliced_umis`, `ambiguous_umis`, `unspliced_fraction`, `unspliced_fraction_ci_low`, `unspliced_fraction_ci_high`, `unspliced_fraction_dev`, `nuclear_fraction_flag`, `intron_retention_index`, `intron_retention_index_dev`, `ir_gene_dispersion`, `ir_genes_used`, `intron_retention_high`
  - Tier B (empty without junctions): `junction_umis`, `unannotated_junction_fraction`, `cryptic_3ss_umis`, `cryptic_3ss_fraction`, `cryptic_3ss_fraction_dev`, `cryptic_3ss_high`, `exon_skip_umis`, `exon_skip_fraction`, `exon_skip_fraction_dev`, `exon_skip_high`, `splice_site_shift`, `splice_site_shift_dev`, `splice_site_shift_high`, `site_groups_used`
  - cell cycle: `s_score_expr`, `g2m_score_expr`, `cell_cycle_phase`, `cycling`
  - experimental scores: `SOS`, `RLR`, `SII`
  - experimental flags: `splice_overload_high`, `rloop_risk_high`, `splicing_instability_high`, `genome_instability_splicing_flag`

### Pipeline mode

Effective output directory:
- `<OUT>/kira-spliceqc`

Outputs:
- stage-7 outputs (`cells.json`, `cells.tsv`) with same flag rules as standalone
- pipeline contract outputs:
  - `spliceqc.tsv` (contract-formatted table for pipeline integration)
  - `panels_report.tsv`
- `summary.json`
  - includes additive `splicing_instability` block: `panel_version`, `thresholds`, `global_stats`, `cluster_stats`, `missingness`
- `pipeline_step.json`
- `kira_spliceqc_mqc.json`: MultiQC custom-content table (one row per sample:
  cell counts, QC fractions, Tier A / Tier B medians and flag fractions);
  `multiqc <OUT>` picks it up without a dedicated module.

Note: the contract table `spliceqc.tsv` and the per-cell table `cells.tsv` have distinct names, so neither overwrites the other.

## Stage 1 internal cache: `expr.bin`

`expr.bin` is an internal stage-1 binary cache used when input comes from 10x/H5AD.
It is written to `<effective out dir>/.kira-spliceqc-cache/expr.bin` and the
directory is removed when the run finishes; it is not an output artifact.
When stage-0 selected shared-cache input (`kira-organelle.bin`), stage-1 opens that shared cache directly and does not create `expr.bin`.

Format (little-endian, mmap-friendly):

Header (60 bytes):
- `magic`: `[u8; 8] = b"KIRAEXP1"`
- `version`: `u32 = 2`
- `n_genes`: `u32`
- `n_cells`: `u32`
- `counts_offset`: `u64`
- `libsize_offset`: `u64`
- `gene_index_offset`: `u64`
- `cell_index_offset`: `u64`
- `gene_id_offset`: `u64` (version 2: gene identifiers, e.g. Ensembl ids, after the cell names)

Counts section (gene-major sparse rows):
- per gene: `row_offset: u64`, `nnz: u32`, then `nnz` pairs `(cell_id: u32, count: u32)`
- pairs sorted by `cell_id`

Indexes:
- gene symbols and cell names stored as UTF-8 null-terminated strings

Determinism:
- genes sorted lexicographically (stable tie-break by original index)
- cells sorted lexicographically (stable tie-break by original index)
