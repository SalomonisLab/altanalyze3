# fastComm

`fastComm` is an early receptor-ligand communication component for scoring
sender-state to receiver-state interactions from one transcriptome capture.

The design keeps ligand-receptor expression as a required signal, then raises
confidence when the receiver state shows a downstream transcriptional response
consistent with that ligand, pathway, or ligand-receptor axis.

## Current Status

This first scaffold includes:

- fast state pseudobulk construction from cell-by-gene matrices or `.h5ad`
- complex-aware ligand and receptor expression scoring
- optional receiver-response scoring from a ligand/pathway/LR response matrix
- a source registry for autonomous collection targets
- ignored working directories for downloaded data, trained bundles, caches, and benchmarks

No toy ligand-receptor or response seed tables are bundled anymore, because
they were too small and too misleading relative to the actual intended
CellChat/NicheNet-backed workflow. Production use is expected to rely on
explicit user-supplied resources or on the built upstream bundle derived from
the official CellChatDB GitHub release and NicheNet v2 Zenodo bundle.

## Ignored Artifact Layout

Large files are intentionally excluded from git:

- `components/fastComm/training_data/`
- `components/fastComm/models/`
- `components/fastComm/benchmarks/`
- `components/fastComm/cache/`
- `components/fastComm/artifacts/`

The source registry lives at:

`components/fastComm/configs/source_registry.json`

Prototype evaluation notes and benchmark commands are tracked in:

`components/fastComm/EVALUATION.md`

## Build Upstream Resources

Build a larger human or mouse fastComm bundle directly from the latest
CellChatDB and NicheNet v2 resources:

```bash
python -m altanalyze3.components.fastComm.cli build-upstream-resources \
  --species human \
  --top-targets-per-signature 200
```

This writes ignored outputs under:

- `components/fastComm/training_data/processed/upstream/cellchat_nichenet_human/`
- `components/fastComm/training_data/processed/upstream/cellchat_nichenet_mouse/`

Each bundle contains:

- `ligand_receptor.tsv`
- `response_signatures.tsv`
- `manifest.json`

The human test build currently materializes:

- `7340` ligand-receptor interactions
- `290` non-empty CellChat pathway groups
- `1368` ligand/pathway response signatures
- `12966` response genes after NicheNet pruning

The mouse test build currently materializes:

- `8091` ligand-receptor interactions
- `1528` ligand/pathway response signatures
- `11312` response genes after NicheNet pruning

These generated resources are intentionally not committed to git.

If these upstream bundles exist, ordinary `fastComm score` and
`benchmark-h5ad` runs now prefer them automatically when species can be
inferred from gene symbols or supplied explicitly with `--species human|mouse`.

## Score Command

From a cell-by-gene expression matrix and metadata:

```bash
python -m altanalyze3.components.fastComm.cli score \
  --expression expression.tsv \
  --metadata metadata.tsv \
  --state-key cell_state \
  --output /tmp/fastcomm_scores.tsv
```

From AnnData:

```bash
python -m altanalyze3.components.fastComm.cli score \
  --h5ad sample.h5ad \
  --state-key cell_state \
  --output /tmp/fastcomm_scores.tsv
```

With receiver-response evidence:

```bash
python -m altanalyze3.components.fastComm.cli score \
  --h5ad sample.h5ad \
  --state-key cell_state \
  --response-matrix ligand_response.tsv \
  --output /tmp/fastcomm_scores.tsv
```

The response matrix should have rows keyed by `lr_key`, ligand, or pathway and
columns as genes. Positive values indicate expected induction in the receiver;
negative values indicate expected repression.

## Human And Mouse Gene Symbols

`fastComm` matches required LR/response genes case-insensitively and renames
matched input columns to the canonical symbols used by the LR and response
tables. This allows mouse title-case symbols such as `Cxcl12`, `Cxcr4`,
`Tgfb1`, and `Tgfbr1` to work with the built canonical human or mouse bundles.

The run summary reports:

- `n_required_genes`
- `n_matched_required_genes`
- `n_missing_required_genes`
- `missing_required_genes`

For production mouse resources, a species-specific LR/response matrix is still
preferred when interactions or response targets are not one-to-one orthologs.

## Scoring Model

The current initial score is:

```text
fastcomm_score =
  0.55 * scaled_lr_expression_score +
  0.30 * receiver_response_score +
  0.15 * positive_state_promotion_score
```

`lr_expression_score` combines ligand expression in the sender, receptor complex
expression in the receiver, expression specificity, complex completeness, and
database evidence weight.

`receiver_response_score` is the positive cosine agreement between the receiver
state delta and the expected ligand/pathway/LR response vector.

`state_promotion_score` keeps the signed cosine so antagonistic or mismatched
responses remain visible in the output.

`lr_empirical_p` and `fastcomm_empirical_p` are permutation-free upper-tail
rank statistics within the scored run. The companion percentile columns are
often easier to read for prioritization; they are empirical ranks, not
calibrated probabilities.

The CLI defaults filter weak raw evidence with:

- `--min-ligand-expr 0.01`
- `--min-receptor-expr 0.01`
- `--min-lr-expression-score 0.001`

These are deliberately permissive for normalized single-cell matrices. Raise
them for cleaner discovery reports.

## Benchmark A Dataset

Run split stability on one `.h5ad`, for example by donor:

```bash
python -m altanalyze3.components.fastComm.cli benchmark-h5ad \
  --h5ad sample.h5ad \
  --state-key "Level 2" \
  --split-key Donor \
  --output-dir components/fastComm/benchmarks/sample_level2_donor
```

Outputs:

- `full_scores.tsv`
- `split_<value>_scores.tsv`
- `split_stability.tsv`
- `benchmark_summary.json`

`split_stability.tsv` reports top-edge Jaccard and Spearman score correlation
against the full run.

## Build Learned Response Signatures

Convert long perturbation signatures into a scorer-ready matrix:

```bash
python -m altanalyze3.components.fastComm.cli build-response-matrix \
  --input cytokine_response_long.tsv \
  --output components/fastComm/models/cytosig_response_matrix.tsv \
  --manifest components/fastComm/models/cytosig_response_matrix.manifest.json \
  --id-col signature \
  --gene-col gene \
  --score-col score \
  --top-genes 200 \
  --min-abs-score 0.1
```

The output should be passed to `score --response-matrix`. Model outputs belong
under `components/fastComm/models/`, which is ignored by git.

## Development Roadmap

1. Add source collectors that materialize versioned LR, complex, signaling,
   TF-target, and perturbation-response tables under ignored paths.
2. Build a normalized evidence graph with signed signaling and provenance.
3. Train ligand-to-response priors from perturbation datasets and distill them
   into sparse matrices for fast inference.
4. Add calibration models for probability-like confidence scores.
5. Add benchmarks against perturbation recovery, spatial adjacency, receptor
   protein support, and runtime at 10k, 100k, and 1M cells.

### Circular differential networks

Render the exact selected ligand–receptor rows from a saved differential table:

```bash
python -m altanalyze3.components.fastComm.cli plot-network \
  --scores selected_differential.tsv --case aged --control young --output network.pdf
```

The table contains `sender_state`, `receiver_state`, and a signed effect column (`delta_score` by default). Each pair gets the signed sum of its submitted interactions. Opposing changes can cancel. Arrow width and opacity use the same absolute-effect and display-order scaling as fastComm in cellHarmony-web. The command operates on saved results without rerunning differential tests or changing which interaction rows were selected upstream.

For a saved native network payload, use `--payload network.json` in place of `--scores`. The static export preserves the payload's nodes, positions, differential colors, and edge widths, including thin shared-context connections where present.

## Differential Excel output

Run the existing sample-pseudobulk and cellHarmony differential commands. Each cell communication contrast writes a
filtered Excel workbook under its DEGs folder. Use `--alpha 0.05` for native adjusted P < 0.05 or
`--alpha 0.05 --use_rawp` for raw P < 0.05. Both statistics remain in each row. Selection reads the full
per-receiver statistics before DEG fold-change and display filters. The summary counts matrix rows, which can
include structural zeros. A header-only prediction sheet means no qualifying results. Existing TSVs are unchanged.

The web differential job accepts `report_metric` (rawp or adjp) and `report_alpha` in its differential config
(default adjp < 0.10). The workbook goes in the result archive. Each route retains its own test and adjustment.
Single-sample contrasts cannot produce inferential hits. Neither route adds unscored interactions or runs new
hypothesis tests. Install the project requirements including XlsxWriter to enable generation.

## Two-cohort interaction figures

The fastComm and isoComm `plot-donors` commands share the Figure 5 box plot renderer.
The reference group appears in blue and the case group in red. Each measured donor contributes one dot.
Boxes show medians and quartiles. Whiskers extend to the most extreme observations within 1.5 IQR of the box.
Brackets display the supplied raw P, with one star below `--alpha` (default 0.05), ns otherwise.
A missing test is marked unavailable. Plotting never fits a test, changes the adjustment or selects by P.

```bash
python -m altanalyze3.components.fastComm.cli plot-donors --panels panels.tsv --donors observations.tsv --output donors.pdf
```

For isoComm, substitute `altanalyze3.components.fastComm.isoComm` for the module.
Both tables use sender, receiver, ligand and receptor as the interaction identity. The panels table has raw_p,
young_n, aged_n, young_mean and aged_mean. The observation table has donor, group and score.
Use `--groups REFERENCE CASE` for other cohort names and the corresponding count and mean column prefixes.
By default every row is plotted in order, two per page. Repeat `--edge FROM TO LIGAND RECEPTOR` to specify
a display subset. Optional `--ymax` accepts one upper limit per displayed comparison. Registered isoComm publication
reports use the same boxes by default and retain their legacy filenames. Unpaired condition estimates have
no donor-level interaction scores and retain their mean display.
