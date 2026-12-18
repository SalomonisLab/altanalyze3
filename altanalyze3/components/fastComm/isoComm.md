# isoComm • functional isoform discovery

## What does a score measure?

For a proposed interaction in two cell states, how much of each required gene's transcribed RNA encodes a predicted non-NMD product with the checked reference features? Does their joint usage differ by condition? These are estimates of transcript composition. They cannot establish that two cells contact each other, the proteins are made, or pathway activity changes.

The default `isoComm.py run` reads long-read transcript counts, sample labels, protein and feature annotations, and a curated interaction catalog. It calls fastComm for subunit parsing and response signatures. It never reads gene-level expression matrices, expression-derived rankings, historical edges, named examples or an existing figure. It does not train a model. It calls no language model and uses no example-specific protein overrides. The previous fixed Illumina diagram is a historical annotation exercise and should not be used as the isoform discovery result.

## Open the analysis

* `isoComm.html` is a self-contained browser for every tested edge. Search by state, gene, program, response lead or source. Inspect supporting read depth, both group means, omitted-donor ranges and the individual terms in the contrast. Filters do not recompute tests. The original rank is the row order of `discovery/edges.tsv.gz`, one-based. The `edge` field is an internal zero-based identifier, not a rank.
* `figures/isoComm.pdf` shows the leading distinct non-self directed state pairs, overall reference distribution, read depth, donor measurements, alternative transcripts and response signatures. The SVG and PNG panels are separate. `figures/display_transcripts.tsv` includes every measured transcript contributing to the displayed pairs.
* `analysis_plan.md` and `plan.sha256` identify the scoring, testing and display decisions recorded before running the interaction tests. The previously discussed examples were known to the analyst. They were queried only after the discovery files were frozen. This is not an independent biological validation.

## Run the tool

From the extracted isoform_only folder, use Python 3.11 and the supplied requirements. The standalone runner imports the pinned fastComm modules from `clean/`. Use a fresh output directory. On the cluster use `study.cluster.json` in the command instead of `study.json`. The cluster manifest differs only in filesystem locations.

```bash
python3.11 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
shasum -a 256 -c plan.sha256
PYTHON=python bash run.sh run study.json run01
PYTHONPATH="$PWD/clean" python validate_isoComm.py run01
PYTHONPATH="$PWD/clean" python test_isoComm_functional.py
```

For an installed checkout, use `python -m altanalyze3.components.fastComm.isoComm run STUDY.json NEW_OUTPUT`. For separate execution, use `prepare STUDY.json NEW_OUTPUT`, then `discover STUDY.json OUTPUT`, then `report OUTPUT`. The report requires the matching frozen discovery, input inventory and method. A missing or altered record halts the corresponding check.

Optional `lookup OUTPUT NEW_DIRECTORY GENE [GENE ...]` queries the immutable results. It reports every requested gene, including absent and untestable genes, its source-defined roles, ranks across the original families, actual matching interactions, donor support and transcript predictions. No queried gene is inserted into a prior or score. The historical overlay commands are available separately in the original checkout for replication only.

## Study manifest and data contract

Start a new study with a copy of the manifest structure. Hash the original files with SHA-256 before execution. The input manifest holds exactly the following fields.

* `contrast` gives the two groups in case, reference order. `groups` maps every donor in the comparison to its independently recorded group. In `meta`, use tab-separated uid and groups. Replicate library rows must agree. The exact permutation implementation supports up to 63 donors for coverage masks and stops above two million label assignments per design. This version targets small donor cohorts.
* `methods` pins fastComm scoring.py and isoform_overlay.py. Each entry in `sources` contains path and sha256. Paths are relative to the study file or absolute. `h5` contains sparse nonnegative integer transcript counts with unique state.donor-isoform observations and ENSG:transcript variables. `axes` is a gzipped JSON object with the complete independently recorded ordered obs and var arrays.
* `protein` and `fasta` are the AltAnalyze protein summary and gzipped translation export. `symbol` contains only ensg and symbol columns. The KINNEX lookup is the locus/name projection of the annotated feature table described in symbol_source.json. No statistics in that table are inputs. `aliases` supplies verified symbol and ensg aliases. `appris.tsv` provides gene and MANE transcript annotations. Each line of `reviewed.json.gz` is an array of reviewed accession, gene symbol, Ensembl IDs, protein sequence and feature intervals (type, description, start, end). Coordinates are one-based inclusive.
* `lr` is the full fastComm human reference with source, ligand, receptor, pathway and interaction_class. Required subunits use +. `response` is the ligand/pathway-by-target NicheNet prior. A prior association is not proof of direct physical binding. In particular, a NicheNet single gene entry should never be treated as evidence that a separately defined multimeric CellChatDB complex was measured.

## Three evidence layers

**Protein prediction.** Check ORF length using the first methionine convention of the study's translation export. Partition counts into NMD risk (including potential NMD), retained, reference differs and unknown. Require a unique reviewed reference and ordered exact matching of annotated signal, transmembrane, intramembrane and domain segments for retention. When no selected segment is defined, require full sequence identity. A transcript with an uncertain boundary is unclassified unless the full protein matches. Missing features, an altered sequence and predicted NMD are separate fields. Counts with no coding or reference evidence cannot be substituted with a presumed functional product.

The rule is deliberately strict. A benign substitution can break exact identity. A retained feature may have changed its context. A predicted NMD transcript can escape decay. The method cannot establish a novel binding interface, loss of specific activity, altered affinity, protein surface abundance or a gain of function. The measured contrasts describe retention of annotated reference features. Novel domain gains and interaction-specific residues require independent mechanistic evidence.

**Ligand and receptor.** For each donor, state and gene, divide retained counts by the sum over all observed isoforms of that gene. Do not multiply by total RNA, CPM, gene detection rate, state specificity, abundance, database confidence or a gene-based fastComm score. Each complex uses the geometric mean of its required subunit fractions. The donor score is the sender complex fraction times the receiver complex fraction. The score lies between zero and one. It is a model of joint availability, not a calibrated probability. An observed fraction of zero yields zero. Missing donors, any unknown expressed mass, insufficient annotation and zero denominators remain unavailable.

**Signaling programs.** Use fastComm's top 50 positive NicheNet targets for a ligand or its pathway, excluding direct subunits. Test each state–gene combination once. Report the number measured, both shift directions, median shift and the largest absolute response-component shift. Each target has its own eligible donors. Report receiver context independently. Response terms have no effect on binding score or rank. `programs.tsv` groups by annotated pathway or, without a pathway, by source ligand. This is a descriptive summary of subunit and target measurements. There is no pathway activation or causal test. No unseen cell state was imputed.

## Statistics and availability

The condition effect is the difference of mean donor products. Mean ligand shift times the midpoint of receptor means, mean receptor shift times the midpoint of ligand means, and the difference in within-group covariation sum to the total. These terms describe the same matched donors. Leave-one-donor-out ranges quantify sensitivity and are not confidence intervals.

A comparison needs complete measurements for at least three donors per arm. Enumerate every label assignment preserving the available group counts. Use the two-sided absolute difference test, without covariates. Apply Benjamini–Hochberg correction across all assessable ordered interactions including self, and separately across unique assessable state–gene comparisons. Tests assume exchangeable donor labels conditional on availability. Detection and library differences can violate this assumption. There is no read-count weighting or biological threshold chosen after viewing the examples.

The universe is stored losslessly as interactions × sender states × receiver states in `discovery/universe.npz`. For interaction i, sender s and receiver r, the bitwise AND of ligand_masks[i,s] and receptor_masks[i,r] identifies every common donor, with bit order in donors. The same index vectors include combinations with no measurements. `coverage.tsv.gz` tabulates this universe by donor counts. The `inventory/measurements.npz` coverage tensor is indexed by state, donor and gene. Codes are 0 absent state, 1 unmapped, 2 zero reads, 3 unknown classification or reference, and 4 assessed. There are no implicit zero scores. The companion views preserve observation and role rosters, mapping conflicts and sparse transcript fractions.

## KINNEX aging result

The source roster comprised 2,168 pseudobulks and 792,438 transcript IDs. The nine-donor aging design comprised 513 observations across 80 states. The two stromal states Osteoblast and Stromal Vascular each had two aged and zero young donors. Neither supports an age contrast. The catalog provided 3,217 CellChatDB and 4,123 NicheNet interactions. Among 8,077 unique subunit and response symbols, 5,024 mapped to 232,475 transcripts. All 3,053 unavailable symbols remain inventoried. Sixty unique transcripts had different count and ORF loci, all with verified zero-length NMD calls. The workflow preserves both IDs and refuses incompatible coding assignments.

Of 46,976,000 possible ordered combinations, 329,144 were assessable, including 7,506 self comparisons. Minimum global edge q was 0.622. The 91,744 unique component tests had minimum q 0.317. The ten largest non-self contrasts all had at least one required subunit with one read in a donor. Five of these ten share a single sender-side MICB observation pattern. They are correlated hypotheses, not five independent confirmations. A shift in a database prior cannot support a claim of altered physical signaling by itself.

## Validation and limits of comparison

A second run from the raw inputs using only pinned fastComm modules reproduced the contents of all 19 inventory and discovery files after decompression. The independent validator rebuilt every assessed donor product from exported transcript fractions and checked all contrasts, all edge q values and 100 exact tests. Test fixtures cover abundance rescaling, usage changes at fixed abundance, separate endpoint effects, a null, unknowns, complex members and domain integrity. The expression-only fastComm comparator remains unchanged when isoforms switch at fixed gene totals, while this score changes. This is a software specificity test. It does not establish a performance advantage over CellChat.

A biological benchmark would require held-out donors and interaction families with independent surface-protein or perturbation readouts. Compare matched interaction universes, group definitions and coverage, report unavailable cases, and evaluate precision–recall and direction agreement against observed changes. No such endpoint was used to choose this ranking.

