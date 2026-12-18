# isoComm functional networks in aging marrow

## Unsupervised pooled hybrid network

**pooled_hybrid_isoform_drivers.pdf** is the main graph. It draws the largest isoform-driven changes in the pooled hybrid. The edge universe includes all eligible interactions from both reference databases. The graph selects using numerical ranks with no gene-list input, and shows two associations for each displayed directed connection.

```bash
python3 isoComm.py drivers current major_drivers --hybrid hybrid_pooled
python3 isoComm.py hybrid-plot major_drivers/ranked_interactions.tsv.gz pooled_hybrid_isoform_drivers
python3 isoComm.py hybrid-plot major_drivers/ranked_interactions.tsv.gz pooled_hybrid_all_edges --all-edges
```

The ranking is computed separately for KINNEX-to-KINNEX, KINNEX-to-pooled short reads and the reverse direction. The score decomposes donor-matched contrast into ligand, receptor and covariation terms. A major isoform contribution has the same sign as the total change and accounts for at least 50% of the absolute decomposed change by default. Only KINNEX endpoints contribute to that attribution in the mixed model. Apply `--min-isoform-share` or `--max-q` when building the driver rankings. Gene-only rows remain in the candidate table and can appear with `--all-edges`. Within each assay, the primary graph draws one leading molecular association per pair and groups exact complexes by their required subunits. It shows up to three directed cell-state pairs from each of the three assays with KINNEX information.

The default display ranks effects and retains their original interaction q values. Applying `--max-q 0.05` produced an empty edge display in this cohort. The full ranked interactions and component scores are available in major_drivers. The optional historical and gene-specific audit figures are independent of this command.

**aging-hybrid-LTB-TGFBR2-PLSCR1-CRHBP.pdf** opens with the four requested splice events at the top, followed by the same graph and the same 18 automatically selected associations. The earlier pooled_hybrid_review.pdf link opens the revised layout. Run `python3 render_aging_hybrid_review.py` from this directory to regenerate it. The report script independently repeats edge selection and checks every displayed association before adding labels.

## Graphical ranking of signaling and marrow homing

**aging-signaling-homing-ranks.pdf** contains the rank curves, ranked homing bars and the niche CXCL12–CXCR4 decomposition. The first page ranks all eligible non-self interactions with a KINNEX endpoint separately in each assay class using the absolute isoform term. Exact example labels are joined after ranking. PLSCR1 is a response-signature label on the IL7 interaction. CRHBP in HSC-1 lacks an eligible intercellular edge.

The homing view uses documented interactions with at least one HSC, MPP or LMPP endpoint. The molecular rules use full ligand and receptor subunits for CXCL12–CXCR4, VLA-4–VCAM-1, LFA-1–ICAM-1 and selectin-mediated contacts. The plotted bars show the leading cell pair for each molecular association within an assay. The TSV includes all eligible pairs, signed values and original BH results. The homing filter is a biological grouping and does not measure migration. [Marrow homing review](https://pmc.ncbi.nlm.nih.gov/articles/PMC5558790/) · [Selectin homing experiments](https://pmc.ncbi.nlm.nih.gov/articles/PMC3700604/)

The second page uses the separately verified pooled sensitivity result to evaluate all eligible Osteoblast and Stromal Vascular CXCL12→CXCR4 links to HSC, MPP and LMPP receivers. Both age arms use pooled short reads for the niche endpoint because young niche KINNEX observations were unavailable. The script reconstructs the frozen donor masks and effects before extracting the CXCR4 isoform term. The capture-weighted and unweighted axes have different units. They can be compared by sign.

```bash
python3 plot_aging_signaling_homing.py major_drivers/ranked_interactions.tsv.gz \
  hybrid_pooled_sensitivity ../inventory/interactions.tsv aging-signaling-homing-ranks
```

## Scored drivers for the numbered arrows

**aging-hybrid-scored-drivers.pdf** opens with the hybrid network and follows it with a ranked table for each numbered connection. Each table shows up to 20 distinct ligand–receptor associations ranked by absolute isoform contribution. It identifies the database, gives the signed edge change and isoform term and reports the matched donor counts, exact P and BH q. The companion TSV also retains sender, receiver and covariation terms. Each number refers to the same arrow in the graph. The command verifies the original preview rows before it expands the table.

```bash
python3 isoComm.py edge-drivers major_drivers/ranked_interactions.tsv.gz \
  pooled_hybrid_isoform_drivers.tsv aging-hybrid-scored-drivers \
  --graph pooled_hybrid_isoform_drivers.pdf
```

The graph's major-isoform display rule applies to the expanded rows, so some numbered connections have fewer than 20 qualifying associations. The optional `--all-edges` mode requires the numbered TSV from the all-edges graph. No gene list is supplied.

## Role-specific rankings inside the hybrid plot

**aging-hybrid-top20.pdf** pairs the automatically selected hybrid network with four ranked cell-state and mechanism panels. Within each biological role, the tool ranks all eligible genes by the absolute aged-minus-young difference in the corresponding KINNEX isoform score. Roles come from the interaction and response catalogs or reviewed reference secretion annotations. Separate roles have separate ranking universes.

```bash
python3 isoComm.py role-plot major_drivers/ranked_components.tsv.gz \
  ../inventory/roles.tsv.gz current/architecture.tsv.gz \
  major_drivers/ranked_interactions.tsv.gz aging-hybrid-top20 \
  --context Pro-B-Early-cycling ligand-binding \
  --context MPP-1 receptor-insertion \
  --context Pro-B-3 response-target \
  --context HSC-1 secreted-product
```

No gene symbols are supplied. The aging figure selects these four cell-state and mechanism contexts for display. The complete state and role rankings are exported regardless of the displayed contexts. The left insets are ranked component changes and the numbered arrows are automatically selected hybrid communication pairs. The insets can include an isoform change even when a gene has no eligible intercellular edge. These ranks are descriptive and make no changes to the original interaction tests or BH families.

## Pooled aging hybrid

**isoComm-pooled-aging.pdf** is the current hybrid report. Page 1 shows the primary model. Page 2 covers niche sensitivity. Pages 3–5 reconcile the historical plot and show curated splice events and their network links. The earlier capture-specific figures remain available as historical results.

The primary hybrid pools linear CP10K sums and cell counts across TNC+ and CD271+ within each donor and state before scoring. It includes 223,754 CD271+ and 94,024 TNC+ cells. Fractions refer to the combined captured cells in a donor. Donors contributing one of the two gates use their observed cells. The model uses KINNEX wherever a state has any long-read observations. It uses gene expression for the nine states with no KINNEX measurements. The extension includes 694,404 mixed and 569,353 gene-only tests. The 329,144 KINNEX-only comparisons are available alongside them in the integrated connection table. Statistics use their original test families.

Osteoblast and Stromal Vascular have KINNEX observations from two aged donors each and zero young donors. Their differential effects under the primary model are unavailable. The pooled sensitivity analysis replaces the one-arm states with pooled expression in both age groups and tests only pairs involving these states. It has 3,447,754 tests. Neither pooled analysis has discoveries at 5% BH FDR.

```bash
python3 isoComm.py hybrid ../study.json .. current reranked expanded hybrid_pooled --gates CD271 TNC
python3 isoComm.py hybrid ../study.json .. current reranked expanded hybrid_pooled_sensitivity --gates CD271 TNC --one-arm-sensitivity
python3 verify_networks.py hybrid_pooled hybrid_pooled_sensitivity
python3 audit_aging_comparison.py
python3 pooled_report.py
```

Use `--by-gate` to reproduce the previous capture-specific command. The historical graph audit matches directed state pairs and complete interaction subunits, records donor coverage and compares signed differences across available estimands. The curated audit links archive events to exact transcript and state keys. `reconciliation/curated_isoforms.tsv` includes predicted protein features and edge coverage. `reconciliation/edge_isoform_annotations.tsv.gz` lists associations by ligand, receptor or response role. An entry connects the splice event to a catalog association at the same state. It does not transfer event significance to the interaction.

For the earlier capture-specific analysis, see **isoComm-report.pdf** in isoform_only/mechanism. The first three pages cover isoform-only results, the next four cover mixed assays and the last five show receptor structures. The separate literature.md evaluates the exact TGFBR2 and CRHBP events and the limits of functional inference. The older reports outside mechanism are retained for baseline comparison.

## Running isoComm

Use Python 3.11 with the supplied requirements. From isoform_only/mechanism, use fresh output paths. The package also exposes the commands through python -m altanalyze3.components.fastComm.isoComm. The wrapper calls the pinned fastComm complex parser and protein evidence utilities. It does not consume the native expression network.

```bash
python3 -m pip install -r ../requirements.txt
export PYTHONPATH="$PWD/..:$PWD/../clean"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 isoComm.py single input_aged repeat_aged
python3 isoComm.py single input_young repeat_young
python3 isoComm.py mechanism ../study.json .. human.jsonl.gz replay
python3 isoComm.py network ../study.json .. human.jsonl.gz replay new_network
python3 isoComm.py hybrid ../study.json .. replay new_network expanded new_hybrid --gates CD271 TNC --by-gate
python3 verify_networks.py
```

The two single runs each use one cohort only. The archive supplies example raw integer CSR transcript counts, ordered donor and state rows, ordered transcript keys, mapped regions, interaction and response catalogs, and SHA-256 manifests. Match the annotated transcript axis exactly when replacing counts. New transcripts need new protein annotation. A missing or ambiguous identity must be reconciled before substituting inputs. A supplied single cohort must support estimation of dispersion. No reference cohort or age labels are needed.

For a new comparison, set the donor groups, ordered contrast, reference files and verified identities in the study manifest, using ../study.json as the schema. Rebuild the baseline with prepare and discover in a fresh baseline directory before mechanism. See ../README.md for the underlying input contract. The network command also accepts --condition NAME to refit one arm. All analysis scripts require validated inputs. This implementation expects the fastComm and KINNEX schemas. The figure scripts are specific to this study.

Verification compares separate runs to the packaged reranked tables, checks the two full hybrid score tensors, reconstructs donor contrasts, samples label permutations and reproduces the full hybrid BH family. The stored hybrid input manifest references iso/endpoints.npz which is byte-identical to reranked/endpoints.npz. The challenge.py replay check uses a second independently generated mechanism result in repeat. checks.log and validation.log record the completed tests.

## What the scores mean

The annotations in current/architecture.tsv.gz use global protein alignments to a pinned reviewed human catalog. For each transcript, the minimum fraction of identical residues across applicable regions measures retention. Partner-named interfaces take precedence. Architecture proxies include extracellular regions, mature peptides, trafficking and anchoring, cytoplasmic transduction and effector regions. Insertions and potentially soluble forms are separate annotations. Unknown localization and intracellular conflicts remain flagged in current/roles.tsv. An unannotated region has no added penalty. Only 7,125 eligible comparisons have a named partner interval. Sequence retention cannot establish affinity or essentiality.

The ordered model assigns NMD escape prior means of 0.25, 0.50 and 0.75 by prediction category, and coding prior means of 1/3 or 2/3 by ORF and reference evidence. No ORF gives zero. These ordered uniform prior means are uncalibrated. Strict, permissive and unpooled sensitivity columns show assumption dependence. The Dirichlet–multinomial model pools donor fractions toward the equally weighted state–gene mean with one concentration estimated from within- and between-donor diversity. The joint fit was 30.428 across 137,218 informative strata. A zero-depth measurement remains unknown. This empirical Bayes estimator uses posterior means. Label tests condition on the estimated scores and do not integrate all structural uncertainty.

All required subunits form a geometric mean on each side. The two side scores multiply within a donor. For non-protein signals the sender uses an effector proxy. Receptor scores also require transduction retention where known. Response programs summarize isoform functionality for the subset of signature genes observed in every sampled donor of a state. Target coverage is explicit. These summaries cannot demonstrate pathway activation, inhibition or causality.

## Reading the results

* **current/edges.tsv.gz** contains all 329,144 contrasts, matched donor counts, decomposition, scenario checks, annotation flags and receiver program evidence. **current/programs.tsv.gz** gives target identities and coverage. Component, program and edge tests have separate BH families. None passed 5%.
* **reranked/** contains connections.tsv, drivers.tsv.gz and pathways.tsv.gz for each ordered pair and source. The aged and young subfolders contain all single-condition scores. Rankings use absolute change, with ties at 12 decimal places broken by interaction ID. The signed connection mean is descriptive. The two leading associations in the graph can point in opposite directions. Single-condition activity is a composition-based potential. It has no enrichment P value.
* **hybrid/routing.tsv** retains all 89 states. Strict extension rows use gene expression for nine states absent from KINNEX. The original isoform edges remain unchanged. Fourteen states with only one KINNEX arm are analyzed separately in capture rows using the same gene assay in both age groups. The 66 states with both arms always use isoform scores, including when individual genes have no reads. The two aged observations in each niche state are retained in KINNEX. Two donors cannot support a three-donor estimate.
* **expanded/** contains the validated 3,164 sample–capture–state aggregates over all 35,286 genes. The age manifest is under fastcomm/aged_vs_young. Gene-only scores use mean linear CP10K times state frequency within a donor and gate. Measured zeros stay zero. Missing states stay unknown. The 40 unmatched prior symbols retain index −1 in hybrid/genes.tsv and yield unknown endpoints. Five explicitly recorded matches use two shared Ensembl IDs, [CMKLR2/GPR1](https://www.ncbi.nlm.nih.gov/gene/2825) and two case-normalized human symbols. The full annotated priors remain in interactions.tsv. CD34 expression was retained in the input and the requested CD271 and TNC gates were scored separately. Gene-only expression is a coding proxy. Sorted cell frequencies represent the capture.
* **hybrid/** has per-gate connections, ranked drivers, pathways, donor scores and complete test arrays. Join each *_tests.npz by pair to *_pairs.tsv and by interaction to interactions.tsv. Each *_scores.npz is indexed by interaction, state and donor. GE-ISO and ISO-GE use up to eight overlapping donors. GE-GE uses gene data on both sides. Never compare magnitudes across assay classes. without_frequency provides the unweighted difference. Pathway tables group by source and program. A ligand name substitutes for a missing pathway label. Program statistics attached to ISO receivers refer to the separate KINNEX screen.
* All comparisons are case minus reference with at least three complete donors in each group, exact two-sided donor-label tests, no covariate adjustment and leave-one-out ranges. BH includes all 7,809,304 additional tests together, including zeros and both gates. The small donor count limits resolution. No benchmark establishes superiority over CellChat.
* **events/** records post hoc donor checks. The prior transcript scan and protein plots have their own denominators and test families. PLSCR1 was looked up after discovery. No named example influenced fitting or scoring. The LTA audit is in ../LTA_audit. Do not infer a full LTA+LTB complex from LTB alone.

