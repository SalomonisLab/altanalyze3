# isoComm for human marrow aging

## Question

Which age-associated fastComm interactions contain a ligand or receptor subunit whose expressed transcripts differ in predicted protein structure or susceptibility to nonsense-mediated decay (NMD)?

The Figure 3 application retains the native scores and their statistical tests. The added analysis ranks predicted **subunit** changes from long-read RNA. RNA does not measure protein abundance, binding, receptor activation or causation. No artificial links, fitted AI weights, donor substitutions or cross-cohort expression projections enter the ranking.

## Reproduce the study

The AltAnalyze3 implementation lives in `altanalyze3/components/fastComm/isoComm*.py`. The study resources, frozen control definitions, command wrapper and results are under

`/data/salomonis-archive/LabFiles/Nathan/Revio/MDS-AML-KINNEX-5/isoform_final_20261016/analysis/Figure3_aging_20261021/isoComm_20261213`

This analysis used the local AltAnalyze3 Python environment on checksum-matched copies of all 46 cluster references. The cluster passed the seven unit tests and independent bundle verification. Each reference manifest records the paths on the execution host. To regenerate on another host, create fresh snapshots against the original study tree. Do not edit prior manifests.

Run in the deployed folder on an allocated compute node with the pinned fastComm source and scientific Python environment. The wrapper selects the archived code. Use a new output directory for each run.

```bash
output="$PWD/reproduction-$(date +%Y%m%d-%H%M%S)"
for mode in marrow kinnex isoforms
do
    bash src/run.sh snapshot "$mode" --output "$output" || exit 1
done
for mode in marrow kinnex
do
    bash src/run.sh replay "$mode" --output "$output" || exit 1
done
bash src/run.sh annotate isoforms --output "$output" &&
bash src/run.sh render isoforms --output "$output"
```

For a local run, invoke `python -m altanalyze3.components.fastComm.isoComm` in place of `bash src/run.sh`. Supply `--analysis /absolute/path/to/analysis --resources /absolute/path/to/isoComm_20261213/src` at snapshot time. Dependencies include NumPy, SciPy, pandas, h5py, anndata, Matplotlib and the archived fastComm dependencies. The CLI is study-specific. Source layout, donor contracts, native pins, study controls, graph labels and interpretation checks must be reviewed before adapting it to another experiment. The lower-level architecture, association, permutation and ranking functions accept other inputs.

Run `python src/test_isoComm.py` for negative and positive tests. Run `python src/verify_run.py results` on the delivered bundle for source digest correspondence, native identities, differential statistics, coverage, control directions, multiplicity and file checks. The delivered bundle includes the independently recorded `cluster_sources.json`. Keep this provenance with results moved between machines.

## Native baseline

* **Marrow.** The supplied 12-arrow graph comes from the full-gene Illumina analysis with 8 young and 6 aged donors. Starting with the archived 557,988 donor interactions, fastComm rebuilt the sample pseudobulk exactly for all 41,805 candidates. This is a checkpoint replay. The cell-level Illumina scoring stage was not repeated.
* **KINNEX gene expression.** The historical run used 3 young and 5 aged donors. From its archived first pass, fastComm rebuilt the ordered 7,948 candidates and rescored the 52,459-cell gene matrix (22,962 features). CellChatDB, minimum 5 cells, minimum LR score 0.2, no state-pair cap and no response score. Maximum absolute deviation was 4.44 × 10⁻¹⁶ over 55,574 donor scores. Pseudobulk values and axes were identical. Native resource genes absent from the gene matrix remain in the original benchmark report. None of its listed missing genes are in the KINNEX candidate subunits.
* **KINNEX isoforms.** The source has 2,168 pseudobulks and 792,438 transcript features. All are inventoried. The aging roster has 513 observations, 4 young and 5 aged donors, including 251H with data in HSC-1, HSC-2, MPP-1, MPP-2, MPP-MEP and MEP-2. All comparisons follow their original rosters. Cohorts partly overlap and are not independent replications.
* Both replays verify native donor counts, means and reported contrasts. Native cellHarmony reports log₂(1 + mean(expm1(score))) in this score range. The output keeps raw score means separately. Reported tests and adjusted values come from the original differential tables. Unreported tests remain unavailable. The original display rule uses cross-lineage pairs, at least 3 donors per arm, absolute displayed difference ≥ 0.1 and BH q ≤ 0.05 within receiver for the two-sided moderated test. The original graph shows five largest positive and five largest negative sums. Shared arrows require the same interaction in the top 5% within LR with score ≥ 0.1 in ≥ 3 donors and ≥ half the roster of each group.

## From transcript to subunit

1. Decompose each interaction using the archived fastComm overlay. Measure ligand subunits in senders and receptor subunits in receivers. Keep the top-50 response signatures separate and key them by ligand, receptor and receiver state. A downstream association cannot become a direct edge.
2. Resolve the source Ensembl loci using the annotated feature table, bidirectionally unique APPRIS renames, verified aliases and reviewed human UniProt references. Retain alternative names in `symbol_conflicts.tsv`. A CCL3L3 locus is not assigned to CCL3L1. Of 1,879 requested symbols, 1,279 have 63,775 measured transcripts. The remaining 600 include response targets and 14 direct symbols. All 11 renamed response targets with a unique APPRIS locus present in the matrix were reconciled. See `unassessed_symbols.tsv` and each component's coverage field. There is no zero fill for absent genes or states.
3. Check the protein summary against FASTA using AltAnalyze's first-methionine length convention. Eighteen unique transcript IDs have different count and ORF locus IDs. All 18 have empty proteins and explicit NMD calls. Preserve both fields and the original count locus. Any conflicting coding assignment halts execution.
4. Partition counts into predicted NMD risk, predicted escape with retained sequence, predicted escape with reference differences, and unknown. The retained class requires Not-NMD and all annotated signal, transmembrane, intramembrane and domain sequences exactly present in order. Without selected regions require full protein identity. An undefined interval requires full identity or stays unknown. This strict proxy can penalize benign substitutions and miss changes outside annotated regions. A retained membrane anchor alone cannot establish retention of a separate binding domain.
5. For each donor, divide class counts by all counts for that gene. A zero denominator yields undefined usage. CPM uses the full library and includes zeros. Report aged minus young means, leave-one-donor-out extrema, total reads, transcript-level changes, and CPM alongside shares. The FLT3 pool sums five states within each donor before normalization. The pooled control is additional to individual state estimates.
6. Assess usage with at least three positive donors per arm and complete classifications for expressed counts. Rank by absolute mean fraction change in percentage points. Break ties by absolute native contrast, then identifiers. No control bonus. For the original graph, choose one leading subunit per displayed arrow. The two discovery panels choose at most ten distinct subunits and distinct directed cell pairs per panel. All rows, including missing and unselected cases, remain in the exported tables.
7. Compute a two-sided exact donor-label permutation test of the absolute mean fraction difference, conditional on detection, without covariates. Apply BH once over 23,226 assessable state–gene contrasts, including the pooled FLT3 control. The minimum q was 0.3003. The screen is exploratory. Detection, small counts and donor composition can dominate rankings. Omit-one ranges measure sensitivity, not confidence intervals. Archived splice-event adjusted P values and native fastComm q values answer separate questions.

## Biological checks and examples

The rules in `src/rules.json` formalize prior study hypotheses from session `6b1e7f5c-b24c-83e9-bc2f-86b235e94163`. The workflow checks all 20 prior state-by-cohort control rows, coding lengths, NMD predictions, reference IDs and available genomic and protein domain projections. A MANE transcript is one particular reference isoform. Its fraction can differ from the sum across all feature-retaining transcripts.

* **PLSCR1** is a [granulopoietic response modifier in experimental models](https://pmc.ncbi.nlm.nih.gov/articles/PMC3133439/). The 318-aa reference gains usage relative to a 41-aa NMD-risk transcript. Myeloid intermediate 2 MANE CPM rises from 8.90 to 16.21 as total CPM falls from 73.02 to 23.30. The MANE CPM direction persists on omitting any donor in all three selected populations.
* **LTB** participates in [lymphotoxin receptor binding as part of a complex](https://pmc.ncbi.nlm.nih.gov/articles/PMC3856818/). The 77-aa form is predicted to escape NMD. It retains the membrane anchor, but only 6 of 154 projected TNF-domain residues match. Cycling early pro-B MANE usage falls from 64.4% to 55.1%. Its CPM increases with donor-sensitive direction. Event adjusted P values range from 0.686 to 0.693. Neither native candidate roster contains this ligand complex.
* **FLT3** pooled HSC/MPP MANE usage falls from 24.5% to 17.1%. The 739-aa NMD-risk transcript has incomplete kinase sequence. The pooled CPM sign is donor-sensitive.
* **Direct components.** The original ERP-7 → Stromal Vascular arrow highlights LGALS9. ENST00000313648 gains 26.2 pp and differs at the second galectin domain. In the KINNEX-only MultiLin-GMP-1 → pre-DC-2 interaction, the CD44 retained fraction decreases 28.2 pp and the 78-aa ENST00000526025 lacks an intact reference Link and transmembrane sequence. The largest stromal-screen shift, cDC2-1 LGALS9, has only 9 young and 4 aged reads. All are hypotheses for follow-up.

## Output guide

| Location under results | Contents |
| --- | --- |
| figures/isoComm-aging.pdf | Network, ranked comparisons, controls and transcript mechanisms. Individual PDF, SVG and PNG files accompany it. |
| marrow/ and kinnex/ | Reference manifests, ordered axes, parity reports, native edge tables and reconstructed pseudobulk matrices |
| isoforms/figure3_arrows.tsv | Original 12 arrows, coverage, selected subunits, shifts, donor counts, tests and transcript IDs |
| isoforms/*_annotated.tsv.gz | Complete native candidate rosters with leading subunit and coverage counts |
| isoforms/*_direct.tsv.gz and *_response.tsv.gz | Complete direct and response evidence. Join response records by receiver state, ligand and receptor. |
| isoforms/*_ranked.tsv.gz and *_selected.tsv | Ranked assessable components passing display rules and the smaller plotted selections |
| isoforms/transcript_evidence.tsv.gz and expressed_transcripts.tsv.gz | Transcript predictions and nonzero state/cohort measurements, joined by original matrix column |
| isoforms/donors.tsv.gz and all_state_components.tsv.gz | Donor-level counts, CPM, fractions, group contrasts and permutation results |
| isoforms/controls.tsv, control_donors.tsv and control_splicing.tsv | Prespecified control contrasts, donor values and matched archived splice events |

