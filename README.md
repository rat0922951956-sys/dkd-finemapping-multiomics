# Diabetic kidney disease fine-mapping and kidney multi-omics

Analysis code and derived results for *Cross-Ancestry Fine-Mapping and Kidney Single-Cell Multi-Omics Prioritization of Diabetic Kidney Disease Susceptibility Loci*.

The study compares clinical diabetic kidney disease (DKD) associations with kidney function and albuminuria in diabetes. Kidney molecular QTLs, single-nucleus data and cis-Mendelian randomization (cis-MR) inform candidate gene ranking.

[Summary tables](results/tables/) · [Figures](results/figures/) · [Analysis scripts](scripts/) · [Reproduction guide](docs/REPRODUCTION.md) · [File checksums](SHA256SUMS)

## Reproduce the four figures

From the repository root, run these commands in a fresh Python environment. No cohort downloads are needed. The plotting command replaces the eight figure files in your working copy. Run the integrity check before plotting.

```bash
python verify_results.py
python -m pip install -r env/requirements-figures.txt
python scripts/06_figures/make_main_figures.py
```

| Figure | Question | Files |
|---|---|---|
| 1 | How do the 44 selected regions differ across phenotypes and after T2D conditioning? | [PNG](results/figures/Fig1_DKD_Loci_Architecture.png) · [PDF](results/figures/Fig1_DKD_Loci_Architecture.pdf) |
| 2 | Which analyses produced credible sets and which variants overlap kidney chromatin peaks? | [PNG](results/figures/Fig2_SuSiEx_Finemapping.png) · [PDF](results/figures/Fig2_SuSiEx_Finemapping.pdf) |
| 3 | Which genes have kidney QTL matches and differences in nuclear RNA expression? | [PNG](results/figures/Fig3_Compartment_QTL_and_SingleCell.png) · [PDF](results/figures/Fig3_Compartment_QTL_and_SingleCell.pdf) |
| 4 | How do candidate genes score across six criteria? | [PNG](results/figures/Fig4_Target_Scorecard_and_cisMR.png) · [PDF](results/figures/Fig4_Target_Scorecard_and_cisMR.pdf) |

## Supplementary tables

All 20 tab-delimited files are in [results/tables](results/tables/). The files retain the original analysis labels. The rows of the fine-mapping tables cover all selected regions, including regions outside a track's eligibility criteria.

| Group | Contents |
|---|---|
| S1 | [Region selection, conditioning and algorithmic class](results/tables/Table_S1_DKD_Loci_Classification.tsv) |
| S2 | [Combined LD diagnostics](results/tables/kriging_ld_qc_summary.tsv) and the separate [DKD](results/tables/kriging_ld_qc_dkd_eur.tsv) and [eGFR](results/tables/kriging_ld_qc_dm_egfr.tsv) files |
| S3 | Four pairs of `finemapping_summary_*.tsv` and `high_pip_variants_*.tsv`. Suffixes are `trackA`, `trackB`, `trackB_uacr` and `dm_egfr`. Candidate tables use maximum PIP ≥ 0.1. |
| S4 | [Kidney QTL overlaps](results/tables/susztak_compartment_qtl_hits.tsv) and [gene summary](results/tables/susztak_target_gene_summary.tsv) |
| S5 | [Chromatin overlaps](results/tables/gse195460_snatac_snp_overlaps.tsv), [nuclei by cell type](results/tables/gse195460_celltype_counts.tsv) and [expression tests](results/tables/gse195460_dkd_celltype_de.tsv) |
| S6 | [All cis-MR tests](results/tables/kidney_compartment_cismr.tsv), [drug annotations](results/tables/dkd_drug_repurposing.tsv) and [gene scores](results/tables/dkd_target_scorecard.tsv) |

## Fine-mapping files

| Track | Input | Regions with sets / tested | Credible sets |
|---|---|---:|---:|
| [Baseline](results/susie_single_eur_dkd/) | European clinical DKD | 4 / 44 | 4 |
| [A](results/susiex_trackA/) | European and East Asian clinical DKD | 4 / 44 | 4 |
| [B](results/susiex_trackB/) | European clinical DKD and sign-reversed East Asian serum creatinine | 26 / 44 | 32 |
| [B-UACR](results/susiex_trackB_uacr/) | UACR in diabetes and the same kidney function proxy | 8 / 8 | 11 |
| [C](results/susie_dm_egfr/) | eGFR in diabetes, single input | 30 / 44 | 36 |

Each of the 184 region runs has three tab-delimited files. The `.snp` files give variant positions and IDs, with posterior probabilities and log Bayes factors where signals were fitted. The `.cs` and `.summary` files give set membership and set-level statistics. For public distribution, those two file types omit cohort allele, frequency, effect size, standard error and association P-value columns. `NULL` denotes no reported credible set. The primary analysis tables and figure files are preserved.

## Interpretation

* The 44 regions were selected across multiple traits. A total of 37 were selected through quantitative kidney traits alone. Only three regions had sets in both the baseline and track A. None of those sets decreased in size. Tracks B and B-UACR change the phenotype as well as the ancestry.
* The single class II label for rs7955865 was assigned by a fallback when the conditional estimate was missing. Do not interpret it as evidence of T2D mediation.
* The 61 chromatin records include 45 peak overlaps and 16 flanking records. Peaks were taken from control samples. Expression tests pooled nuclei from five control and three diabetic nephropathy samples. In figure 3, the GP2 cells for CD_PC and Immune are untested and plotted as zero.
* The gene score combines partly dependent evidence. QTL matches use variant identifiers. They do not establish colocalization. Of 135 gene–compartment–outcome tests, 52 passed both filters, including 10 for clinical DKD. Drug annotations are exploratory.

## Data access and attribution

We want to acknowledge the participants and investigators of the FinnGen study ([Kurki et al.](https://doi.org/10.1038/s41586-022-05473-8)). We thank the contributors to the other source datasets. Access study inputs through the [original providers](docs/REPRODUCTION.md) under their respective terms. This repository excludes individual genotypes, raw matrices, full input GWAS files, third-party software binaries, local logs and the manuscript.

For reproducible citation, use the permanent link to the specific Git commit used for the paper.
