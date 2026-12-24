# Ovarian cancer stem cell proteomics

Analysis code and Quarto report accompanying [Franciosa et al., *Quantitative Proteomics and Phosphoproteomics Analysis of Patient-Derived Ovarian Cancer Stem Cells*, Molecular & Cellular Proteomics (2025)](https://doi.org/10.1016/j.mcpro.2025.100965).

## Experimental overview

The study compares ten matched patient-derived, treatment-naive high-grade serous ovarian cancer (HGSOC) cultures grown as adherent bulk cells and as spheroids enriched for ovarian cancer stem cells (OCSCs). Label-free DIA proteomics and TMT-based phosphoproteomics characterize culture-associated molecular changes; independent published proteome datasets provide biological and clinical context. Positive log2 fold changes indicate higher abundance in OCSCs. The patient is the biological replicate, and technical DIA injections are averaged before statistical testing.

[OC_paper.qmd](OC_paper.qmd) follows the published figure order. It performs the proteome and phosphoproteome analysis from the Spectronaut and Perseus-expanded MaxQuant exports, including filtering, normalization, replicate averaging and patient-blocked limma models. The notebook calculates enrichment from the measured proteome, analyzes external cohort scores and links to the experimental figures.

## Run the analysis report

Install R and Quarto. Open [OC_paper.Rproj](OC_paper.Rproj) in RStudio and run the following in the R console. The notebook was tested with R 4.6.0 and requires a limma version supporting `eBayes(legacy = TRUE)`.

```r
install.packages(c("BiocManager", "ggplot2", "ggrepel", "pheatmap",
                   "RColorBrewer", "knitr", "rmarkdown", "dplyr",
                   "tidyr", "ggbiplot", "eulerr", "khroma", "reshape2", "data.table"))
BiocManager::install(c("limma", "enrichplot", "clusterProfiler", "topGO", "org.Hs.eg.db", "ReactomePA"))
```

The repository includes four processed tables for the revision analyses. To render the complete notebook, prepare the [local inputs](#local-inputs) and [external cohort scores](#external-cohort-scores) below.

To keep inputs elsewhere, set `OC_DATA_DIR` in a local project `.Renviron` to their parent folder. Use forward slashes and restart RStudio after changing it.

```text
OC_DATA_DIR="D:/research/OC_paper/data"
```

Render the QMD in RStudio or run `quarto render OC_paper.qmd` in the project directory. Keep `OC_paper.html` beside `figures/` for the local PDF links. The report records package versions under Computing environment.

## Data access

### Published datasets

| Study and panels | Where to download | What to use |
|---|---|---|
| Franciosa et al. (Figures 1–5 and supplements) | [PRIDE PXD061015](https://www.ebi.ac.uk/pride/archive/projects/PXD061015) and [article supplements](https://pmc.ncbi.nlm.nih.gov/articles/PMC12142526/#associated-data) | The deposit contains the December 2023 DIA report, Spectronaut experiment (.sne), MaxQuant output (txt.zip), FASTA files and raw spectra. |
| Yang et al. (Figure 3A, S5) | [Table S2, temporal proteomic data (XLSX)](https://ars.els-cdn.com/content/image/1-s2.0-S2405471219301152-mmc3.xlsx) in [Yang et al., Cell Systems](https://www.sciencedirect.com/science/article/pii/S2405471219301152#app2) | Use the **Raw Proteome Data** sheet with four replicates and one pooled sample per time point. See the export instructions below. |
| Chowdhury et al. (Figure 4, S12) | [Processed tables (ZIP)](https://www.dropbox.com/s/7zul3j1vyrxo40c/processed_data.zip?dl=1) and [Table S1 (XLSX)](https://ars.els-cdn.com/content/image/1-s2.0-S0092867423007377-mmc1.xlsx) from [Chowdhury et al., Cell](https://pmc.ncbi.nlm.nih.gov/articles/PMC10414761/) | Extract `processed_data/FFPE_discovery_globalprotein_imputed.tsv` from the ZIP. Export the entire `FFPE_Discovery_clinical` sheet of Table S1 as tab-separated `FFPE_clinical.txt` with its header and literal `NA` values. Put both files in `data/Chowdhury/`. The discovery cohort is also registered as [PDC000360](https://proteomic.datacommons.cancer.gov/pdc/study/PDC000360). |
| Proliferation signature (S6) | [Table S3 (XLSX)](https://journals.plos.org/ploscompbiol/article/file?type=supplementary&id=info:doi/10.1371/journal.pcbi.1010604.s008) from [Locard-Paulet et al.](https://doi.org/10.1371/journal.pcbi.1010604) | In the `Supplementary Table S3` sheet, filter `Signature gene` to `TRUE`. Save only the `Uniprot` column, including its header and 157 accessions, as `data/dia prot/proliferation.index.txt`. |

Place the unchanged Yang workbook in `data/Mann/`. The preparation script reads the second sheet, assigns the nine time points and rounds log2 quantities to two decimal places. For replication it preserves the original text export’s date formatting of 17 rows (13 distinct mouse gene symbols in the Marc, March and Sept families). These labels do not map as gene symbols. To use the original symbols for a sensitivity analysis, set `reproduce_export = FALSE` in the call to `yang_table()` and rerun GenePattern. The existing `stem_mann.txt` export can also be used in place of the workbook.

### Local inputs

The paths below are relative to `data/` or `OC_DATA_DIR`. The four revision inputs are included in this repository and are described under [Revision analyses](#revision-analyses). The remaining files stay local. Some require processing in the original software before rendering.

| Folder | File | Origin and use |
|---|---|---|
| `dia prot/` | `20231223_113739_20231025_GF_OC_Prot_dDIA_Report.tsv` | DIA log2 protein-group quantities from PXD061015. |
| `dia prot/` | `20241118_135212_20231025_GF_OC_Prot_dDIA_Report.tsv` | Companion Spectronaut export of the same experiment. Include protein group, gene, description, protein name, FASTA file and experiment-wide stripped sequence, modified sequence and precursor counts. |
| `dia prot/` | `PDGFR_precursors_Report.tsv` | Spectronaut precursor export for PDGFRA and PDGFRB with gene, UniProt ID, precursor ID, q values and quantities for the 40 runs (S14). |
| `dia prot/` | `proliferation.index.txt` | Published accession list for S6. The QMD computes the sample indices. |
| `dia prot/` | `string-up.txt`, `string-down.txt` | Download [Supplementary Table 9](https://ars.els-cdn.com/content/image/1-s2.0-S1535947625000635-mmc9.xlsx). Export the `string-up` and `string-down` sheets separately as tab-delimited text, renaming the single column from `Gene name` to `id`. These are the published STRING lists for Figures 3B and 3C (42 and 65 genes). |
| `tmt phos/` | `evidence.txt`, `Log2_exp_Phospho(STY)Sites.txt` | Use evidence and phosphosites from the same MaxQuant MBR search. Expand site multiplicities in Perseus and log2-transform reporter intensities for the second file. |
| `tmt phos/` | `kinase_table.csv` | Download [Supplementary Table 6](https://ars.els-cdn.com/content/image/1-s2.0-S1535947625000635-mmc6.xlsx). Export the `kinase_table` sheet as comma-separated CSV, retaining the header and all 244 rows of [RoKAI](https://rokai.io/) results for Figure 5D. |
| `Mann/` | `1-s2.0-S2405471219301152-mmc3.xlsx` | Yang Table S2, used only by the preparation script. |
| `Chowdhury/` | `FFPE_discovery_globalprotein_imputed.tsv`, `FFPE_clinical.txt` | Chowdhury processed protein and clinical tables. |
| `Mann/`, `Chowdhury/` | `ssGSEA_Yang.txt`, `ssGSEA_mean-patient.txt`, respectively | GenePattern outputs from the steps below. |

### External cohort scores

1. Run the QMD chunks `inputs`, `process-dia`, `presence-absence` and `build-gmx` in order. The last chunk writes `results/ssGSEA-input/mygs.gmx` for both cohorts. Each signature combines differentially abundant proteins with proteins detected exclusively in the corresponding condition.
2. Run [R/prepare_ssgsea.R](R/prepare_ssgsea.R) from the project root to prepare the expression matrices. The Yang workflow uses QRILC imputation with seed 2025.

```r
install.packages(c("homologene", "imputeLCMD", "readxl"))
BiocManager::install("DAPAR")
source("R/prepare_ssgsea.R")
```

3. Use the non-pooled `Yang_norm_imp.txt` and the patient-averaged `FFPE_discovery_globalprotein_imputed_mean-patient.txt` in `results/ssGSEA-input/`. Convert each to GCT with gene symbols as row names. Run [GenePattern ssGSEAProjection](https://www.genepattern.org/modules/docs/ssGSEAProjection/6/) separately for each matrix with the shared GMX file and `combine.add`. The module pairs `STEM_UP` and `STEM_DN` by suffix and adds the per-sample difference `STEM = STEM_UP − STEM_DN` for Figure S5A. The GMX contains only the two directional sets.
4. Save the score matrices at the two paths above, tab-delimited with the sample IDs across columns and `STEM`, `STEM_UP` and `STEM_DN` as row names. Omit GCT metadata lines and the description column. The QMD checks the combined score against the two directional scores within export rounding and computes it if the `STEM` row is absent. Render the complete QMD.

### Tables generated by the notebook

The QMD writes tables to `results/`. No precomputed GO, KEGG, Reactome or ranked GSEA tables are required.

- The DIA and TMT processing chunks export cleaned, normalized and fitted tables with the prefixes `OC_Prot_` and `OC_Phos_`. The presence/absence analysis writes `only.in.one.group.txt`.
- Figures 1E and S10 use the complete Hallmark and C2 CGP collections from [msigdbr 7.5.1](https://cran.r-project.org/src/contrib/Archive/msigdbr/msigdbr_7.5.1.tar.gz). The QMD caches the package archive on first use and writes `gsea_hallmark.txt` and `gsea_C2_CGP.txt`.
- Figures S7–S8 use `GO_enrichment.txt`, `OC_Prot_KEGG_enrichment.txt` and `OC_Prot_React_enrichment.txt`. The QMD also writes current GO term lists and annotates the published STRING lists for Cytoscape. The current cellular component export uses GO:0031012, the [replacement for GO:0062023](https://amigo.geneontology.org/amigo/term/GO:0062023). The published networks use Supplementary Table 9.
- Figure S11 uses `clusters.txt` and the corresponding `*_enrichment_clusters.txt` tables. Cluster membership comes from the S11B row dendrogram.

Internet access is needed for KEGG and the initial MSigDB download. Updated annotations and permutation estimates can change individual terms and p values relative to the paper.


Store optional reference PDFs in `figures/originals/`, including `Figure1.pdf` through `Figure6.pdf`, `Supplementary-figure-1.pdf` through `Supplementary-figure-14.pdf`, and the GSEA and STRING exports. The notebook links to them without modifying them.

## Figure guide

The table summarizes the computational analyses and associated experimental or external figures.

| Figure | Analyses included in the notebook | Additional published panels |
|---|---|---|
| 1 | C identification counts, E Boquest running enrichment curves | A–B microscopy and workflow, D qPCR |
| 2 | A PCA, B volcano, C paired changes, E condition-specific abundance | D immunoblots |
| 3 | A Yang time course and ANOVA, B–C input gene counts | B–C STRING networks |
| 4 | Patient-level response comparison from ssGSEA scores | Original layout |
| 5 | A volcano, B PDGFR changes, D kinase plot from RoKAI results | C immunoblots |
| 6 | None | Sphere formation assays |
| S1–S6 | S1 coverage and overlap, S3 markers, S5 time courses, S6 proliferation | S2 and S4, original layouts |
| S7–S11 | S7–S8 enrichment plots, S10 Hallmark curves, S11 full and selected heatmaps and Reactome plots | S9A EMT GSEA and S9B qPCR; original curated annotations |
| S12–S14 | Source comparisons, PCA with and without protein correction, PDGFRA and PDGFRB intensities, precursor sum and corrected receptor heatmap | Original layouts |

The QMD calculates GSEA curves and permutation statistics from ranked proteins. Spectrum searches, GenePattern ssGSEA, RoKAI and STRING network analysis run externally.

## Revision analyses

The repository includes four input tables for the analyses below. Each section describes how to run the analysis independently.

### DIA protein normalization in Spectronaut

The [Spectronaut-normalized export](data/dia%20prot/20241123_090954_20231025_GF_OC_Prot_dDIA_Report_norm.tsv) contains the log2 intensities used for this sensitivity analysis. Run the `inputs` and `sn-normalization` chunks to reproduce the alternative fit. To compare it with median alignment, also run `process-dia` before `sn-agreement`.

The alternative fit averages the exported log2 intensities directly. Both models test the same 6,558 protein groups. The log2 fold changes correlate at Pearson r = 0.992. Spectronaut normalization yields 279 increases and 275 decreases, compared with 246 and 349 under median alignment. No significant call reverses direction.

### CD44 isoforms

The separate Spectronaut search included CD44 isoforms in the FASTA database. Its two exports contain one protein group and 22 precursor entries across 40 injections. The notebook plots the protein group, precursor counts, summed intensities and individual precursor profiles. Shared peptide signals cannot establish expression of specific isoforms.

To reproduce these four plots with the included files, run the **Inputs and conventions** setup chunk (`inputs`) and then the four `cd44-` chunks under **Revision analyses** in order. The other study inputs are unnecessary for this subset.

### TMT labeling efficiency

The [standalone R script](R/labeling_efficiency_reconstructed.R) estimates TMT labeling efficiency from the variable-label search using base R.

The included `data/tmt phos/labeling_efficiency.tsv` contains the seven columns required for this calculation across 16,685 entries. The script can also read the full `modificationSpecificPeptides.txt` from the variable-label search. The main phosphosite search in PRIDE uses different modifications and lacks the required TMT columns. Run the script from the project root.

```r
source("R/labeling_efficiency_reconstructed.R")
```

This estimate uses a reconstructed counting rule. Within each plex, the script excludes reverse hits and potential contaminants and counts each observed phosphopeptide entry once. An entry counts as labeled if it carries at least one TMT tag. The percentage describes peptide entries with a label, not the fraction of all available amines labeled.

| Plex | Rows with a TMT tag | Phosphopeptide rows | Percentage |
|---|---:|---:|---:|
| TMT1 | 11,243 | 11,650 | 96.506% |
| TMT2 | 11,071 | 11,409 | 97.037% |

## Analysis overview

The notebook computes paired culture-condition contrasts using limma with patient as a blocking factor. The DIA proteome is median-normalized, and the two technical injections per sample are averaged. The phosphoproteome is quantile-normalized after filtering for confidently localized site entries. The notebook computes enrichment from the DIA results and plots externally calculated kinase activities and cohort scores.

| Dataset | Number of entries |
|---|---:|
| Protein groups | 6,780 |
| Phosphosite entries | 13,489 |
| Confidently localized phosphosite entries | 9,918 |

Render [OC_paper.qmd](OC_paper.qmd) locally to generate the HTML report with analytical methods, figure panels and numerical results.
