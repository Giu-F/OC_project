# Ovarian cancer stem cell proteomics

Analysis code and Quarto report accompanying [Franciosa et al., *Quantitative Proteomics and Phosphoproteomics Analysis of Patient-Derived Ovarian Cancer Stem Cells*, Molecular & Cellular Proteomics (2025)](https://doi.org/10.1016/j.mcpro.2025.100965).

## Experimental overview

The study compares ten matched patient-derived, treatment-naive high-grade serous ovarian cancer (HGSOC) cultures grown as adherent bulk cells and as spheroids enriched for ovarian cancer stem cells (OCSCs). Label-free DIA proteomics and TMT-based phosphoproteomics characterize culture-associated molecular changes; independent published proteome datasets provide biological and clinical context. Positive log2 fold changes indicate higher abundance in OCSCs. The patient is the biological replicate, and technical DIA injections are averaged before statistical testing.

[OC_paper.qmd](OC_paper.qmd) follows the published figure order. It performs the proteome and phosphoproteome analysis from the Spectronaut and Perseus-expanded MaxQuant exports, including filtering, normalization, replicate averaging and patient-blocked limma models. The report requires the processed MS inputs and saved enrichment outputs listed below. The notebook includes statistical analyses, visualizations of saved external analysis outputs, and links to the experimental figures.

## Run the analysis report

Install R and Quarto. Open [OC_paper.Rproj](OC_paper.Rproj) in RStudio and run the following in the R console. The notebook was tested with R 4.6.0 and requires a limma version supporting `eBayes(legacy = TRUE)`.

```r
install.packages(c("BiocManager", "ggplot2", "ggrepel", "pheatmap",
                   "RColorBrewer", "knitr", "rmarkdown", "dplyr",
                   "tidyr", "ggbiplot", "eulerr", "khroma", "reshape2", "data.table"))
BiocManager::install(c("limma", "enrichplot"))
```

The repository includes four processed tables for the revision analyses. To render the complete notebook, add the other inputs listed below to `data/` and the saved enrichment outputs to `results/archived/`.

To keep inputs elsewhere, set `OC_DATA_DIR` in a local project `.Renviron` to their parent folder. Use forward slashes and restart RStudio after changing it.

```text
OC_DATA_DIR="D:/research/OC_paper/data"
```

Render the QMD in RStudio or run `quarto render OC_paper.qmd` in the project directory. Keep `OC_paper.html` beside `figures/` for the local PDF links. The report records package versions under Computing environment.

## Data access

Raw MS files are deposited in [PRIDE PXD061015](https://www.ebi.ac.uk/pride/archive/projects/PXD061015). The [article and supplements](https://pmc.ncbi.nlm.nih.gov/articles/PMC12142526/#associated-data) describe the study. The following tree lists the files read by the analysis and its supporting scripts. The external cohorts, clinical annotations and saved external analysis outputs are separate from the MS deposit.

```text
data/
  dia prot/
    20231223_113739_20231025_GF_OC_Prot_dDIA_Report.tsv
    20241118_135212_20231025_GF_OC_Prot_dDIA_Report.tsv
    20241123_090954_20231025_GF_OC_Prot_dDIA_Report_norm.tsv
    PDGFR_precursors_Report.tsv
    CD44_precursors_Report.tsv
    CD44_protein_Report.tsv
    proliferation.index.txt
    string-up.txt
    string-down.txt
    msigdb_7.5.1.tsv
  tmt phos/
    Log2_exp_Phospho(STY)Sites.txt
    evidence.txt
    kinase_table.csv
    labeling_efficiency.tsv
  Mann/
    stem_mann.txt
    mygs.gmx
    ssGSEA_Yang.txt
  Chowdhury/
    FFPE_discovery_globalprotein_imputed.tsv
    FFPE_clinical.txt
    mygs.gmx
    ssGSEA_mean-patient.txt
results/archived/
  GO_enrichment.txt
  OC_Prot_KEGG_enrichment.txt
  OC_Prot_React_enrichment.txt
  React_enrichment_clusters.txt
  gsea_C2_CGP.txt
  gsea_hallmark.txt
```

The first DIA report provides the log2 protein-group quantities; the second supplies additional protein annotations and identification counts. For TMT, use the expanded site and evidence tables from the same match-between-runs (MBR) search. The labeling-efficiency check requires a separate variable-label search. The six files in `results/archived/` contain saved enrichment results and must remain beside the notebook, even when a custom data root is used.

### External cohorts

[R/prepare_ssgsea.R](R/prepare_ssgsea.R) rebuilds the expression matrices from the original Mann and Chowdhury inputs and prepares the corresponding GMX signatures in `results/ssGSEA-input/`. This step is separate from rendering. QRILC imputation in the preparation script uses seed 2025. The notebook uses the saved GenePattern ssGSEA scores for downstream statistical analyses.

```r
install.packages(c("homologene", "imputeLCMD"))
BiocManager::install("DAPAR")
source("R/prepare_ssgsea.R")
```

### Gene sets

To prepare the membership table from the archived [msigdbr 7.5.1 package](https://cran.r-project.org/src/contrib/Archive/msigdbr/msigdbr_7.5.1.tar.gz), run this once if the TSV is missing.

```r
archive <- tempfile(fileext = ".tar.gz")
download.file("https://cran.r-project.org/src/contrib/Archive/msigdbr/msigdbr_7.5.1.tar.gz",
              archive, mode = "wb")
untar(archive, files = "msigdbr/R/sysdata.rda", exdir = tempdir())
load(file.path(tempdir(), "msigdbr/R/sysdata.rda"))
ids <- c("BOQUEST_STEM_CELL_UP", "BOQUEST_STEM_CELL_DN",
         "HALLMARK_OXIDATIVE_PHOSPHORYLATION", "HALLMARK_GLYCOLYSIS")
sets <- subset(msigdbr_genesets, gs_name %in% ids)
lookup <- merge(merge(sets, msigdbr_geneset_genes), msigdbr_genes)
write.table(unique(lookup[c("gs_name", "human_gene_symbol")]),
            file.path(Sys.getenv("OC_DATA_DIR", "data"), "dia prot",
                      "msigdb_7.5.1.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
```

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

The notebook uses the analysis and plotting procedures from the R scripts (`New_OC_Prot_SN18.R`, `New_OC Phos analysis_MBR.R`, `Yang_ssGSEA.R`, `FFPE_discovery_ssGSEA.R` and `PDGFR_precursors.R`). GSEA curves are calculated using the ranked protein list and gene-set memberships; permutation-derived statistics are taken from the saved GSEA results. The notebook also uses the saved ssGSEA, RoKAI and GO/pathway enrichment results. STRING networks and spectrum searches are performed externally.

## Revision analyses

The [PRIDE file inventory](https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD061015/files?pageSize=1000&page=0) was checked on 21 December 2026. The two CD44 reports are absent. The `modificationSpecificPeptides.txt` inside PRIDE's `txt.zip` comes from the main phosphosite search and lacks the variable lysine and N-terminal TMT columns. This repository includes the two original CD44 reports and the seven columns used for the labeling calculation.

### DIA protein normalization in Spectronaut

The [Spectronaut-normalized export](data/dia%20prot/20241123_090954_20231025_GF_OC_Prot_dDIA_Report_norm.tsv) is included here because it is absent from PXD061015. It is separate from the 2023 DIA report deposited in PRIDE. Run the notebook's `inputs` and `sn-normalization` chunks to reproduce the alternative fit using the included report. For the `sn-agreement` comparison, also run `process-dia` with the two main Spectronaut inputs.

The alternative fit averages the exported log2 intensities directly. Both models test the same 6,558 protein groups. The log2 fold changes correlate at Pearson r = 0.992. Spectronaut normalization yields 279 increases and 275 decreases, compared with 246 and 349 under median alignment. No significant call reverses direction.

### CD44 isoforms

The separate Spectronaut search included CD44 isoforms in the FASTA database. Its two exports contain one protein group and 22 precursor entries across 40 injections. The notebook plots the protein group, precursor counts, summed intensities and individual precursor profiles. Shared peptide signals cannot establish expression of specific isoforms.

To reproduce these four plots with the included files, run the **Inputs and conventions** setup chunk (`inputs`) and then the four `cd44-` chunks under **Revision analyses** in order. The other study inputs are unnecessary for this subset.

### TMT labeling efficiency

The [standalone R script](R/labeling_efficiency_reconstructed.R) estimates TMT labeling efficiency from the variable-label search using base R.

The included `data/tmt phos/labeling_efficiency.tsv` retains all 16,685 rows of the variable-label search in their original order. It contains the reverse and contaminant flags, phospho and two TMT modification counts, and two experiment columns. Peptide sequences are omitted. If this extract is absent, the script reads the full variable-label `modificationSpecificPeptides.txt` from the same directory. The original calculation was unavailable. The reconstruction below recovers the reported 97% in both plexes. Run it from the project root.

```r
source("R/labeling_efficiency_reconstructed.R")
```

Labeling efficiency is estimated per TMT plex: the script excludes reverse hits and potential contaminants, then counts each phosphorylated peptide row once per plex where it was observed. A row counts as labeled if it carries at least one TMT tag. This measure does not establish that every available amine was labeled.

| Plex | Rows with a TMT tag | Phosphopeptide rows | Percentage |
|---|---:|---:|---:|
| TMT1 | 11,243 | 11,650 | 96.506% |
| TMT2 | 11,071 | 11,409 | 97.037% |

## Analysis overview

The notebook computes paired culture-condition contrasts using limma with patient as a blocking factor. The DIA proteome is median-normalized, and the two technical injections per sample are averaged. The phosphoproteome is quantile-normalized after filtering for confidently localized site entries. Enrichment analyses, kinase activity estimates and external cohort scores are visualized using the saved analysis outputs.

| Dataset | Number of entries |
|---|---:|
| Protein groups | 6,780 |
| Phosphosite entries | 13,489 |
| Confidently localized phosphosite entries | 9,918 |

Render [OC_paper.qmd](OC_paper.qmd) locally to generate the HTML report with analytical methods, figure panels and numerical results.

## Data handling

Git includes the project sources, documentation and only the four revision tables described above. Keep all other inputs, clinical records, local configuration, plots and rendered reports private. Review `git status --short` before committing.
