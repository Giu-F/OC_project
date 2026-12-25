# Ovarian cancer stem cell proteomics

Analysis code and Quarto report accompanying [Franciosa et al., *Quantitative Proteomics and Phosphoproteomics Analysis of Patient-Derived Ovarian Cancer Stem Cells*, Molecular & Cellular Proteomics (2025)](https://doi.org/10.1016/j.mcpro.2025.100965).

## Experimental overview

The study compares ten matched patient-derived, treatment-naive high-grade serous ovarian cancer (HGSOC) cultures grown as adherent bulk cells and as spheroids enriched for ovarian cancer stem cells (OCSCs). Label-free DIA proteomics and TMT-based phosphoproteomics characterize culture-associated molecular changes; independent published proteome datasets provide biological and clinical context.

[OC_paper.qmd](OC_paper.qmd) follows the published figure order and contains the statistical analyses, functional enrichment analyses and visualizations. Positive log2 fold changes indicate higher abundance in OCSCs. The patient is the biological replicate, and technical DIA injections are averaged before statistical testing.

## Getting started

1. Download or clone this repository.
2. Install R and Quarto, and open [OC_paper.Rproj](OC_paper.Rproj) in RStudio.
3. Install the R packages listed below.
4. Download and prepare the [input data](#input-data).
5. Generate the [ssGSEA scores](#external-cohort-analysis).
6. [Render the Quarto report](#render-the-report).

### R packages

The notebook was tested with R 4.6.0 and requires a version of limma that supports `eBayes(legacy = TRUE)`.

```r
install.packages(c("BiocManager", "ggplot2", "ggrepel", "pheatmap",
                   "RColorBrewer", "knitr", "rmarkdown", "dplyr",
                   "tidyr", "ggbiplot", "eulerr", "khroma", "reshape2", "data.table"))
BiocManager::install(c("limma", "enrichplot", "clusterProfiler", "topGO",
                       "org.Hs.eg.db", "ReactomePA"))
```

Internet access is required for the initial MSigDB download and for KEGG enrichment.

## Input data

Place the input files in the following folders inside the project directory. The four files marked **included** are supplied with the repository for the additional analyses. The ssGSEA score tables are generated as described in the [external cohort analysis](#external-cohort-analysis) section.

```text
data/
├── dia prot/
│   ├── 20231223_113739_20231025_GF_OC_Prot_dDIA_Report.tsv
│   ├── 20241118_135212_20231025_GF_OC_Prot_dDIA_Report.tsv
│   ├── PDGFR_precursors_Report.tsv
│   ├── proliferation.index.txt
│   ├── string-up.txt
│   ├── string-down.txt
│   ├── 20241123_090954_20231025_GF_OC_Prot_dDIA_Report_norm.tsv  (included)
│   ├── CD44_protein_Report.tsv                                   (included)
│   └── CD44_precursors_Report.tsv                                (included)
├── tmt phos/
│   ├── Log2_exp_Phospho(STY)Sites.txt
│   ├── evidence.txt
│   ├── kinase_table.csv
│   └── labeling_efficiency.tsv                                   (included)
├── Mann/
│   ├── 1-s2.0-S2405471219301152-mmc3.xlsx
│   └── ssGSEA_Yang.txt
└── Chowdhury/
    ├── FFPE_discovery_globalprotein_imputed.tsv
    ├── FFPE_clinical.txt
    └── ssGSEA_mean-patient.txt
```

The sections below explain where to obtain each file and whether any preparation is required.

### Proteome and phosphoproteome data

The raw mass spectrometry data and accompanying search results are available through [PRIDE PXD061015](https://www.ebi.ac.uk/pride/archive/projects/PXD061015). The deposit contains the December 2023 DIA report, Spectronaut experiment (.sne), MaxQuant output (txt.zip), FASTA files and raw spectra. The workflow begins with processed Spectronaut and MaxQuant/Perseus tables; it does not reprocess the raw spectra.

| File | Preparation |
|---|---|
| `20231223_113739_20231025_GF_OC_Prot_dDIA_Report.tsv` | Download the DIA report containing log2 protein-group quantities for the 40 LC–MS injections. |
| `20241118_135212_20231025_GF_OC_Prot_dDIA_Report.tsv` | Additional Spectronaut report from the same experiment. It provides protein-group, gene, protein description, protein name and FASTA file annotations, plus experiment-wide counts of stripped sequences, modified sequences and precursors. |
| `PDGFR_precursors_Report.tsv` | Spectronaut precursor report used for Figure S14C, containing precursor identifiers, protein/gene annotations, q values and quantities for the 40 injections. The report used for this panel must contain only PDGFRB precursors, as the QMD sums the precursor quantities across all rows. |
| `Log2_exp_Phospho(STY)Sites.txt` | MaxQuant phosphosite table with site multiplicities expanded in Perseus and reporter-ion intensities log2-transformed. |
| `evidence.txt` | Evidence table from the same MaxQuant match-between-runs (MBR) search used to generate the phosphosite table. |

Save the DIA reports in `data/dia prot/` and the phosphoproteome tables in `data/tmt phos/`. The QMD uses the original export column order, so preserve the headers and column layout when preparing these files.

### Supplementary tables from this publication

The following small reference tables can be obtained from the [article supplements](https://pmc.ncbi.nlm.nih.gov/articles/PMC12142526/#associated-data).

| Supplementary table | Preparation | Output file |
|---|---|---|
| [Table 6 – RoKAI](https://ars.els-cdn.com/content/image/1-s2.0-S1535947625000635-mmc6.xlsx) | Export the `kinase_table` worksheet as CSV, preserving the header and all 244 rows. | `data/tmt phos/kinase_table.csv` |
| [Table 9 – STRING networks](https://ars.els-cdn.com/content/image/1-s2.0-S1535947625000635-mmc9.xlsx) | Export the `string-up` and `string-down` worksheets as separate tab-delimited text files. Rename the column header from `Gene name` to `id`. | `data/dia prot/string-up.txt` and `data/dia prot/string-down.txt` |

The [RoKAI](https://rokai.io/) table contains kinase activity estimates for Figure 5D. The STRING lists contain the published gene sets for Figures 3B and 3C (42 and 65 genes, respectively).

### Yang et al. dataset

Download [Supplementary Table S2 (XLSX)](https://ars.els-cdn.com/content/image/1-s2.0-S2405471219301152-mmc3.xlsx) from [Yang et al., *Cell Systems*](https://www.sciencedirect.com/science/article/pii/S2405471219301152#app2) and place the original workbook in `data/Mann/`.

The preparation script reads the **Raw Proteome Data** worksheet and processes the proteomic time course for ssGSEA (Figure 3A and Figure S5). Alternatively, the same worksheet can be supplied as a tab-delimited export named `stem_mann.txt` in the same folder, using the expected input format.

### Chowdhury et al. dataset

Download the [processed data archive (ZIP)](https://www.dropbox.com/s/7zul3j1vyrxo40c/processed_data.zip?dl=1) and [Supplementary Table S1 (XLSX)](https://ars.els-cdn.com/content/image/1-s2.0-S0092867423007377-mmc1.xlsx) from [Chowdhury et al., *Cell*](https://pmc.ncbi.nlm.nih.gov/articles/PMC10414761/).

1. Extract `processed_data/FFPE_discovery_globalprotein_imputed.tsv` from the ZIP archive.
2. Export the entire `FFPE_Discovery_clinical` worksheet of Supplementary Table S1 as a tab-delimited file named `FFPE_clinical.txt`. Retain the column headers and literal `NA` values.
3. Place both files in `data/Chowdhury/`.

These tables provide the protein abundances and clinical annotations for Figures 4 and S12. The discovery cohort is also available through [PDC000360](https://proteomic.datacommons.cancer.gov/pdc/study/PDC000360).

### Proliferation signature

Download [Supplementary Table S3 (XLSX)](https://journals.plos.org/ploscompbiol/article/file?type=supplementary&id=info:doi/10.1371/journal.pcbi.1010604.s008) from [Locard-Paulet et al.](https://doi.org/10.1371/journal.pcbi.1010604).

In the `Supplementary Table S3` worksheet, select rows with `Signature gene` equal to `TRUE`. Save the `Uniprot` column, including its header and 157 accessions, as `data/dia prot/proliferation.index.txt`. The QMD uses this list to calculate the proliferation index for Figure S6.

## External cohort analysis

The external datasets are used to examine the OCSC-associated protein signature during the transition from naive to primed pluripotency (Yang et al.) and in chemotherapy-refractory versus sensitive ovarian tumors (Chowdhury et al.). The ssGSEA calculations are performed in GenePattern; the QMD analyzes the resulting scores.

### 1. Generate the gene sets

Open `OC_paper.qmd` in RStudio and run the chunks `inputs`, `process-dia`, `presence-absence` and `build-gmx`, in that order. This generates `results/ssGSEA-input/mygs.gmx`.

The GMX file contains two gene sets, `STEM_UP` and `STEM_DN`, based on differentially abundant proteins and proteins detected exclusively in either culture condition. The published gene sets are also listed in Supplementary Table 8 of the article.

### 2. Prepare the expression matrices

Install the additional R packages and run [R/prepare_ssgsea.R](R/prepare_ssgsea.R) from the project directory:

```r
install.packages(c("homologene", "imputeLCMD", "readxl"))
BiocManager::install("DAPAR")
source("R/prepare_ssgsea.R")
```

The script generates the following tables in `results/ssGSEA-input/`:

| Dataset | File |
|---|---|
| Yang et al., mouse-to-human homolog mapping, normalization and QRILC imputation (seed 2025); pooled samples excluded | `Yang_norm_imp.txt` |
| Chowdhury et al., repeated measurements averaged by patient | `FFPE_discovery_globalprotein_imputed_mean-patient.txt` |

Convert each processed expression matrix to GCT format for GenePattern, with gene symbols identifying rows and sample IDs identifying columns.

### 3. Calculate ssGSEA scores

Run [GenePattern ssGSEAProjection](https://www.genepattern.org/modules/docs/ssGSEAProjection/6/) separately for each expression matrix, using the same `mygs.gmx` file. Select the `combine.add` option to retain both directional scores and their difference, `STEM = STEM_UP − STEM_DN`.

Export each score matrix as tab-delimited text with sample IDs as column headers and gene-set names as row identifiers. Remove the GCT metadata lines and description column. The required rows are `STEM_UP` and `STEM_DN`; the QMD calculates the combined `STEM` score if it is not supplied.

Save the outputs as:

- `data/Mann/ssGSEA_Yang.txt`
- `data/Chowdhury/ssGSEA_mean-patient.txt`

Both files are required to render the full report.

**Optional preprocessing setting for Yang et al.** The default settings reproduce the original text-export preprocessing (including rounded log2 intensities and Excel-converted gene labels). To preserve the original gene symbols, set `reproduce_export = FALSE` in `yang_table()` and regenerate the Yang ssGSEA scores.

## Render the report

Once all required data and ssGSEA scores are in place, open [OC_paper.qmd](OC_paper.qmd) in RStudio and click **Render**. Alternatively, run the following command from the project directory:

```bash
quarto render OC_paper.qmd
```

The workflow generates:

- `OC_paper.html`: the analysis report, including code, figures and numerical results.
- `figures/`: individual figures in vector PDF format.
- `results/`: processed quantitative data, statistical results, gene sets and enrichment tables.

Package versions are recorded at the end of the report. The HTML embeds the rendered figures; keep it in the project directory if you wish to use its links to local PDFs.

### Generated result tables

The QMD calculates the enrichment analyses directly. The published GO, KEGG, Reactome and GSEA output tables do not need to be downloaded separately.

| Output | Location under `results/` |
|---|---|
| Cleaned, normalized and fitted proteome/phosphoproteome tables | Files beginning with `OC_Prot_` or `OC_Phos_` |
| Proteins detected exclusively in one condition | `only.in.one.group.txt` |
| GSEA for the Hallmark and C2 CGP collections | `gsea_hallmark.txt`, `gsea_C2_CGP.txt` |
| GO, KEGG and Reactome enrichment | `GO_enrichment.txt`, `OC_Prot_KEGG_enrichment.txt`, `OC_Prot_React_enrichment.txt` |
| STRING input and annotated network tables for Cytoscape | GO term gene lists and `STRING_*_with_data.txt` |
| Protein clusters and their functional enrichment (Figure S11) | `clusters.txt` and `*_enrichment_clusters.txt` |

GSEA uses the full Hallmark and C2 CGP collections from [MSigDB 7.5.1](https://cran.r-project.org/src/contrib/Archive/msigdbr/msigdbr_7.5.1.tar.gz), downloaded automatically on first use. Updated pathway annotations and enrichment estimates may change individual terms and p values relative to the published results.

### Optional: store input data outside the repository

The default data directory is `data/` within the project. If the data are stored elsewhere, create a file named `.Renviron` in the project directory containing the path to the folder that holds `dia prot/`, `tmt phos/`, `Mann/` and `Chowdhury/`. For example:

```text
OC_DATA_DIR="D:/research/OC_paper/data"
```

Use forward slashes in the path and restart RStudio after changing this setting.

### Optional: published figure PDFs

Individual published figures or external analysis PDFs may be placed in `figures/originals/`. The report links to these files when present; they are not required to run the analysis. The recognized filenames include `Figure1.pdf` through `Figure6.pdf`, `Supplementary-figure-1.pdf` through `Supplementary-figure-14.pdf`, and the GSEA and STRING exports.

## Figure guide

| Published figure | Analyses generated by the QMD | Other panels available in the article |
|---|---|---|
| 1 | C: identification counts; E: Boquest GSEA | A–B: microscopy and workflow; D: qPCR |
| 2 | A: PCA; B: volcano plot; C: paired changes; E: condition-specific abundance | D: immunoblots |
| 3 | A: Yang time course and ANOVA; B–C: STRING input gene counts and quantitative annotations | B–C: STRING networks |
| 4 | Patient-level comparison of ssGSEA scores by chemotherapy response | — |
| 5 | A: volcano plot; B: PDGFR changes; D: kinase activity plot from RoKAI results | C: immunoblots |
| 6 | — | Sphere formation assays |
| S1–S6 | S1: coverage and overlap; S3: markers; S5: time courses; S6: proliferation | S2: immunofluorescence; S4: survival analyses |
| S7–S11 | S7–S8: enrichment; S10: Hallmark GSEA; S11: heatmaps and Reactome enrichment | S9: EMT GSEA and qPCR |
| S12–S14 | S12: sample-source analysis; S13: PCA before and after protein correction; S14: PDGFRA/PDGFRB protein intensities, PDGFRB precursor sum and corrected receptor phosphorylation | — |

The QMD performs ranked GSEA and pathway enrichment. Spectrum searches, GenePattern ssGSEA, RoKAI kinase activity inference and STRING network analysis are performed externally.

## Additional analyses

The following analyses use four processed input tables included in the repository. They are also part of the full Quarto report and can be run separately as described below.

### DIA protein normalization in Spectronaut

Input: [20241123_090954_20231025_GF_OC_Prot_dDIA_Report_norm.tsv](data/dia%20prot/20241123_090954_20231025_GF_OC_Prot_dDIA_Report_norm.tsv).

The alternative analysis averages the Spectronaut-normalized log2 intensities directly and compares this approach with the median alignment used in the main analysis.

Run the `inputs` and `sn-normalization` chunks for the alternative fit. To compare it with median alignment, also run `process-dia` before `sn-agreement`.

Both fits test 6,558 protein groups. Their log2 fold changes correlate at Pearson r = 0.992. Spectronaut normalization yields 279 increases and 275 decreases, compared with 246 and 349 under median alignment. No protein is classified as significantly regulated in opposite directions by the two methods.

### CD44 isoforms

Inputs:

- [CD44_protein_Report.tsv](data/dia%20prot/CD44_protein_Report.tsv)
- [CD44_precursors_Report.tsv](data/dia%20prot/CD44_precursors_Report.tsv)

These reports were obtained from a separate Spectronaut search against a FASTA database containing CD44 isoforms. They contain one protein group and 22 precursor entries across 40 injections.

The QMD visualizes protein-group abundance, the number of detected precursors, summed precursor intensities and individual precursor profiles. Shared peptide signals cannot establish expression of specific isoforms.

To run this analysis independently, execute the `inputs` chunk and then the four CD44 chunks (`cd44-protein`, `cd44-counts`, `cd44-sum` and `cd44-precursors`) in order.

### TMT labeling efficiency

Input: [labeling_efficiency.tsv](data/tmt%20phos/labeling_efficiency.tsv), containing the seven required columns from the variable-label MaxQuant search (16,685 entries).

Run the [labeling efficiency script](R/labeling_efficiency_reconstructed.R) from the project directory:

```r
source("R/labeling_efficiency_reconstructed.R")
```

Alternatively, the script can use the full `modificationSpecificPeptides.txt` table from the variable-label search in `data/tmt phos/`. The main phosphosite search in PRIDE used different modifications and does not contain the columns needed for this calculation.

Labeling efficiency is calculated separately for each TMT plex as the percentage of observed phosphopeptide entries carrying at least one TMT label, after excluding reverse hits and potential contaminants. This measure describes labeling at the phosphopeptide-entry level, not the fraction of all available amines that were labeled.

| Plex | Rows with a TMT tag | Phosphopeptide rows | Percentage |
|---|---:|---:|---:|
| TMT1 | 11,243 | 11,650 | 96.506% |
| TMT2 | 11,071 | 11,409 | 97.037% |
