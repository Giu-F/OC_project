# Prepare expression matrices for GenePattern ssGSEA.

library(data.table)
library(dplyr)
library(tidyr)
library(ggplot2)
root <- Sys.getenv("OC_DATA_DIR", "data")
out <- file.path("results", "ssGSEA-input")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
signature <- file.path(out, "mygs.gmx")
if (!file.exists(signature)) stop("Run the build-gmx chunk in OC_paper.qmd first.")
stopifnot(all(c("STEM_UP", "STEM_DN") %in% names(read.delim(signature, nrows = 0))))


# Yang et al. Set the random seed for reproducible QRILC imputation.
set.seed(2025)
yang_table <- function(path, reproduce_export = TRUE) {
  x <- as.data.frame(readxl::read_excel(path, sheet = "Raw Proteome Data", skip = 2,
    col_names = FALSE, col_types = c("text", "text", rep("numeric", 45)), na = "NA",
    .name_repair = "minimal"))
  times <- c("t0", "t05", "t1", "t6", "t12", "t24", "t36", "t48", "t72")
  names(x) <- c("UniprotID", "GeneID", paste(rep(times, each = 5),
                 c("R1", "R2", "R3", "R4", "Pooled"), sep = "_"))
  x[3:47] <- lapply(x[3:47], round, digits = 2)
  if (!reproduce_export) return(x)
  # Reproduce the 17 date-formatted entries in the original text export.
  labels <- c(Marc2 = "Mar-02", March5 = "Mar-05", March6 = "Mar-06", March7 = "Mar-07",
              Sept1 = "Sep-01", Sept2 = "Sep-02", Sept3 = "Sep-03", Sept6 = "Sep-06",
              Sept7 = "Sep-07", Sept8 = "Sep-08", Sept9 = "Sep-09", Sept10 = "Sep-10",
              Sept11 = "Sep-11")
  i <- x$GeneID %in% names(labels)
  x$GeneID[i] <- unname(labels[x$GeneID[i]])
  x
}
workbook <- file.path(root, "Mann", "1-s2.0-S2405471219301152-mmc3.xlsx")
data <- if (file.exists(workbook)) {
  yang_table(workbook, reproduce_export = TRUE)
} else {
  as.data.frame(fread(file.path(root, "Mann", "stem_mann.txt")))
}
data <- as.data.frame(data)

# Remove rows with only NA values -----------------------------------------------------
data <- data[rowSums(is.na(data[,3:47])) < ncol(data[,3:47]),]

# Check for duplicated in UniprotID and GeneID columns --------------------------------

sum(duplicated(data$UniprotID) == T)
sum(duplicated(data$GeneID) == T)

# Convert ids from mouse to human -----------------------------------------------------
library(homologene)
ids <- mouse2human(data$GeneID, db = homologene::homologeneData)

data <- left_join(data, ids[,1:2], by = c("GeneID" = "mouseGene"), relationship = "many-to-many")

# Keep only rows with a human GeneID ---------------------------------------------------
datah <- data[!is.na(data$humanGene),]

# Long format with reshape::melt ------------------------------------------------------
data.long <-
  reshape2::melt(
    data,
    id.vars = c("UniprotID", "GeneID", "humanGene"),
    variable.name = "Run",
    value.name = "Expression"
  )
data.long <- na.omit(data.long)

# Group by run and gene and average expression -----------------------------------------
data.long.grouped <- data.long %>%
  group_by(humanGene, Run) %>%
  summarise(Expression = mean(Expression))

# Boxplot of expression values ---------------------------------------------------------
p <- ggplot(data.long.grouped, aes(x = Run, y = Expression)) +
  geom_boxplot() +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))
ggsave("Yang_expression.pdf", p, path = "figures", width = 10, height = 5, create.dir = TRUE)

# Reshape to wide format ---------------------------------------------------------------
data.wide <- reshape2::dcast(data.long.grouped, humanGene ~ Run, value.var = "Expression")

# Keep only pooled samples -------------------------------------------------------------
data.pooled <- data.wide[,c(1, grep("Pooled", colnames(data.wide)))]

# Remove pooled samples from data wide -------------------------------------------------
data.wide <- data.wide[, -grep("Pooled", colnames(data.wide))]

# Remove rows with more than 30% of NA values ------------------------------------------
data.f <- data.wide[rowSums(is.na(data.wide[,2:37])) < 0.3 * ncol(data.wide[,2:37]),]
data.pooled.f <- data.pooled[rowSums(is.na(data.pooled[,2:10])) < 0.3 * ncol(data.pooled[,2:10]),]

# Median realignment -------------------------------------------------------------------

data.norm <- DAPAR::QuantileCentering(
  data.f[,2:37],
  conds = NULL,
  type = "overall",
  quantile = 0.5
)
data.norm <- as.data.frame(data.norm)
data.norm <- cbind("humanGene" = data.f$humanGene, data.norm)

data.pooled.norm <- DAPAR::QuantileCentering(
  data.pooled.f[,2:10],
  conds = NULL,
  type = "overall",
  quantile = 0.5
)
data.pooled.norm <- as.data.frame(data.pooled.norm)
data.pooled.norm <- cbind("humanGene" = data.pooled.f$humanGene, data.pooled.norm)

# Imputation with imputeLCMD ----------------------------------------------------------

data.imp <- imputeLCMD::impute.QRILC(data.norm[,-1])
data.imp <- data.imp[[1]]
data.imp <- cbind("humanGene" = data.f$humanGene, data.imp)

data.pooled.imp <- imputeLCMD::impute.QRILC(data.pooled.norm[,-1])
data.pooled.imp <- data.pooled.imp[[1]]
data.pooled.imp <- cbind("humanGene" = data.pooled.f$humanGene, data.pooled.imp)
write.table(data.imp, file.path(out, "Yang_norm_imp.txt"), sep = "\t", row.names = FALSE)
write.table(data.pooled.imp, file.path(out, "Yang_pooled_norm_imp.txt"), sep = "\t", row.names = FALSE)

# Chowdhury et al.
data <- fread(file.path(root, "Chowdhury", "FFPE_discovery_globalprotein_imputed.tsv"))
data <- as.data.frame(data)

annotation <- fread(file.path(root, "Chowdhury", "FFPE_clinical.txt"))
annotation <- as.data.frame(annotation)
annotation <- annotation[!is.na(annotation$`Patient ID`),]
colnames(annotation)[1] <- "Sample"

#check if HGNC symbol has duplicated values
table(duplicated(data$`HGNC symbol`))

#check if patient id has duplicated values
table(duplicated(annotation$`Patient ID`))

#which ones are duplicated
duplicated_patients <- annotation$`Patient ID`[duplicated(annotation$`Patient ID`)]

#long format using reshape2
data.long <-
  reshape2::melt(
    data[, -c(4:10)],
    id.vars = c("uniprot", "HGNC symbol", "HGNC name"),
    variable.name = "Sample",
    value.name = "Intensity"
  )
#add patient id

data.long <- data.long %>%
  left_join(annotation, by = "Sample")
length(unique(data.long$`Patient ID`))

#group by patient and take the mean
data.mean <- data.long %>%
  group_by(`Patient ID`, `HGNC symbol`) %>%
  summarise(Intensity = mean(Intensity))
#data.mean <- aggregate(Intensity ~ Patient + `HGNC symbol`, data = data.long, FUN = mean)

#reshape to wide format
data.wide <- reshape2::dcast(data.mean, `HGNC symbol` ~ `Patient ID`, value.var = "Intensity")
write.table(data.wide, file.path(out, "FFPE_discovery_globalprotein_imputed_mean-patient.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)
