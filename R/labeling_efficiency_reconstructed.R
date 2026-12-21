# Reconstruction of the revision analysis. The original code was unavailable.
# The response to reviewers identifies the MaxQuant input and reports
# 97% in each plex. The filters and definition below are inferred.
# Run from the project directory using the variable-label search output.
folder <- file.path(Sys.getenv("OC_DATA_DIR", "data"), "tmt phos")
path <- file.path(folder, "labeling_efficiency.tsv")
if (!file.exists(path)) path <- file.path(folder, "modificationSpecificPeptides.txt")
tab <- read.delim(path, check.names = FALSE, quote = "", comment.char = "",
                  colClasses = "character")
stopifnot(all(c("Reverse", "Potential contaminant", "Phospho (STY)",
                "Mod_TMT10plex-Lys126C", "Mod_TMT10plex-Nter126C",
                "Experiment TMT1", "Experiment TMT2") %in% names(tab)))
count <- function(key) {
  v <- tab[[key]]
  v[is.na(v) | v == ""] <- "0"
  v <- as.numeric(v)
  stopifnot(!anyNA(v))
  v
}
keep <- !((tab$Reverse %in% "+") | (tab[["Potential contaminant"]] %in% "+"))
phosphorylated <- count("Phospho (STY)") > 0
tagged <- count("Mod_TMT10plex-Lys126C") > 0 | count("Mod_TMT10plex-Nter126C") > 0

# Each modification-specific peptide row contributes once per plex in which
# it was observed. This does not measure complete labeling of all amines.
result <- do.call(rbind, lapply(c("TMT1", "TMT2"), function(plex) {
  observed <- count(paste("Experiment", plex)) > 0
  denominator <- keep & observed & phosphorylated
  n <- sum(denominator)
  stopifnot(n > 0)
  k <- sum(denominator & tagged)
  data.frame(plex, tagged = k, phosphopeptides = n,
             percent = round(100 * k / n, 3))
}))
print(result, row.names = FALSE)
