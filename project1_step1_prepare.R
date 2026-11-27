# ============================================================
# Project 1, Step 1: Prepare expression data + TP53 labels
# Input : hnsc_tp53_cohort.csv (from Step 0)
# Output: p1_data.rds  (expression matrix + labels, ready for ML)
# Run section by section and read each output.
# ============================================================

for (p in c("dplyr", "data.table")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(dplyr)
library(data.table)

# ---- 1. Download the full study from cBioPortal (once, ~few hundred MB) ----
# If the download fails, open this link in your browser instead,
# save the file in your working folder, and continue from section 2:
# https://cbioportal-datahub.s3.amazonaws.com/hnsc_tcga_pan_can_atlas_2018.tar.gz
study   <- "hnsc_tcga_pan_can_atlas_2018"
tarfile <- paste0(study, ".tar.gz")

if (!file.exists(tarfile)) {
  options(timeout = 3600)
  download.file(paste0("https://cbioportal-datahub.s3.amazonaws.com/", tarfile),
                destfile = tarfile, mode = "wb")
}
if (!dir.exists(study)) untar(tarfile)

# ---- 2. Find and read the RNA-seq expression file ----
# We want the normalised RSEM values, NOT the z-score files.
expr_files <- list.files(study, pattern = "mrna_seq_v2_rsem\\.txt$",
                         full.names = TRUE, recursive = TRUE)
print(expr_files)   # should show exactly one file
expr_raw <- fread(expr_files[1])
dim(expr_raw)       # rows = genes, columns = 2 ID columns + samples
expr_raw[1:5, 1:5]

# ---- 3. Clean gene names ----
# Drop genes with no symbol; if a symbol appears twice, keep the
# copy with the highest average expression.
expr_raw <- expr_raw[!is.na(Hugo_Symbol) & Hugo_Symbol != ""]
sample_cols <- setdiff(names(expr_raw), c("Hugo_Symbol", "Entrez_Gene_Id"))
expr_raw[, avg := rowMeans(.SD, na.rm = TRUE), .SDcols = sample_cols]
setorder(expr_raw, Hugo_Symbol, -avg)
expr_raw <- expr_raw[!duplicated(Hugo_Symbol)]

expr <- as.matrix(expr_raw[, ..sample_cols])
rownames(expr) <- expr_raw$Hugo_Symbol

# ---- 4. Log-transform ----
# RNA-seq values are hugely skewed; log2(x + 1) makes them usable.
expr[is.na(expr)] <- 0
expr[expr < 0]    <- 0
expr <- log2(expr + 1)

# ---- 5. Load the cohort and define the labels ----
cohort <- read.csv("hnsc_tp53_cohort.csv")

p1 <- cohort %>%
  filter(hpv == "HPV-") %>%                       # HPV-negative only
  filter(sampleId %in% colnames(expr)) %>%        # must have expression data
  mutate(label = ifelse(tp53_group == "wild_type", "WT", "mutant"))

table(p1$label)    # expect roughly 340 mutant vs 74 WT

expr <- expr[, p1$sampleId]                       # same tumours, same order

# ---- 6. Remove genes that are barely expressed ----
# This filter never looks at the TP53 labels, so it cannot leak information.
keep <- rowMeans(expr > 1) >= 0.2                 # expressed in >= 20% of tumours
expr <- expr[keep, ]
cat("Genes kept:", nrow(expr), "| tumours:", ncol(expr), "\n")

# ---- 7. Final shape for ML: rows = tumours, columns = genes ----
x <- t(expr)
y <- factor(p1$label, levels = c("WT", "mutant"))

stopifnot(identical(rownames(x), p1$sampleId))    # labels line up with rows

saveRDS(list(x = x, y = y, meta = p1), "p1_data.rds")
cat("Saved p1_data.rds\n")
