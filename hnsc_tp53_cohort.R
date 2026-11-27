# ============================================================
# Step 0: Build the TCGA-HNSC TP53 cohort
# Goal: label every tumour by
#   - TP53 mutation class (hotspot missense / other missense /
#     truncating / wild-type / multiple)
#   - HPV status
#   - TP53 copy number (deletion = proxy for LOH)
# and count how many tumours fall in each comparison group.
# Run it section by section, not all at once, and read the output.
# ============================================================

# ---- 0. Packages (installs only what is missing) ----
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("cBioPortalData", quietly = TRUE)) BiocManager::install("cBioPortalData", update = FALSE)
for (p in c("dplyr", "stringr", "tidyr")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}

library(cBioPortalData)
library(dplyr)
library(stringr)
library(tidyr)

study <- "hnsc_tcga_pan_can_atlas_2018"   # TCGA PanCancer Atlas version of HNSC
cbio  <- cBioPortal()                     # connects to the cBioPortal API

# ---- 1. Which samples were actually sequenced? ----
# "Wild-type" only means something for samples that were sequenced,
# so the sample list matters.
lists <- sampleLists(cbio, study)
print(lists[, c("sampleListId", "name")])

seq_list <- lists$sampleListId[grepl("sequenced", lists$sampleListId)][1]
if (is.na(seq_list)) seq_list <- paste0(study, "_all")
seq_samples <- unlist(samplesInSampleLists(cbio, seq_list), use.names = FALSE)
cat("Sample list used:", seq_list, "| samples:", length(seq_samples), "\n")

# ---- 2. Pull TP53 mutations and TP53 copy number ----
tp53 <- getDataByGenes(
  cbio,
  studyId = study,
  genes = "TP53",
  by = "hugoGeneSymbol",
  molecularProfileIds = c(paste0(study, "_mutations"), paste0(study, "_gistic")),
  sampleListId = seq_list
)
print(names(tp53))

mut <- tp53[[paste0(study, "_mutations")]]
cna <- tp53[[paste0(study, "_gistic")]]

# Look before you classify: what mutation types exist?
print(table(mut$mutationType))

# ---- 3. Classify each tumour's TP53 mutation(s) ----
# Hotspot codons = the classic GOF-candidate missense positions.
hotspots <- c(175, 245, 248, 249, 273, 282)

truncating_types <- c("Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins",
                      "Splice_Site", "Nonstop_Mutation", "Translation_Start_Site")

mut_class <- mut %>%
  mutate(
    pos = as.integer(str_extract(proteinChange, "\\d+")),
    class = case_when(
      mutationType %in% truncating_types                     ~ "truncating",
      mutationType == "Missense_Mutation" & pos %in% hotspots ~ "missense_hotspot",
      mutationType == "Missense_Mutation"                    ~ "missense_other",
      TRUE                                                   ~ "other"
    )
  ) %>%
  group_by(sampleId) %>%
  summarise(
    n_mut           = n(),
    classes         = paste(sort(unique(class)), collapse = "+"),
    protein_changes = paste(proteinChange, collapse = ";"),
    .groups = "drop"
  ) %>%
  # tumours with two different classes of TP53 mutation are kept apart
  mutate(tp53_group = ifelse(str_detect(classes, "\\+"), "multiple", classes))

# ---- 4. Build the cohort table: every sequenced tumour ----
cohort <- tibble(sampleId = seq_samples) %>%
  left_join(mut_class, by = "sampleId") %>%
  mutate(tp53_group = replace_na(tp53_group, "wild_type")) %>%
  left_join(cna %>% select(sampleId, gistic = value), by = "sampleId") %>%
  mutate(tp53_copy = case_when(
    gistic <= -1 ~ "loss",      # shallow/deep deletion = one copy lost (LOH proxy)
    gistic == 0  ~ "neutral",
    gistic >= 1  ~ "gain",
    TRUE         ~ NA_character_
  ))

# ---- 5. Add HPV status ----
# In the PanCancer Atlas clinical data, SUBTYPE is "HNSC_HPV-" or "HNSC_HPV+".
clin <- clinicalData(cbio, study)
print(grep("SUBTYPE|HPV", names(clin), value = TRUE, ignore.case = TRUE))

hpv_col <- grep("^SUBTYPE$", names(clin), value = TRUE)[1]
hpv_tbl <- clin %>%
  transmute(patientId, subtype = .data[[hpv_col]]) %>%
  distinct()

cohort <- cohort %>%
  mutate(patientId = substr(sampleId, 1, 12)) %>%   # TCGA-XX-XXXX = patient
  left_join(hpv_tbl, by = "patientId") %>%
  mutate(hpv = case_when(
    str_detect(subtype, "HPV\\+") ~ "HPV+",
    str_detect(subtype, "HPV-")   ~ "HPV-",
    TRUE                          ~ "unknown"
  ))

# ---- 6. The numbers that decide your study ----
cat("\n=== TP53 group x HPV status (all tumours) ===\n")
print(table(cohort$tp53_group, cohort$hpv))
# SANITY CHECK: HPV+ tumours should be overwhelmingly wild-type.
# If they are not, something above went wrong.

hpv_neg <- filter(cohort, hpv == "HPV-")

cat("\n=== HPV-negative tumours: TP53 groups ===\n")
print(table(hpv_neg$tp53_group))

cat("\n=== HPV-negative tumours: TP53 group x copy number (LOH proxy) ===\n")
print(table(hpv_neg$tp53_group, hpv_neg$tp53_copy, useNA = "ifany"))

cat("\n=== Most frequent hotspot changes ===\n")
print(sort(table(unlist(strsplit(
  hpv_neg$protein_changes[hpv_neg$tp53_group == "missense_hotspot"], ";"))),
  decreasing = TRUE))

# ---- 7. Save for the next projects ----
write.csv(cohort, "hnsc_tp53_cohort.csv", row.names = FALSE)
cat("\nSaved hnsc_tp53_cohort.csv with", nrow(cohort), "tumours.\n")
