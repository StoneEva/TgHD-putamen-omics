# 91_add_omics_and_summaries.R
#
# Adds the pig omics detection flags to the merged marker database and writes, into
# data/merged/:
#   260205_markers_with_omics.rds and .csv         the database read by markers_to_GSEA_lists.Rmd
#   260205_gene_summary_with_omics.rds and .csv    one row per gene, read for Table S8
# Inputs: data/merged/260205_markers_merged_comprehensive.rds (90_merge_marker_tables.R),
# saved_objects/results_8yo_annotated.rds (RNA-seq DE) and
# saved_objects/prot_8yo_results_age_normalized.rds (proteomics DE, age-normalised run).

## Shared configuration. Finds the project root and defines every folder.
.config <- c("config.R", "../config.R", "../../config.R", "scripts_public/config.R")
.config <- .config[file.exists(.config)][1]
if (is.na(.config)) stop("config.R not found. Run from the project root or from scripts_public/.")
source(.config)

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

source(file.path(BASE_DIR, "scripts_public", "03_markers", "00_marker_schema.R"))

# ---- 1. Load the merged database ----

merged_path <- MARKERS_MERGED_DIR
markers_merged <- read_required(file.path(merged_path, "260205_markers_merged_comprehensive.rds"),
                                producer = "03_markers/90_merge_marker_tables.R")
message("Merged database: ", nrow(markers_merged), " rows, ", length(unique(markers_merged$gene_symbol)), " genes")

# ---- 2. RNA-seq detection, 8-year results ----
# Join by gene symbol. results_8yo_annotated.rds has one row per Ensembl ID, so a symbol
# with several Ensembl IDs keeps the first row's baseMean (distinct() below). This is
# how the database was built and is kept. The dedup rule used by the figure scripts
# (gene_symbol_dedup.R) is not applied here.

rnaseq_file <- file.path(SAVED_OBJECTS, "results_8yo_annotated.rds")
rnaseq_data <- read_required(rnaseq_file, producer = "01_rnaseq_DE (the RNA-seq differential expression script)")
message("RNA-seq: ", nrow(rnaseq_data), " rows")

# Prepare RNA-seq data for merging
# Keep only: gene_symbol, baseMean
# One row per gene (this file should already be one row per gene)
rnaseq_for_merge <- rnaseq_data %>%
  dplyr::select(
    gene_symbol,
    baseMean
  ) %>%
  # Remove any duplicates (keep first occurrence)
  distinct(gene_symbol, .keep_all = TRUE) %>%
  # Remove NAs
  filter(!is.na(gene_symbol), gene_symbol != "")

markers_with_rnaseq <- markers_merged %>%
  left_join(
    rnaseq_for_merge,
    by = "gene_symbol",
    suffix = c("", "_rnaseq")
  ) %>%
  # Add detection flag
  mutate(
    # Rename baseMean to pig_baseMean
    pig_baseMean = baseMean,
    
    # Detected if baseMean is not NA and > 0
    detected_in_pig_rnaseq = !is.na(pig_baseMean) & pig_baseMean > 0
  ) %>%
  # Remove the temporary baseMean column
  dplyr::select(-baseMean)

message("RNA-seq join: ", nrow(rnaseq_for_merge), " unique symbols, ",
        sum(markers_with_rnaseq$detected_in_pig_rnaseq, na.rm = TRUE), " of ",
        nrow(markers_with_rnaseq), " marker rows detected (baseMean > 0)")

# ---- 3. Proteomics detection, 7 to 8 year age-normalised results ----
# One file, no fallback. The 4-year file would change the detection flags silently.

prot_file <- file.path(SAVED_OBJECTS, "prot_8yo_results_age_normalized.rds")
prot_data <- read_required(prot_file, producer = "02_proteomics_DE/proteomics_DE.Rmd (age_normalized run)")
message("Proteomics: ", nrow(prot_data), " rows")

# Prepare proteomics data for merging
# Keep: gene_symbol, AveExpr (average protein abundance)
prot_for_merge <- prot_data %>%
  dplyr::select(
    gene_symbol,
    AveExpr
  ) %>%
  # Remove duplicates (keep first)
  distinct(gene_symbol, .keep_all = TRUE) %>%
  # Remove NAs
  filter(!is.na(gene_symbol), gene_symbol != "")

markers_with_omics <- markers_with_rnaseq %>%
  left_join(
    prot_for_merge,
    by = "gene_symbol",
    suffix = c("", "_prot")
  ) %>%
  # Add detection flag
  mutate(
    # Rename AveExpr to pig_protein_abundance
    pig_protein_abundance = AveExpr,
    
    # Detected if abundance is not NA
    detected_in_pig_proteomics = !is.na(pig_protein_abundance)
  ) %>%
  # Remove temporary column
  dplyr::select(-AveExpr)

message("Proteomics join: ", nrow(prot_for_merge), " unique symbols, ",
        sum(markers_with_omics$detected_in_pig_proteomics, na.rm = TRUE), " of ",
        nrow(markers_with_omics), " marker rows detected")

# ---- 4. Detection summary ----

# Create detection summary
detection_summary <- markers_with_omics %>%
  mutate(
    detection_status = case_when(
      detected_in_pig_rnaseq & detected_in_pig_proteomics ~ "Both RNA & Protein",
      detected_in_pig_rnaseq & !detected_in_pig_proteomics ~ "RNA only",
      !detected_in_pig_rnaseq & detected_in_pig_proteomics ~ "Protein only",
      TRUE ~ "Not detected"
    )
  ) %>%
  count(detection_status) %>%
  mutate(pct = round(100 * n / sum(n), 1))

print(detection_summary, n = Inf)

# ---- 5. Save ----
# markers_to_GSEA_lists.Rmd reads 260205_markers_with_omics.rds. The supplementary
# tables script reads 260205_gene_summary_with_omics.rds for Table S8.

# Save comprehensive version
saveRDS(markers_with_omics, 
        file.path(merged_path, "260205_markers_with_omics.rds"))
write_csv(markers_with_omics, 
          file.path(merged_path, "260205_markers_with_omics.csv"))

# Create gene-level summary with omics
gene_summary_omics <- markers_with_omics %>%
  group_by(gene_symbol) %>%
  summarise(
    n_entries = n(),
    n_source_tables = first(n_source_tables),
    
    # Cell type info
    cell_types_all = paste(unique(na.omit(cell_type)), collapse = "; "),
    
    # Omics detection
    detected_rnaseq = any(detected_in_pig_rnaseq, na.rm = TRUE),
    detected_proteomics = any(detected_in_pig_proteomics, na.rm = TRUE),
    
    # Abundance values (take max across entries)
    max_baseMean = max(pig_baseMean, na.rm = TRUE),
    max_protein_abundance = max(pig_protein_abundance, na.rm = TRUE),
    
    # Replace Inf with NA
    max_baseMean = if_else(is.infinite(max_baseMean), NA_real_, max_baseMean),
    max_protein_abundance = if_else(is.infinite(max_protein_abundance), NA_real_, max_protein_abundance),
    
    .groups = "drop"
  ) %>%
  arrange(desc(n_source_tables), desc(max_baseMean))

saveRDS(gene_summary_omics, 
        file.path(merged_path, "260205_gene_summary_with_omics.rds"))
write_csv(gene_summary_omics, 
          file.path(merged_path, "260205_gene_summary_with_omics.csv"))

message("Wrote 260205_markers_with_omics.rds (", nrow(markers_with_omics), " rows) and ",
        "260205_gene_summary_with_omics.rds (", nrow(gene_summary_omics), " genes) to ", merged_path)
