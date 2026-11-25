# 90_merge_marker_tables.R
#
# Merges the per-source marker tables in markers_sources/data/individual_tables/ into one
# database, standardises the cell-type taxonomy and writes, into data/merged/:
#   260205_markers_merged_comprehensive.rds and .csv   the merged database
#   260205_gene_summary.rds and .csv                   one row per gene
#   260205_source_contribution.csv, 260205_celltype_marker_counts.csv,
#   260205_annotation_conflicts.csv                    small summaries of the merge
# Run every source script (01 to 13) first. The set of tables is fixed by
# MARKER_TABLE_MANIFEST below. 91_add_omics_and_summaries.R reads the merged RDS.
# The dated file names are kept, the date is the day the database was first built.

## Shared configuration. Finds the project root and defines every folder.
.config <- c("config.R", "../config.R", "../../config.R", "scripts_public/config.R")
.config <- .config[file.exists(.config)][1]
if (is.na(.config)) stop("config.R not found. Run from the project root or from scripts_public/.")
source(.config)

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(readr)
})

source(file.path(BASE_DIR, "scripts_public", "03_markers", "00_marker_schema.R"))

# ---- 1. Load the per-source tables ----

individual_tables_path <- INDIVIDUAL_TABLES_DIR
merged_path <- MARKERS_MERGED_DIR
final_path <- file.path(MARKERS_DIR, "data", "final")  # written by markers_to_GSEA_lists.Rmd

dir.create(merged_path, showWarnings = FALSE, recursive = TRUE)
dir.create(final_path, showWarnings = FALSE, recursive = TRUE)

# The database is exactly these tables, one CSV each, written by the scripts named in
# the comments. A missing table or an extra CSV in the folder stops the merge, because
# the folder content (not this list) used to define the database and the Soto table
# had no producing script.
MARKER_TABLE_MANIFEST <- c(
  "gokce2016_main",                       # 01_gokce2016.R
  "gokce2016_S6_MSN_subtypes",            # 01_gokce2016.R
  "gokce2016_S7_transcription_factors",   # 01_gokce2016.R
  "gokce2016_S2_top50_celltype_markers",  # 01_gokce2016.R
  "stanley2020_main",                     # 02_stanley2020.R
  "martin2019_main",                      # 03_martin2019.R
  "anderson2023_main",                    # 04_anderson2023.R
  "matsushima2023_main_text_manual",      # 05_matsushima2023.R
  "matsushima2023_supplementary",         # 05_matsushima2023.R
  "malaiya2021_main_text_manual",         # 06_malaiya2021.R
  "malaiya2021_s1_marker_genes",          # 06_malaiya2021.R
  "malaiya2021_s2_genie3_tfs",            # 06_malaiya2021.R
  "khakh2025_main",                       # 07_khakh2025.R
  "jurga2020_main_corrected",             # 08_jurga2020.R
  "Liddelow2017_reactive_astrocytes",     # 09_liddelow2017.R
  "saunders2018_main",                    # 10_saunders2018.R
  "handley2017_urea_metabolism",          # 11_pathway_sets.R
  "hsp_stress_response_proteostasis",     # 11_pathway_sets.R
  "dna_repair_somatic_expansion",         # 11_pathway_sets.R
  "cellmarker2_striatal_comprehensive",   # 12_cellmarker2.R
  "soto2023_main"                         # 13_soto2023.R
)

# list.files() order (alphabetical in the session locale) fixes the row order of the
# merged table and is kept as it was.
csv_files <- list.files(
  individual_tables_path,
  pattern = "\\.csv$",
  full.names = TRUE
)
csv_names <- basename(csv_files)
csv_stems <- tools::file_path_sans_ext(csv_names)

missing_tables <- setdiff(MARKER_TABLE_MANIFEST, csv_stems)
extra_tables   <- setdiff(csv_stems, MARKER_TABLE_MANIFEST)
if (length(missing_tables) > 0 || length(extra_tables) > 0) {
  stop("data/individual_tables/ does not match MARKER_TABLE_MANIFEST.",
       if (length(missing_tables) > 0) paste0("\n  Missing (run the producing script): ", paste(missing_tables, collapse = ", ")) else "",
       if (length(extra_tables) > 0) paste0("\n  Not in the manifest (remove or add to the manifest): ", paste(extra_tables, collapse = ", ")) else "",
       call. = FALSE)
}

# A table that cannot be read stops the merge. read_csv() guesses the column types,
# which is what the database was built on, so it is kept.
marker_tables <- map2(csv_files, csv_names, function(filepath, filename) {
  data <- read_csv(filepath, show_col_types = FALSE)
  message(sprintf("  %-50s %5d rows x %2d cols", filename, nrow(data), ncol(data)))
  data
})
names(marker_tables) <- csv_stems
message("Loaded ", length(marker_tables), " tables, ", sum(map_int(marker_tables, nrow)), " rows")

# ---- 2. Standardise cell_class and cell_type per table ----
# CELL_CLASS: Glia | Neuron | Stem cell | Vascular | Ependymal. CELL_TYPE: specific
# types within each class. cell_subtype is standardised after the merge (section 4).

# Function to standardize taxonomy in a single table
standardize_taxonomy <- function(df, table_name) {
  
  original_df <- df  # Keep for comparison
  
  # STEP 1: Standardize CELL_TYPE naming (abbreviations → full names)
  
  df <- df %>%
    mutate(
      cell_type = case_when(
        # MSN standardization
        cell_type == "MSN" ~ "Medium spiny neuron",
        
        # OPC standardization  
        cell_type == "OPC" ~ "Oligodendrocyte precursor",
        
        # Keep all others as-is
        TRUE ~ cell_type
      )
    )
  
  # STEP 2: Reclassify to proper biological CELL_CLASS hierarchy
  
  df <- df %>%
    mutate(
      cell_class = case_when(
        # GLIA CLASS: All glial cells
        cell_type %in% c("Astrocyte", "Protoplasmic astrocyte") ~ "Glia",
        
        cell_type %in% c("Oligodendrocyte", "Polydendrocyte", 
                        "Mature oligodendrocyte") ~ "Glia",
        
        cell_type %in% c("Microglia") ~ "Glia",
        
        cell_type %in% c("Macrophage", "Perivascular macrophage", 
                        "Infiltrating macrophage") ~ "Glia",
        
        # NEURON CLASS: All neurons
        cell_type %in% c("Medium spiny neuron", "MSN") ~ "Neuron",
        
        cell_type %in% c("Interneuron") ~ "Neuron",
        
        cell_type %in% c("Striatal neuron", "Neuron") ~ "Neuron",
        
        # STEM CELL CLASS: Progenitors and precursors
        cell_type %in% c("Neural stem cell", "Neural progenitor") ~ "Stem cell",
        
        cell_type %in% c("Oligodendrocyte precursor") ~ "Stem cell",
        
        # VASCULAR CLASS: Keep as-is
        cell_type %in% c("Endothelial cell", "Vascular cell", 
                        "Vascular smooth muscle") ~ "Vascular",
        
        # EPENDYMAL CLASS: Keep as-is
        cell_type %in% c("Ciliated ependymal", "Secretory ependymal", 
                        "Ependymal cell") ~ "Ependymal",
        
        # MULTIPLE: Keep as-is (genes expressed in multiple cell types)
        cell_class == "Multiple" ~ "Multiple",
        
        # DEFAULT: Keep original (shouldn't happen if we caught everything)
        TRUE ~ cell_class
      )
    )
  
  # STEP 3: Simplify specific CELL_TYPE names
  
  df <- df %>%
    mutate(
      cell_type = case_when(
        # Standardize all MSN variants to just "MSN"
        cell_type %in% c("Medium spiny neuron", "Striatal neuron") ~ "MSN",
        
        # Simplify astrocyte types to just "Astrocyte"
        cell_type == "Protoplasmic astrocyte" ~ "Astrocyte",
        
        # Simplify oligodendrocyte subtypes - move to cell_subtype if needed
        cell_type == "Polydendrocyte" ~ "Oligodendrocyte",
        cell_type == "Mature oligodendrocyte" ~ "Oligodendrocyte",
        
        # Simplify neuron naming
        cell_type == "Striatal neuron" ~ "Neuron",
        
        # Keep all others as-is
        TRUE ~ cell_type
      )
    )
  
  # STEP 4: Move Polydendrocyte to CELL_SUBTYPE
  
  df <- df %>%
    mutate(
      # If cell_type was "Polydendrocyte", add it to cell_subtype
      cell_subtype = case_when(
        # Original polydendrocytes that are now "Oligodendrocyte"
        original_df$cell_type == "Polydendrocyte" & 
          is.na(cell_subtype) ~ "Polydendrocyte",
        
        # Original mature oligodendrocytes
        original_df$cell_type == "Mature oligodendrocyte" & 
          is.na(cell_subtype) ~ "Mature",
        
        # Keep existing subtypes
        TRUE ~ cell_subtype
      )
    )
  
  # Count changes
  n_cell_type_changes <- sum(df$cell_type != original_df$cell_type, na.rm = TRUE)
  n_cell_class_changes <- sum(df$cell_class != original_df$cell_class, na.rm = TRUE)
  n_cell_subtype_changes <- sum(
    !is.na(df$cell_subtype) & !is.na(original_df$cell_subtype) &
    as.character(df$cell_subtype) != as.character(original_df$cell_subtype), 
    na.rm = TRUE
  )
  
  message(sprintf("  %-40s cell_class %4d, cell_type %4d, cell_subtype %4d rows changed",
                  table_name, n_cell_class_changes, n_cell_type_changes, n_cell_subtype_changes))
  
  return(df)
}

marker_tables_standardized <- map2(
  marker_tables,
  names(marker_tables),
  standardize_taxonomy
)

marker_tables <- marker_tables_standardized

# ---- 3. Merge all tables ----

# Add source tracking column to each table before merging
marker_tables_with_source <- map2(
  marker_tables,
  names(marker_tables),
  function(df, table_name) {
    df %>%
      mutate(
        source_table_name = table_name,
        original_row_id = row_number()
      )
  }
)

markers_combined <- bind_rows(marker_tables_with_source)

# For each gene, count in how many source tables it appears
gene_source_counts <- markers_combined %>%
  dplyr::select(gene_symbol, source_table_name) %>%
  distinct() %>%
  count(gene_symbol, name = "n_source_tables") %>%
  arrange(desc(n_source_tables))

# Add n_source_tables to combined data
markers_combined <- markers_combined %>%
  left_join(gene_source_counts, by = "gene_symbol")

# For genes appearing in multiple sources, check for conflicting annotations
# Focus on: cell_class, cell_type, cell_subtype

conflict_analysis <- markers_combined %>%
  group_by(gene_symbol) %>%
  summarise(
    n_entries = n(),
    n_sources = first(n_source_tables),
    
    # Count unique values for key columns
    n_unique_cell_class = n_distinct(cell_class, na.rm = TRUE),
    n_unique_cell_type = n_distinct(cell_type, na.rm = TRUE),
    n_unique_cell_subtype = n_distinct(cell_subtype, na.rm = TRUE),
    
    # List of unique values
    cell_classes = paste(unique(na.omit(cell_class)), collapse = "; "),
    cell_types = paste(unique(na.omit(cell_type)), collapse = "; "),
    
    # Which sources
    source_tables = paste(unique(source_table_name), collapse = "; "),
    
    .groups = "drop"
  ) %>%
  mutate(
    # Flag conflicts
    has_class_conflict = n_unique_cell_class > 1,
    has_type_conflict = n_unique_cell_type > 1,
    has_any_conflict = has_class_conflict | has_type_conflict
  )

message("Merged: ", nrow(markers_combined), " rows, ", nrow(conflict_analysis), " unique genes, ",
        sum(conflict_analysis$has_class_conflict), " with cell_class conflicts, ",
        sum(conflict_analysis$has_type_conflict), " with cell_type conflicts (conflicts are kept, ",
        "they mark genes expressed in more than one cell type)")

# Add conflict flags to main table
markers_merged <- markers_combined %>%
  left_join(
    conflict_analysis %>% 
      dplyr::select(gene_symbol, has_class_conflict, has_type_conflict, has_any_conflict),
    by = "gene_symbol"
  ) %>%
  # Add merge timestamp
  mutate(
    merge_date = as.character(Sys.Date()),
    merged_by = "90_merge_marker_tables.R"
  ) %>%
  # Reorder columns for clarity
  dplyr::select(
    # Gene identification
    gene_symbol,
    gene_id_mouse,
    gene_name,
    
    # Taxonomy
    cell_class,
    cell_type,
    cell_subtype,
    cell_sub_subtype,
    
    # Gene function
    gene_function,
    molecular_function_GO,
    description,
    
    # Source tracking (CRITICAL FOR PROVENANCE)
    source_table_name,
    original_row_id,
    article_source,
    PMID,
    source_detail,
    database_source,
    source_type,
    n_source_tables,
    
    # Conflict flags
    has_class_conflict,
    has_type_conflict,
    has_any_conflict,
    
    # Anatomical
    brain_region,
    brain_subregion,
    striatal_compartment,
    
    # Cell ontology
    cell_ontology_id,
    
    # Functional
    neurotransmitter,
    pathway,
    projection_type,
    
    # Methodology
    methodology,
    marker_confidence,
    marker_specificity,
    
    # Abundance (from literature)
    abundance_metric,
    abundance_value,
    abundance_context,
    
    # Pig ortholog (empty for now, will fill later)
    pig_ortholog,
    pig_gene_id,
    ortholog_confidence,
    detected_in_pig_rnaseq,
    pig_baseMean,
    pig_tpm,
    
    # Metadata
    notes,
    citation_text,
    source_organism,
    date_added,
    date_modified,
    curator,
    merge_date,
    merged_by,
    
    # Original merge tracking columns (keep for compatibility)
    n_sources,
    is_merged,
    merge_conflicts,
    original_row_ids,
    source_table_id
  )

# Summary tables written next to the database
# Source contribution table
source_contribution <- markers_merged %>%
  group_by(source_table_name, article_source) %>%
  summarise(
    n_entries = n(),
    n_unique_genes = n_distinct(gene_symbol),
    .groups = "drop"
  ) %>%
  arrange(desc(n_entries))

# Cell type marker counts
celltype_markers <- markers_merged %>%
  group_by(cell_class, cell_type) %>%
  summarise(
    n_marker_entries = n(),
    n_unique_genes = n_distinct(gene_symbol),
    .groups = "drop"
  ) %>%
  arrange(cell_class, desc(n_unique_genes))

write_csv(source_contribution, 
          file.path(merged_path, "260205_source_contribution.csv"))
write_csv(celltype_markers, 
          file.path(merged_path, "260205_celltype_marker_counts.csv"))

if(sum(conflict_analysis$has_any_conflict) > 0) {
  conflicts_detailed <- conflict_analysis %>%
    filter(has_any_conflict) %>%
    arrange(desc(n_sources))
  
  write_csv(conflicts_detailed, 
            file.path(merged_path, "260205_annotation_conflicts.csv"))
}

# ---- 4. Standardise cell_subtype and cell_sub_subtype on the merged table ----
# Rules. D1-MSN and D1 become D1, D2-MSN and D2 become D2 (MSN rows only).
# "Transcription factor" leaves cell_sub_subtype (it belongs in gene_function).
# Reactive astrocyte names become Pan-reactive astrocyte, A1 neurotoxic astrocyte and
# A2 neuroprotective astrocyte (Astrocyte rows only). Every Astrocyte row is cell_class Glia.

markers_fixed <- markers_merged %>%
  mutate(
    # FIX 1 & 2: Unify D1-MSN → D1, D2-MSN → D2
    cell_subtype = case_when(
      cell_type == "MSN" & cell_subtype == "D1-MSN" ~ "D1",
      cell_type == "MSN" & cell_subtype == "D2-MSN" ~ "D2",
      TRUE ~ cell_subtype
    ),
    
    # FIX 3: Remove "Transcription factor" from cell_sub_subtype
    cell_sub_subtype = case_when(
      cell_sub_subtype == "Transcription factor" ~ NA_character_,
      TRUE ~ cell_sub_subtype
    ),
    
    # FIX 4: Standardize reactive astrocyte nomenclature
    # Only apply to Astrocyte cell_type entries
    cell_subtype = case_when(
      cell_type == "Astrocyte" & cell_subtype %in% c("Reactive", "reactive", "Pan-reactive", "pan-reactive", "Pan reactive", "Reactive astrocyte") ~ "Pan-reactive astrocyte",
      cell_type == "Astrocyte" & cell_subtype %in% c("A1 neurotoxic", "A1", "A1-like", "Neurotoxic", "LPS-induced", "Neuroinflammatory") ~ "A1 neurotoxic astrocyte",
      cell_type == "Astrocyte" & cell_subtype %in% c("A2 neuroprotective", "A2", "A2-like", "Neuroprotective", "Ischemia-induced") ~ "A2 neuroprotective astrocyte",
      TRUE ~ cell_subtype
    ),
    
    # FIX 5: Ensure cell_class is "Glia" for astrocytes (some may have had inconsistencies)
    cell_class = case_when(
      cell_type == "Astrocyte" ~ "Glia",
      TRUE ~ cell_class
    )
  )

stopifnot(!"Transcription factor" %in% markers_fixed$cell_sub_subtype)

message("MSN subtypes after the fix: ",
        paste(names(table(markers_fixed$cell_subtype[markers_fixed$cell_type == "MSN"])),
              table(markers_fixed$cell_subtype[markers_fixed$cell_type == "MSN"]), collapse = ", "))
message("Astrocyte subtypes after the fix: ",
        paste(names(table(markers_fixed$cell_subtype[markers_fixed$cell_type == "Astrocyte"])),
              table(markers_fixed$cell_subtype[markers_fixed$cell_type == "Astrocyte"]), collapse = ", "))

# ---- 5. Save the merged database and the gene-level summary ----
# 91_add_omics_and_summaries.R reads the merged RDS. 260205_gene_summary.rds is the
# fallback the supplementary tables script uses when the omics summary is absent.

# Overwrite the comprehensive file with fixed version
saveRDS(markers_fixed, 
        file.path(merged_path, "260205_markers_merged_comprehensive.rds"))
write_csv(markers_fixed, 
          file.path(merged_path, "260205_markers_merged_comprehensive.csv"))

# Update gene summary (WITHOUT omics data)
gene_summary_fixed <- markers_fixed %>%
  group_by(gene_symbol) %>%
  summarise(
    n_total_entries = n(),
    n_source_tables = first(n_source_tables),
    
    # Collect all cell types this gene is a marker for
    cell_classes_all = paste(unique(na.omit(cell_class)), collapse = "; "),
    cell_types_all = paste(unique(na.omit(cell_type)), collapse = "; "),
    cell_subtypes_all = paste(unique(na.omit(cell_subtype)), collapse = "; "),
    
    # Most common classification
    cell_class_mode = {
      vals <- na.omit(cell_class)
      if(length(vals) > 0) {
        names(sort(table(vals), decreasing = TRUE))[1]
      } else {
        NA_character_
      }
    },
    
    cell_type_mode = {
      vals <- na.omit(cell_type)
      if(length(vals) > 0) {
        names(sort(table(vals), decreasing = TRUE))[1]
      } else {
        NA_character_
      }
    },
    
    # Flag reactive astrocyte markers
    is_reactive_astro_marker = any(grepl("reactive|A1|A2", cell_subtype, ignore.case = TRUE), na.rm = TRUE),
    reactive_category = {
      subtypes <- unique(na.omit(cell_subtype))
      reactive_subs <- subtypes[grepl("reactive|A1|A2|neurotoxic|neuroprotective", subtypes, ignore.case = TRUE)]
      if(length(reactive_subs) > 0) {
        paste(reactive_subs, collapse = "; ")
      } else {
        NA_character_
      }
    },
    
    # Conflicts
    has_conflicts = any(has_any_conflict, na.rm = TRUE),
    
    # Sources
    source_tables_all = paste(unique(source_table_name), collapse = "; "),
    article_sources_all = paste(unique(na.omit(article_source)), collapse = "; "),
    
    # Confidence
    highest_confidence = {
      conf_levels <- c("Canonical" = 3, "Validated" = 2, "Computational" = 1, "Putative" = 0)
      confs <- na.omit(marker_confidence)
      if(length(confs) > 0) {
        matched <- conf_levels[confs]
        if(any(!is.na(matched))) {
          names(which.max(matched[!is.na(matched)]))
        } else {
          NA_character_
        }
      } else {
        NA_character_
      }
    },
    
    .groups = "drop"
  ) %>%
  arrange(desc(n_source_tables), desc(n_total_entries))

saveRDS(gene_summary_fixed, 
        file.path(merged_path, "260205_gene_summary.rds"))
write_csv(gene_summary_fixed, 
          file.path(merged_path, "260205_gene_summary.csv"))

message("Wrote ", nrow(markers_fixed), " rows to 260205_markers_merged_comprehensive.rds and ",
        nrow(gene_summary_fixed), " genes to 260205_gene_summary.rds in ", merged_path)
