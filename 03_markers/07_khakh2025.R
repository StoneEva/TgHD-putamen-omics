# 07_khakh2025.R
#
# Khakh et al. 2025, review of striatal astrocyte markers. Markers hand-typed from the
# main text, written to data/individual_tables/khakh2025_main. No raw input.

## Shared configuration. Finds the project root and defines every folder.
.config <- c("config.R", "../config.R", "../../config.R", "scripts_public/config.R")
.config <- .config[file.exists(.config)][1]
if (is.na(.config)) stop("config.R not found. Run from the project root or from scripts_public/.")
source(.config)

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
})

source(file.path(BASE_DIR, "scripts_public", "03_markers", "00_marker_schema.R"))

# PMID_TO_CONFIRM. The source chunk gives no citation beyond "Khakh et al., 2025" and
# left the PMID empty, so it stays NA until the review is identified. The source is
# excluded from the gene sets by markers_to_GSEA_lists.Rmd but stays in the database.
KHAKH2025_PMID <- NA_character_

# Manual entry for Khakh et al., 2025 - Striatal astrocyte markers
khakh2025_main <- tribble(
  ~gene_symbol, ~cell_class, ~cell_type, ~cell_subtype, ~cell_sub_subtype, 
  ~gene_function, ~striatal_compartment, ~marker_confidence, ~citation_text,
  
  # === GENERAL STRIATAL ASTROCYTE MARKERS ===
  "GFAP", "Glia", "Astrocyte", "Striatal astrocyte", NA,
  "Intermediate filament protein", NA, "Validated",
  "A consistent finding from gene and protein expression evaluations is that glial fibrillary acid protein (Gfap, GFAP) is not highly expressed in striatal astrocytes under normal conditions. NOTE: Low expression in normal striatum.",
  
  "S100B", "Glia", "Astrocyte", "Striatal astrocyte", NA,
  "Calcium-binding protein", NA, "Validated",
  "striatal astrocytes may be more reliably identified by S100β, Aldh1l1, GLT1, and Sox9 antibodies",
  
  "ALDH1L1", "Glia", "Astrocyte", "Striatal astrocyte", NA,
  "Aldehyde dehydrogenase", NA, "Validated",
  "striatal astrocytes may be more reliably identified by S100β, Aldh1l1, GLT1, and Sox9 antibodies",
  
  "SLC1A2", "Glia", "Astrocyte", "Striatal astrocyte", NA,
  "Glutamate transporter (GLT1)", NA, "Validated",
  "striatal astrocytes may be more reliably identified by S100β, Aldh1l1, GLT1, and Sox9 antibodies. The top two genes shared across astrocytes were Kcnj10 (Kir4.1) and Slc1a2 (Glt1).",
  
  "SOX9", "Glia", "Astrocyte", "Striatal astrocyte", NA,
  "Transcription factor", NA, "Validated",
  "striatal astrocytes may be more reliably identified by S100β, Aldh1l1, GLT1, and Sox9 antibodies",
  
  # === REGION-SPECIFIC MARKER ===
  "CRYM", "Glia", "Astrocyte", "Striatal astrocyte", NA,
  "μ-crystallin", NA, "Validated",
  "RNA-seq analyses also identified region-specific astrocyte marker genes for each of the 13 CNS areas, with Crym being the top gene that separated striatal astrocytes from those in other areas. Other highly expressed striatal astrocyte proteins such as μ-crystallin, Kir4.1, and GAT3 can also be used with the qualification that they may display cell-to-cell expression variability or be expressed in subpopulations of astrocytes.",
  
  # === SHARED ASTROCYTE MARKERS (K+ HOMEOSTASIS) ===
  "KCNJ10", "Glia", "Astrocyte", "Striatal astrocyte", NA,
  "Inward-rectifying K+ channel (Kir4.1)", NA, "Validated",
  "The top two genes shared across astrocytes were Kcnj10 (Kir4.1) and Slc1a2 (Glt1). Other highly expressed striatal astrocyte proteins such as μ-crystallin, Kir4.1, and GAT3 can also be used with the qualification that they may display cell-to-cell expression variability or be expressed in subpopulations of astrocytes. For K+ homeostasis, the most highly expressed genes were Kcnj10, Kcnj16, and Atp1a2, encoding K+ channels and Na+/K+ ATPase.",
  
  "KCNJ16", "Glia", "Astrocyte", "Striatal astrocyte", NA,
  "Inward-rectifying K+ channel", NA, "Validated",
  "For K+ homeostasis, the most highly expressed genes were Kcnj10, Kcnj16, and Atp1a2, encoding K+ channels and Na+/K+ ATPase.",
  
  "ATP1A2", "Glia", "Astrocyte", "Striatal astrocyte", NA,
  "Na+/K+ ATPase alpha-2 subunit", NA, "Validated",
  "For K+ homeostasis, the most highly expressed genes were Kcnj10, Kcnj16, and Atp1a2, encoding K+ channels and Na+/K+ ATPase.",
  
  # === SUBPOPULATION MARKER ===
  "GAT3", "Glia", "Astrocyte", "Striatal astrocyte", NA,
  "GABA transporter", NA, "Validated",
  "Other highly expressed striatal astrocyte proteins such as μ-crystallin, Kir4.1, and GAT3 can also be used with the qualification that they may display cell-to-cell expression variability or be expressed in subpopulations of astrocytes. NOTE: Expression variability, subpopulation marker.",
  
  # === GLUTAMATE-GLUTAMINE CYCLE ===
  "SLC1A3", "Glia", "Astrocyte", "Striatal astrocyte", NA,
  "Glutamate transporter (GLAST)", NA, "Validated",
  "In the glutamate-glutamine cycle, astrocytes clear synaptic glutamate via transporters (Glt1, GLAST) and convert it into glutamine for neuronal use.",
  
  # === ASTROCYTE POLARIZATION MARKER (ENDFEET) ===
  "AQP4", "Glia", "Astrocyte", "Striatal astrocyte", "Endfoot-enriched",
  "Aquaporin water channel", NA, "Validated",
  "In contrast, Aqp4 is highly enriched in endfeet, underscoring the polarized nature of that compartment."
  
) %>%
  mutate(
    # === AUTO-FILL ANATOMICAL ===
    brain_region = "Striatum",
    brain_subregion = NA_character_,
    
    # === AUTO-FILL FUNCTIONAL (NA for glia) ===
    neurotransmitter = NA_character_,
    pathway = NA_character_,
    projection_type = NA_character_,
    
    # === AUTO-FILL SOURCE INFORMATION ===
    database_source = "Literature_curated",
    source_type = "main_text",
    source_detail = "review_article_main_text",
    article_source = "Khakh et al., 2025",
    PMID = KHAKH2025_PMID,
    methodology = "scRNA-seq; RNA-seq; immunohistochemistry; protein validation",
    n_sources = 1L,
    source_organism = "Mouse",
    
    # === AUTO-FILL METADATA ===
    date_added = as.character(Sys.Date()),
    date_modified = NA_character_,
    curator = "EK",
    is_merged = FALSE,
    source_table_id = paste0("Khakh2025_main_", row_number()),
    
    # === EMPTY FIELDS FOR LATER ===
    gene_id_mouse = NA_character_,
    gene_name = NA_character_,
    molecular_function_GO = NA_character_,
    description = NA_character_,
    cell_ontology_id = NA_character_,
    marker_specificity = case_when(
      gene_symbol == "CRYM" ~ "Striatum-specific",
      gene_symbol %in% c("KCNJ10", "SLC1A2") ~ "Pan-astrocyte",
      gene_symbol == "GAT3" ~ "Subpopulation",
      gene_symbol == "AQP4" ~ "Subcellular (endfeet)",
      TRUE ~ "General astrocyte"
    ),
    abundance_metric = NA_character_,
    abundance_value = NA_real_,
    abundance_context = NA_character_,
    pig_ortholog = NA_character_,
    pig_gene_id = NA_character_,
    ortholog_confidence = NA_character_,
    detected_in_pig_rnaseq = NA,
    pig_baseMean = NA_real_,
    pig_tpm = NA_real_,
    notes = case_when(
      gene_symbol == "GFAP" ~ "Low expression in normal striatal astrocytes",
      gene_symbol == "GAT3" ~ "Cell-to-cell expression variability",
      gene_symbol == "AQP4" ~ "Highly enriched in astrocyte endfeet",
      TRUE ~ NA_character_
    ),
    merge_conflicts = NA_character_,
    original_row_ids = NA_character_
  ) %>%
  # Reorder columns to match template
  select(all_of(names(create_empty_marker_table())))

save_marker_table(khakh2025_main, "khakh2025_main")
