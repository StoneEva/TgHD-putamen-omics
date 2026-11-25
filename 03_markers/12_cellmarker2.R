# 12_cellmarker2.R
#
# CellMarker 2.0 (mouse export), striatum-related marker entries. One table, written to
# data/individual_tables/cellmarker2_striatal_comprehensive, plus the pre-cleanup copy
# cellmarker2_striatal_comprehensive_ORIGINAL.rds. Three steps in one script because each
# reads what the previous one wrote: candidate extraction (written to
# data/raw/databases/cellmarker_striatal_comprehensive.csv), import into the schema, and
# a manual taxonomy cleanup that drops five rows and reclassifies two.
# Raw input: data/raw/databases/Cell_marker_Mouse.xlsx (sheet "mouse"), the CellMarker 2.0
# download used in January 2026. A newer download changes the rows.

## Shared configuration. Finds the project root and defines every folder.
.config <- c("config.R", "../config.R", "../../config.R", "scripts_public/config.R")
.config <- .config[file.exists(.config)][1]
if (is.na(.config)) stop("config.R not found. Run from the project root or from scripts_public/.")
source(.config)

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readxl)
})

source(file.path(BASE_DIR, "scripts_public", "03_markers", "00_marker_schema.R"))

# ---- 1. Extract striatum-related rows from the CellMarker 2.0 mouse export ----

mouse_path <- file.path(MARKERS_RAW_DIR, "databases", "Cell_marker_Mouse.xlsx")
cellmarker_mouse <- read_required(mouse_path, producer = RAW_INPUT_NOTE, reader = read_excel, sheet = "mouse")
message("CellMarker 2.0 mouse: ", nrow(cellmarker_mouse), " rows")

# Exact striatum entries in tissue_type
striatum_exact <- cellmarker_mouse %>%
  filter(grepl("striatum", tissue_type, ignore.case = TRUE))

# Basal ganglia structures
basal_ganglia <- cellmarker_mouse %>%
  filter(grepl("striatum|basal ganglia|caudate|putamen|nucleus accumbens|globus pallidus|substantia nigra", 
               tissue_type, ignore.case = TRUE))

# All brain entries, for the gene-based search
brain_all <- cellmarker_mouse %>%
  filter(tissue_class == "Brain" | grepl("brain|neural", tissue_type, ignore.case = TRUE))

# General "Brain" tissue, then MSN-like and striatal interneuron cell names in it
brain_general <- cellmarker_mouse %>%
  filter(tissue_type == "Brain")

msn_candidates <- brain_general %>%
  filter(grepl("MSN|medium spiny|spiny neuron|striatal|D1|D2|projection neuron", 
               cell_name, ignore.case = TRUE))

striatal_interneurons <- brain_general %>%
  filter(grepl("cholinergic.*interneuron|parvalbumin.*interneuron|somatostatin.*interneuron|SST|PV.*interneuron|Chat.*interneuron", 
               cell_name, ignore.case = TRUE))

# Known striatal marker genes anywhere in brain
striatal_genes <- c(
  # MSN markers
  "DRD1", "DRD2", "PENK", "PPP1R1B", "DARPP32", "PDE10A", "RGS9", "FOXP1", 
  "ADCY5", "ADORA2A", "TAC1",
  # Compartment markers
  "OPRM1", "EBF1", "EPHA5", "HTR2A", "RXRG", "EPHA4", "ID4", "ZFHX3", "CNTNAP2",
  # Interneuron markers
  "SST", "PVALB", "CHAT", "NPY", "NOS1", "CALB1", "CALB2",
  # Glial markers
  "GFAP", "SLC1A3", "MOG", "MBP", "PLP1", "AIF1", "TMEM119"
)

brain_with_striatal_genes <- brain_all %>%
  filter(marker %in% striatal_genes | Symbol %in% striatal_genes)

# Combine multiple sources:
# 1. Exact striatum tissue
# 2. Basal ganglia structures
# 3. Brain entries with striatal genes
# 4. Brain entries with striatal cell types
# Each pool is tagged with its source_category, which later sets marker_specificity,
# so the pool order and the anti_join chain are kept as they are.

striatal_comprehensive <- bind_rows(
  striatum_exact %>% mutate(source_category = "Exact_striatum"),
  basal_ganglia %>% 
    filter(!tissue_type %in% striatum_exact$tissue_type) %>% 
    mutate(source_category = "Basal_ganglia"),
  brain_with_striatal_genes %>% 
    anti_join(striatum_exact, by = c("marker", "cell_name")) %>%
    anti_join(basal_ganglia, by = c("marker", "cell_name")) %>%
    mutate(source_category = "Striatal_genes_in_brain"),
  msn_candidates %>%
    anti_join(striatum_exact, by = c("marker", "cell_name")) %>%
    anti_join(basal_ganglia, by = c("marker", "cell_name")) %>%
    anti_join(brain_with_striatal_genes, by = c("marker", "cell_name")) %>%
    mutate(source_category = "MSN_cell_types"),
  striatal_interneurons %>%
    anti_join(striatum_exact, by = c("marker", "cell_name")) %>%
    anti_join(basal_ganglia, by = c("marker", "cell_name")) %>%
    anti_join(brain_with_striatal_genes, by = c("marker", "cell_name")) %>%
    anti_join(msn_candidates, by = c("marker", "cell_name")) %>%
    mutate(source_category = "Striatal_interneurons")
) %>%
  distinct()

message("Candidate pool: ", nrow(striatal_comprehensive), " rows, ",
        length(unique(striatal_comprehensive$Symbol)), " genes, ",
        length(unique(striatal_comprehensive$cell_name)), " cell names, by source_category ",
        paste(names(table(striatal_comprehensive$source_category)), table(striatal_comprehensive$source_category), collapse = ", "))

# The candidate pool is written next to the database export and read back below. The
# write.csv() and read.csv() round trip is kept because the import was built on the
# column types read.csv() gives (PMID as integer, empty strings kept).
candidates_csv <- file.path(MARKERS_RAW_DIR, "databases", "cellmarker_striatal_comprehensive.csv")
write.csv(striatal_comprehensive, candidates_csv, row.names = FALSE)

# ---- 2. Import into the marker schema ----

striatal_data <- read.csv(candidates_csv)

striatal_filtered <- striatal_data %>%
  filter(marker_source %in% c("Experiment", "Single-cell sequencing"))

message("Evidence filter (Experiment, Single-cell sequencing): ", nrow(striatal_data), " -> ",
        nrow(striatal_filtered), " rows")

cellmarker2_striatal <- striatal_filtered %>%
  mutate(
    # === GENE INFO ===
    gene_symbol = toupper(ifelse(is.na(Symbol) | Symbol == "", marker, Symbol)),
    
    # === ANATOMICAL ===
    brain_region = case_when(
      grepl("striatum|nucleus accumbens|basal ganglia", tissue_type, ignore.case = TRUE) ~ "Striatum",
      TRUE ~ "Brain"
    ),
    
    brain_subregion = case_when(
      grepl("nucleus accumbens", tissue_type, ignore.case = TRUE) ~ "Nucleus accumbens",
      grepl("striatum", tissue_type, ignore.case = TRUE) ~ "Dorsal striatum",
      TRUE ~ NA_character_
    ),
    
    striatal_compartment = NA_character_,
    
    # === CELL TAXONOMY - HIERARCHICAL ===
    cell_class = case_when(
      # MSNs and projection neurons
      grepl("medium spiny|MSN|striatal.*cell|striatonigral|striatopallidal|projection.*neuron", 
            cell_name, ignore.case = TRUE) ~ "Neuron",
      # Interneurons
      grepl("interneuron|cholinergic|GABAergic.*neuron|inhibitory.*neuron|striatal.*inhibitory", 
            cell_name, ignore.case = TRUE) ~ "Neuron",
      # General neurons
      grepl("^neuron$|neural stem|neural progenitor|radial glial", 
            cell_name, ignore.case = TRUE) ~ "Neuron",
      # Astrocytes
      grepl("astrocyte|astroglial", cell_name, ignore.case = TRUE) ~ "Astrocyte",
      # Oligodendrocytes
      grepl("oligodendro", cell_name, ignore.case = TRUE) ~ "Oligodendrocyte",
      # Microglia
      grepl("microglia", cell_name, ignore.case = TRUE) ~ "Microglia",
      # Macrophages
      grepl("macrophage|monocyte", cell_name, ignore.case = TRUE) ~ "Microglia",
      # Vascular
      grepl("endothelial", cell_name, ignore.case = TRUE) ~ "Vascular",
      # Ependymal
      grepl("ependymal", cell_name, ignore.case = TRUE) ~ "Ependymal",
      # Other
      grepl("B cell|cancer|glioma|glial cell", cell_name, ignore.case = TRUE) ~ "Other",
      TRUE ~ "Unknown"
    ),
    
    cell_type = case_when(
      # MSNs
      grepl("medium spiny|MSN|striatonigral|striatopallidal|striatal.*cell", 
            cell_name, ignore.case = TRUE) ~ "MSN",
      # Interneurons
      grepl("interneuron|cholinergic.*neuron|GABAergic.*neuron|inhibitory.*neuron|striatal.*inhibitory", 
            cell_name, ignore.case = TRUE) ~ "Interneuron",
      # Astrocytes
      grepl("astrocyte", cell_name, ignore.case = TRUE) ~ "Astrocyte",
      # Oligodendrocytes
      grepl("oligodendrocyte precursor|OPC", cell_name, ignore.case = TRUE) ~ "OPC",
      grepl("oligodendro", cell_name, ignore.case = TRUE) ~ "Oligodendrocyte",
      # Microglia
      grepl("microglia", cell_name, ignore.case = TRUE) ~ "Microglia",
      # Macrophages
      grepl("macrophage|monocyte", cell_name, ignore.case = TRUE) ~ "Macrophage",
      # Endothelial
      grepl("endothelial", cell_name, ignore.case = TRUE) ~ "Endothelial cell",
      # Ependymal
      grepl("ependymal", cell_name, ignore.case = TRUE) ~ "Ependymal cell",
      # Stem/progenitor
      grepl("neural stem|neural progenitor|radial glial", cell_name, ignore.case = TRUE) ~ "Neural progenitor",
      # Generic neuron
      grepl("^neuron$", cell_name, ignore.case = TRUE) ~ "Neuron",
      # Other
      TRUE ~ cell_name
    ),
    
    cell_subtype = case_when(
      # D1 MSNs
      grepl("D1.*MSN|striatonigral", cell_name, ignore.case = TRUE) ~ "D1",
      # D2 MSNs
      grepl("D2.*MSN|striatopallidal", cell_name, ignore.case = TRUE) ~ "D2",
      # Cholinergic interneurons
      grepl("cholinergic", cell_name, ignore.case = TRUE) ~ "Chat+ interneuron",
      # Activated astrocytes
      grepl("activated.*astrocyte", cell_name, ignore.case = TRUE) ~ "Reactive",
      # Mature/myelinating oligodendrocytes
      grepl("mature|myelinating", cell_name, ignore.case = TRUE) ~ "Mature",
      # Otherwise NA
      TRUE ~ NA_character_
    ),
    
    cell_sub_subtype = NA_character_,
    
    # === FUNCTIONAL ===
    neurotransmitter = case_when(
      cell_type == "MSN" ~ "GABA",
      grepl("GABAergic|inhibitory", cell_name, ignore.case = TRUE) ~ "GABA",
      grepl("cholinergic", cell_name, ignore.case = TRUE) ~ "Acetylcholine",
      TRUE ~ NA_character_
    ),
    
    pathway = case_when(
      cell_subtype == "D1" ~ "Direct",
      cell_subtype == "D2" ~ "Indirect",
      TRUE ~ NA_character_
    ),
    
    projection_type = case_when(
      cell_subtype == "D1" ~ "Striatonigral",
      cell_subtype == "D2" ~ "Striatopallidal",
      cell_type == "MSN" ~ "Projection neuron",
      cell_type == "Interneuron" ~ "Interneuron",
      TRUE ~ NA_character_
    ),
    
    # === SOURCE INFORMATION ===
    database_source = "CellMarker_2.0",
    source_type = "database",
    source_detail = paste0("CellMarker2.0_", source_category),
    article_source = ifelse(!is.na(Title), 
                           paste0("Multiple sources (see PMID: ", PMID, ")"), 
                           "CellMarker 2.0 database"),
    PMID = as.character(PMID),
    methodology = case_when(
      !is.na(technology_seq) & technology_seq != "None" ~ technology_seq,
      marker_source == "Single-cell sequencing" ~ "Single-cell RNA-seq",
      marker_source == "Experiment" ~ "Experimental validation",
      TRUE ~ marker_source
    ),
    n_sources = 1L,
    source_organism = "Mouse",
    
    # === QUALITY & RANKING ===
    marker_confidence = case_when(
      marker_source == "Single-cell sequencing" ~ "Validated",
      marker_source == "Experiment" ~ "Validated",
      marker_source == "Review" ~ "Computational",
      TRUE ~ "Putative"
    ),
    
    marker_specificity = case_when(
      source_category == "Exact_striatum" ~ "Top10",
      source_category == "Basal_ganglia" ~ "Top50",
      source_category == "Striatal_genes_in_brain" ~ "Enriched",
      source_category == "MSN_cell_types" ~ "Top50",
      source_category == "Striatal_interneurons" ~ "Top50",
      TRUE ~ "Enriched"
    ),
    
    # === ABUNDANCE ===
    abundance_metric = NA_character_,
    abundance_value = NA_real_,
    abundance_context = "CellMarker2.0_database",
    
    # === METADATA ===
    citation_text = case_when(
      !is.na(Title) ~ paste0(
        "From CellMarker 2.0 database. ",
        "Cell type: ", cell_name, ". ",
        "Tissue: ", tissue_type, ". ",
        "Evidence: ", marker_source, ". ",
        ifelse(!is.na(PMID), paste0("PMID: ", PMID, ". "), ""),
        ifelse(!is.na(Title), paste0("Title: ", Title), "")
      ),
      TRUE ~ paste0(
        "From CellMarker 2.0 database. ",
        "Cell type: ", cell_name, ". ",
        "Tissue: ", tissue_type, ". ",
        "Evidence: ", marker_source, "."
      )
    ),
    
    notes = paste0(
      "Imported from CellMarker 2.0 database (http://bio-bigdata.hrbmu.edu.cn/CellMarker/). ",
      "Original cell_name: ", cell_name, ". ",
      "Source category: ", source_category, ". ",
      ifelse(!is.na(cellontology_id), paste0("Cell Ontology ID: ", cellontology_id, ". "), ""),
      ifelse(!is.na(uberonongology_id), paste0("UBERON ID: ", uberonongology_id, ". "), ""),
      ifelse(!is.na(year), paste0("Publication year: ", year, "."), "")
    ),
    
    date_added = as.character(Sys.Date()),
    date_modified = NA_character_,
    curator = "EK",
    is_merged = FALSE,
    source_table_id = paste0("CellMarker2_", row_number()),
    
    # === FIELDS FROM DATABASE ===
    cell_ontology_id = cellontology_id,
    
    # === EMPTY FIELDS FOR LATER ===
    gene_id_mouse = GeneID,
    gene_name = Genename,
    gene_function = NA_character_,
    molecular_function_GO = NA_character_,
    description = NA_character_,
    pig_ortholog = NA_character_,
    pig_gene_id = NA_character_,
    ortholog_confidence = NA_character_,
    detected_in_pig_rnaseq = NA,
    pig_baseMean = NA_real_,
    pig_tpm = NA_real_,
    merge_conflicts = NA_character_,
    original_row_ids = NA_character_
  ) %>%
  # Reorder columns to match template
  select(all_of(names(create_empty_marker_table())))

message("cellmarker2_striatal: ", nrow(cellmarker2_striatal), " rows, ",
        length(unique(cellmarker2_striatal$gene_symbol)), " genes before the taxonomy cleanup")

# ---- 3. Manual taxonomy cleanup ----
# The pre-cleanup table is kept as *_ORIGINAL.rds next to the cleaned one.

cellmarker2_original <- cellmarker2_striatal

problematic <- cellmarker2_original %>%
  filter(cell_class %in% c("Other", "Unknown") | 
         (cell_class == "Astrocyte" & cell_type == "Microglia"))

message("Problematic taxonomy rows (Other, Unknown, Astrocyte/Microglia): ", nrow(problematic))

cellmarker2_cleaned <- cellmarker2_original %>%
  mutate(
    # Create cleanup flag
    cleanup_action = case_when(
      # Remove B cells (immune cells, not CNS-relevant)
      grepl("B cell", cell_type, ignore.case = TRUE) ~ "REMOVE",
      # Remove Schwann cells (peripheral nervous system)
      grepl("Schwann", cell_type, ignore.case = TRUE) ~ "REMOVE",
      # Remove Cancer/Glioma/Glial cell (not specific enough)
      cell_type %in% c("Cancer cell", "Glioma cell", "Glial cell") ~ "REMOVE",
      # Reclassify Radial glia-like cell
      grepl("Radial glia", cell_type, ignore.case = TRUE) ~ "RECLASSIFY_radial_glia",
      # Fix Astrocyte misclassified as Microglia
      cell_class == "Astrocyte" & cell_type == "Microglia" ~ "RECLASSIFY_astroglial_microglial",
      TRUE ~ "KEEP"
    )
  )

# Apply reclassifications
cellmarker2_cleaned <- cellmarker2_cleaned %>%
  mutate(
    # Reclassify Radial glia-like cell
    cell_class = case_when(
      cleanup_action == "RECLASSIFY_radial_glia" ~ "Neuron",
      cleanup_action == "RECLASSIFY_astroglial_microglial" ~ "Astrocyte",
      TRUE ~ cell_class
    ),
    cell_type = case_when(
      cleanup_action == "RECLASSIFY_radial_glia" ~ "Neural progenitor",
      cleanup_action == "RECLASSIFY_astroglial_microglial" ~ "Astrocyte",
      TRUE ~ cell_type
    ),
    cell_subtype = case_when(
      cleanup_action == "RECLASSIFY_radial_glia" ~ "Radial glia",
      cleanup_action == "RECLASSIFY_astroglial_microglial" ~ NA_character_,
      TRUE ~ cell_subtype
    ),
    # Update notes
    notes = case_when(
      cleanup_action == "RECLASSIFY_radial_glia" ~ 
        paste0(notes, " Reclassified from 'Unknown/Radial glia-like cell' to 'Neuron/Neural progenitor/Radial glia'."),
      cleanup_action == "RECLASSIFY_astroglial_microglial" ~ 
        paste0(notes, " Reclassified from 'Astrocyte/Microglia' to 'Astrocyte/Astrocyte' (likely hybrid astroglial-microglial cell)."),
      TRUE ~ notes
    )
  ) %>%
  # Remove problematic entries
  filter(cleanup_action != "REMOVE")

stopifnot(!any(cellmarker2_cleaned$cell_class %in% c("Other", "Unknown")))
message("Cleanup: ", nrow(cellmarker2_original), " rows, ",
        nrow(cellmarker2_original) - nrow(cellmarker2_cleaned), " removed, ",
        sum(grepl("RECLASSIFY", cellmarker2_cleaned$cleanup_action)), " reclassified, ",
        nrow(cellmarker2_cleaned), " kept")

cellmarker2_final <- cellmarker2_cleaned %>%
  select(-cleanup_action)

save_marker_table(cellmarker2_final, "cellmarker2_striatal_comprehensive")
saveRDS(cellmarker2_original,
        file.path(INDIVIDUAL_TABLES_DIR, "cellmarker2_striatal_comprehensive_ORIGINAL.rds"))
