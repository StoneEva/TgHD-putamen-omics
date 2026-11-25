# 13_soto2023.R
#
# Soto et al. 2023 (PMID 37046092), striatal astrocyte BioID2 proteomics. Markers hand-typed
# from the main text, written to data/individual_tables/soto2023_main. No raw input.
# This chunk was missing from the main source file and was recovered from a saved copy of
# it (260129_markers_table_create_MODIFIED.Rmd L2139-L2335). That copy had been re-saved
# through a cp1252 round trip, which turned the Greek letters and dashes in the citation
# text into mojibake. The text here is the decoded original (S100β, μ-crystallin, LCK–BioID2).
# The source is excluded from the gene sets by markers_to_GSEA_lists.Rmd but stays in the
# database and counts in n_source_tables.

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

# Manual entry for Soto et al., 2023 - Striatal astrocyte proteomics (BioID2)
soto2023_main <- tribble(
  ~gene_symbol, ~cell_class, ~cell_type, ~cell_subtype, ~cell_sub_subtype, 
  ~gene_function, ~striatal_compartment, ~marker_confidence, ~citation_text,
  
  # === GENERAL ASTROCYTE MARKERS (validated by BioID2) ===
  "S100B", "Glia", "Astrocyte", "Bushy astrocyte", NA,
  "Calcium-binding protein", NA, "Validated",
  "Astro BioID2, Astro LCK–BioID2 and the proteins they biotinylated were detected only in S100β-positive bushy astrocytes, including within end feet.",
  
  "ALDH1L1", "Glia", "Astrocyte", "Striatal astrocyte", NA,
  "Aldehyde dehydrogenase", NA, "Validated",
  "We validated the expression of Crym (which encodes μ-crystallin), Mapt (which encodes microtubule-associated protein tau) and Tjp1 (which encodes the tight junction protein ZO-1) by RNAscope in astrocytes positive for both S100β and Aldh1l1 tdTomato",
  
  "CRYM", "Glia", "Astrocyte", "Striatal astrocyte", NA,
  "μ-crystallin", NA, "Validated",
  "These analyses confirmed that some of the identified proteins were enriched in astrocytes (μ-crystallin). We validated the expression of Crym (which encodes μ-crystallin), Mapt (which encodes microtubule-associated protein tau) and Tjp1 (which encodes the tight junction protein ZO-1) by RNAscope in astrocytes positive for both S100β and Aldh1l1 tdTomato",
  
  # === GLUTAMATE TRANSPORTERS (major functional markers) ===
  "SLC1A2", "Glia", "Astrocyte", "Striatal astrocyte", NA,
  "Glutamate transporter (GLT1)", NA, "Validated",
  "also known as SLC1A2, GLT1 is the major astrocyte glutamate transporter. The full list in Supplementary Table 1 includes genes that encode... membrane and cytoskeletal proteins in astrocytes (for example, Ezr, Slc1a2, Atp1a2, Kcnj10 and Rdx). Listed as top astrocyte-specific protein in multiple analyses",
  
  "SLC1A3", "Glia", "Astrocyte", "Striatal astrocyte", NA,
  "Glutamate transporter (GLAST)", NA, "Validated",
  "The top astrocyte SAPAP3 interactors were Slc1a3, Slc1a2, Slc4a4, Dstn and Arpc2",
  
  # === ION HOMEOSTASIS MARKERS ===
  "ATP1A2", "Glia", "Astrocyte", "Striatal astrocyte", NA,
  "Na+/K+ ATPase alpha-2", NA, "Validated",
  "The full list in Supplementary Table 1 includes genes that encode... membrane and cytoskeletal proteins in astrocytes (for example, Ezr, Slc1a2, Atp1a2, Kcnj10 and Rdx)",
  
  "KCNJ10", "Glia", "Astrocyte", "Striatal astrocyte", NA,
  "K+ channel (KIR4.1)", NA, "Validated",
  "KIR4.1 is a main astrocyte K+ channel. The full list in Supplementary Table 1 includes genes that encode... membrane and cytoskeletal proteins in astrocytes (for example, Ezr, Slc1a2, Atp1a2, Kcnj10 and Rdx)",
  
  "SLC4A4", "Glia", "Astrocyte", "Striatal astrocyte", NA,
  "Bicarbonate transporter", NA, "Validated",
  "Repeatedly identified in astrocyte PM proteome analyses. The top astrocyte SAPAP3 interactors were Slc1a3, Slc1a2, Slc4a4, Dstn and Arpc2",
  
  # === SUBCOMPARTMENT-SPECIFIC MARKERS ===
  "AQP4", "Glia", "Astrocyte", "Striatal astrocyte", "Endfoot-enriched",
  "Aquaporin water channel", NA, "Validated",
  "AQP4 is the water channel enriched in end feet. Known interactions, such as between Kir4.1 and AQP4, EZR and radixin, AQP4 and GLT1, CX43 and TJP1, and GLT1 and hepatic and glial cell adhesion molecule (HepaCAM), were confirmed",
  
  "EZR", "Glia", "Astrocyte", "Striatal astrocyte", "Fine process-enriched",
  "Ezrin (structural protein)", NA, "Validated",
  "EZR is a structural protein within fine processes. The full list in Supplementary Table 1 includes genes that encode... membrane and cytoskeletal proteins in astrocytes (for example, Ezr, Slc1a2, Atp1a2, Kcnj10 and Rdx). Known interactions, such as between Kir4.1 and AQP4, EZR and radixin, AQP4 and GLT1, CX43 and TJP1, and GLT1 and hepatic and glial cell adhesion molecule (HepaCAM), were confirmed",
  
  "RDX", "Glia", "Astrocyte", "Striatal astrocyte", "Fine process-enriched",
  "Radixin (structural protein)", NA, "Validated",
  "Listed among astrocyte membrane and cytoskeletal proteins. The full list in Supplementary Table 1 includes genes that encode... membrane and cytoskeletal proteins in astrocytes (for example, Ezr, Slc1a2, Atp1a2, Kcnj10 and Rdx). Known interactions, such as between Kir4.1 and AQP4, EZR and radixin, AQP4 and GLT1, CX43 and TJP1, and GLT1 and hepatic and glial cell adhesion molecule (HepaCAM), were confirmed",
  
  "GJA1", "Glia", "Astrocyte", "Striatal astrocyte", NA,
  "Connexin 43 (gap junction)", NA, "Validated",
  "CX43 is the main connexin underlying astrocyte coupling. Known interactions, such as between Kir4.1 and AQP4, EZR and radixin, AQP4 and GLT1, CX43 and TJP1, and GLT1 and hepatic and glial cell adhesion molecule (HepaCAM), were confirmed",
  
  # === CYTOSKELETAL & STRUCTURAL MARKERS ===
  "VIM", "Glia", "Astrocyte", "Striatal astrocyte", NA,
  "Vimentin (intermediate filament)", NA, "Validated",
  "Listed in astrocyte cytosol proteome (Fig. 1f)",
  
  "GFAP", "Glia", "Astrocyte", "Striatal astrocyte", NA,
  "Glial fibrillary acidic protein", NA, "Validated",
  "Used via GfaABC1D promoter for astrocyte targeting. NOTE: Known to be low in normal striatal astrocytes",
  
  # === JUNCTION & ADHESION PROTEINS ===
  "TJP1", "Glia", "Astrocyte", "Striatal astrocyte", NA,
  "Tight junction protein (ZO-1)", NA, "Validated",
  "Tjp1 (which encodes the tight junction protein ZO-1). We validated the expression of Crym (which encodes μ-crystallin), Mapt (which encodes microtubule-associated protein tau) and Tjp1 (which encodes the tight junction protein ZO-1) by RNAscope in astrocytes positive for both S100β and Aldh1l1 tdTomato. Known interactions, such as between Kir4.1 and AQP4, EZR and radixin, AQP4 and GLT1, CX43 and TJP1, and GLT1 and hepatic and glial cell adhesion molecule (HepaCAM), were confirmed",
  
  "TJP2", "Glia", "Astrocyte", "Striatal astrocyte", NA,
  "Tight junction protein 2", NA, "Validated",
  "Listed in astrocyte PM proteome",
  
  # === METABOLIC MARKERS ===
  "GLUL", "Glia", "Astrocyte", "Striatal astrocyte", NA,
  "Glutamine synthetase", NA, "Validated",
  "Listed in astrocyte proteomics data. Classic astrocyte metabolic marker",
  
  "ALDOC", "Glia", "Astrocyte", "Striatal astrocyte", NA,
  "Aldolase C", NA, "Validated",
  "Listed in astrocyte cytosol proteins",
  
  "GSTM1", "Glia", "Astrocyte", "Striatal astrocyte", NA,
  "Glutathione S-transferase mu 1", NA, "Validated",
  "Listed among astrocyte-specific proteins",
  
  "ACSL6", "Glia", "Astrocyte", "Striatal astrocyte", NA,
  "Acyl-CoA synthetase", NA, "Validated",
  "Listed in astrocyte proteomics",
  
  "MEGF10", "Glia", "Astrocyte", "Striatal astrocyte", NA,
  "Phagocytosis/homeostasis protein", NA, "Validated",
  "Shown in volcano plot of astrocyte-specific proteins. Involved in astrocyte phagocytosis",
  
  # === NOVEL FINDING: SAPAP3 IN ASTROCYTES ===
  "DLGAP3", "Glia", "Astrocyte", "Striatal astrocyte", NA,
  "SAPAP3 (postsynaptic scaffolding protein)", NA, "Validated",
  "One of these proteins was enriched in the striatum: SAPAP3 (encoded by Dlgap3). SAPAP3, which is expressed in MSNs and is associated with OCD in humans and with repetitive behaviours, was detected at similarly high levels in striatal astrocyte and neuron PM compartments. The data from proteomics, cell-specific RNA-seq, scRNA-seq, RNAscope and IHC in wild-type (WT) and SAPAP3 KO mice provide strong evidence that astrocytes express SAPAP3. CRITICAL NOTE: Traditionally considered exclusively neuronal, this study revealed unexpectedly high expression in astrocytes at protein level. Regulates actin cytoskeleton in astrocytes and relevant to OCD pathology.",
  
  # === ADDITIONAL VALIDATED MARKER ===
  "MAPT", "Glia", "Astrocyte", "Striatal astrocyte", NA,
  "Microtubule-associated protein tau", NA, "Validated",
  "We validated the expression of Crym (which encodes μ-crystallin), Mapt (which encodes microtubule-associated protein tau) and Tjp1 (which encodes the tight junction protein ZO-1) by RNAscope in astrocytes positive for both S100β and Aldh1l1 tdTomato"
  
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
    source_detail = "BioID2_proteomics_validation",
    article_source = "Soto et al., 2023",
    PMID = "37046092",
    methodology = "BioID2 proximity labeling; proteomics; RNAscope; IHC; RNA-seq; subcompartment-specific",
    n_sources = 1L,
    source_organism = "Mouse",
    
    # === AUTO-FILL METADATA ===
    date_added = as.character(Sys.Date()),
    date_modified = NA_character_,
    curator = "EK",
    is_merged = FALSE,
    source_table_id = paste0("Soto2023_main_", row_number()),
    
    # === EMPTY FIELDS FOR LATER ===
    gene_id_mouse = NA_character_,
    gene_name = NA_character_,
    molecular_function_GO = NA_character_,
    description = NA_character_,
    cell_ontology_id = NA_character_,
    marker_specificity = case_when(
      gene_symbol == "CRYM" ~ "Striatum-enriched",
      gene_symbol %in% c("S100B", "ALDH1L1", "GLUL") ~ "Pan-astrocyte",
      gene_symbol %in% c("SLC1A2", "SLC1A3") ~ "Major functional (glutamate)",
      gene_symbol %in% c("KCNJ10", "ATP1A2") ~ "Ion homeostasis",
      gene_symbol == "AQP4" ~ "Subcellular (endfeet)",
      gene_symbol %in% c("EZR", "RDX") ~ "Subcellular (fine processes)",
      gene_symbol == "GJA1" ~ "Astrocyte-astrocyte coupling",
      gene_symbol == "DLGAP3" ~ "Novel astrocyte marker (protein-validated)",
      TRUE ~ "General astrocyte"
    ),
    abundance_metric = "BioID2_protein_enrichment",
    abundance_value = NA_real_,
    abundance_context = "Soto2023_striatal_astrocyte_proteome",
    pig_ortholog = NA_character_,
    pig_gene_id = NA_character_,
    ortholog_confidence = NA_character_,
    detected_in_pig_rnaseq = NA,
    pig_baseMean = NA_real_,
    pig_tpm = NA_real_,
    notes = case_when(
      gene_symbol == "DLGAP3" ~ "MAJOR FINDING: Traditionally considered neuronal, detected at similarly high levels in astrocytes. Regulates actin cytoskeleton. Relevant to OCD pathology.",
      gene_symbol == "GFAP" ~ "Known to be low in normal striatal astrocytes",
      gene_symbol %in% c("AQP4", "KCNJ10", "SLC1A2", "GJA1", "TJP1") ~ "Validated protein-protein interaction in astrocyte subcompartments",
      gene_symbol %in% c("SLC1A3", "SLC4A4") ~ "Top SAPAP3 interactors in astrocytes",
      TRUE ~ "Protein-level validation via BioID2"
    ),
    merge_conflicts = NA_character_,
    original_row_ids = NA_character_
  ) %>%
  # Reorder columns to match template
  select(all_of(names(create_empty_marker_table())))

save_marker_table(soto2023_main, "soto2023_main")
