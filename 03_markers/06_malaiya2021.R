# 06_malaiya2021.R
#
# Malaiya et al. 2021 (PMID 34031253), snRNA-seq of 14 to 15 month HttQ175/+ striatum.
# Three tables, written to data/individual_tables/:
#   malaiya2021_main_text_manual   markers hand-typed from the Results and Discussion
#   malaiya2021_s1_marker_genes    Extended Data Fig 1-1, cell type markers (FDR <= 0.05)
#   malaiya2021_s2_genie3_tfs      Extended Data Fig 2-1, GENIE3 TF regulons per cell type
# Raw inputs: data/raw/articles/Malaya2021/Malaiya2021_S1.xlsx and Malaiya2021_S2.xlsx.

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

# ---- 1. Main text markers ----

# Create manual marker table
malaiya2021_main <- tibble::tribble(
  ~gene_symbol, ~cell_class, ~cell_type, ~cell_subtype, ~citation_text, ~notes,
  
  # ========== MSN MARKERS - GENERAL ==========
  "PPP1R1B", "Neuron", "MSN", NA_character_,
  "top genes downregulated in MSNs included MSN marker genes such as Ppp1r1b, Pde10a, and Rgs9",
  "DARPP-32. Top downregulated MSN marker. Pan-MSN marker.",
  
  "PDE10A", "Neuron", "MSN", NA_character_,
  "top genes downregulated in MSNs included MSN marker genes such as Ppp1r1b, Pde10a, and Rgs9; Genes with the lowest p values included Pde10a, Rgs9, Wnt8b, Trank1, Scn4b, Rap1gap, Pde1b, Ptpn5, Adcy5, Atp2b1, and Arpp21",
  "Phosphodiesterase 10A. Most significant MSN DEG. Pan-MSN marker.",
  
  "RGS9", "Neuron", "MSN", NA_character_,
  "top genes downregulated in MSNs included MSN marker genes such as Ppp1r1b, Pde10a, and Rgs9; Genes with the lowest p values included Pde10a, Rgs9, Wnt8b, Trank1, Scn4b, Rap1gap, Pde1b, Ptpn5, Adcy5, Atp2b1, and Arpp21",
  "Regulator of G-protein signaling 9. Top MSN DEG. Pan-MSN marker.",
  
  "WNT8B", "Neuron", "MSN", NA_character_,
  "Genes with the lowest p values included Pde10a, Rgs9, Wnt8b, Trank1, Scn4b, Rap1gap, Pde1b, Ptpn5, Adcy5, Atp2b1, and Arpp21, all of which are also among the strongest and most-consistently observed DEGs from previous studies in bulk tissue",
  "Wnt family member 8B. Consistent MSN DEG across studies.",
  
  "TRANK1", "Neuron", "MSN", NA_character_,
  "Genes with the lowest p values included Pde10a, Rgs9, Wnt8b, Trank1, Scn4b, Rap1gap, Pde1b, Ptpn5, Adcy5, Atp2b1, and Arpp21, all of which are also among the strongest and most-consistently observed DEGs from previous studies in bulk tissue",
  "Tetratricopeptide repeat and ankyrin repeat containing 1. Consistent MSN DEG.",
  
  "SCN4B", "Neuron", "MSN", NA_character_,
  "Genes with the lowest p values included Pde10a, Rgs9, Wnt8b, Trank1, Scn4b, Rap1gap, Pde1b, Ptpn5, Adcy5, Atp2b1, and Arpp21, all of which are also among the strongest and most-consistently observed DEGs from previous studies in bulk tissue",
  "Sodium voltage-gated channel beta subunit 4. Consistent MSN DEG.",
  
  "RAP1GAP", "Neuron", "MSN", NA_character_,
  "Genes with the lowest p values included Pde10a, Rgs9, Wnt8b, Trank1, Scn4b, Rap1gap, Pde1b, Ptpn5, Adcy5, Atp2b1, and Arpp21, all of which are also among the strongest and most-consistently observed DEGs from previous studies in bulk tissue",
  "RAP1 GTPase activating protein. Consistent MSN DEG.",
  
  "PDE1B", "Neuron", "MSN", NA_character_,
  "Genes with the lowest p values included Pde10a, Rgs9, Wnt8b, Trank1, Scn4b, Rap1gap, Pde1b, Ptpn5, Adcy5, Atp2b1, and Arpp21, all of which are also among the strongest and most-consistently observed DEGs from previous studies in bulk tissue",
  "Phosphodiesterase 1B. Consistent MSN DEG.",
  
  "PTPN5", "Neuron", "MSN", NA_character_,
  "Genes with the lowest p values included Pde10a, Rgs9, Wnt8b, Trank1, Scn4b, Rap1gap, Pde1b, Ptpn5, Adcy5, Atp2b1, and Arpp21, all of which are also among the strongest and most-consistently observed DEGs from previous studies in bulk tissue",
  "Protein tyrosine phosphatase non-receptor type 5. Consistent MSN DEG.",
  
  "ADCY5", "Neuron", "MSN", NA_character_,
  "Genes with the lowest p values included Pde10a, Rgs9, Wnt8b, Trank1, Scn4b, Rap1gap, Pde1b, Ptpn5, Adcy5, Atp2b1, and Arpp21, all of which are also among the strongest and most-consistently observed DEGs from previous studies in bulk tissue",
  "Adenylate cyclase 5. Consistent MSN DEG.",
  
  "ATP2B1", "Neuron", "MSN", NA_character_,
  "Genes with the lowest p values included Pde10a, Rgs9, Wnt8b, Trank1, Scn4b, Rap1gap, Pde1b, Ptpn5, Adcy5, Atp2b1, and Arpp21, all of which are also among the strongest and most-consistently observed DEGs from previous studies in bulk tissue",
  "ATPase plasma membrane Ca2+ transporting 1. Consistent MSN DEG.",
  
  "ARPP21", "Neuron", "MSN", NA_character_,
  "Genes with the lowest p values included Pde10a, Rgs9, Wnt8b, Trank1, Scn4b, Rap1gap, Pde1b, Ptpn5, Adcy5, Atp2b1, and Arpp21, all of which are also among the strongest and most-consistently observed DEGs from previous studies in bulk tissue",
  "cAMP-regulated phosphoprotein 21. Consistent MSN DEG.",
  
  # ========== MSN TRANSCRIPTION FACTORS ==========
  "FOXP1", "Neuron", "MSN", NA_character_,
  "Notably, our gene regulatory network model predicted that many of these cell identity modules are regulated by canonical cell type-specific hub transcription factors, such as FOXP1 in M12, SOX9 in M11, MYRF in M13, and NKX2.1 in M65 (Fig. 7A,C), which are required for the development of MSNs, astrocytes, oligodendrocytes, and interneurons, respectively",
  "Hub transcription factor for MSN identity (Module M12). FOXP1 regulon downregulated in MSNs, upregulated in glia in HD.",
  
  # ========== D1 MSN MARKERS ==========
  "DRD1", "Neuron", "MSN", "D1",
  "Referenced in Figure 1C caption: Dot plot showing marker genes for D1 versus D2 MSN subtypes",
  "Dopamine receptor D1. Canonical D1 MSN marker. Direct pathway.",
  
  "EBF1", "Neuron", "MSN", "D1",
  "Markers of MSNs in the matrix versus patch compartments in mouse striatum included Ebf1 and Oprm1 (Lobo et al., 2008; Märtin et al., 2019)",
  "Early B-cell factor 1. Matrix compartment marker. Enriched in D1 MSNs.",
  
  # ========== D2 MSN MARKERS ==========
  "DRD2", "Neuron", "MSN", "D2",
  "Referenced in Figure 1C caption: Dot plot showing marker genes for D1 versus D2 MSN subtypes",
  "Dopamine receptor D2. Canonical D2 MSN marker. Indirect pathway.",
  
  "PENK", "Neuron", "MSN", "D2",
  "This has been attributed to the selective atrophy and early loss of D2 MSNs, revealed by the preferential loss of enkephalin-containing fibers across disease severity (Sapp et al., 1995; André et al., 2011; Deng et al., 2013)",
  "Proenkephalin. Enkephalin is classic D2 MSN marker. Preferentially lost in HD.",
  
  # ========== STRIOSOME/MATRIX MARKERS ==========
  "OPRM1", "Neuron", "MSN", NA_character_,
  "Markers of MSNs in the matrix versus patch compartments in mouse striatum included Ebf1 and Oprm1 (Lobo et al., 2008; Märtin et al., 2019)",
  "Opioid receptor mu 1. Striosome/patch compartment marker.",
  
  # ========== ECCENTRIC MSN MARKERS ==========
  # Note: Specific markers not listed in main text, but cell type identified
  
  # ========== ASTROCYTE MARKERS - GENERAL ==========
  "SLC1A3", "Astrocyte", "Astrocyte", NA_character_,
  "Expression of marker genes for all astrocytes (Slc1a3), pan-reactive astrocytes (Gfap), A1 reactive astrocytes (H2-D1), and A2 reactive astrocytes (Tm4sf1) (Figure 3 caption)",
  "Solute carrier family 1 member 3. GLAST. Pan-astrocyte marker.",
  
  "HES5", "Astrocyte", "Astrocyte", NA_character_,
  "Genes downregulated in astrocytes were enriched for astrocyte marker genes (astrocyte marker genes (p = 1.11e-212), including Hes5, Gjb6, and Ddhd1",
  "Hes family bHLH transcription factor 5. Astrocyte marker, downregulated in HD.",
  
  "GJB6", "Astrocyte", "Astrocyte", NA_character_,
  "Genes downregulated in astrocytes were enriched for astrocyte marker genes (astrocyte marker genes (p = 1.11e-212), including Hes5, Gjb6, and Ddhd1",
  "Gap junction protein beta 6. Connexin-30. Astrocyte marker, downregulated in HD.",
  
  "DDHD1", "Astrocyte", "Astrocyte", NA_character_,
  "Genes downregulated in astrocytes were enriched for astrocyte marker genes (astrocyte marker genes (p = 1.11e-212), including Hes5, Gjb6, and Ddhd1",
  "DDHD domain containing 1. Astrocyte marker, downregulated in HD.",
  
  "SOX9", "Astrocyte", "Astrocyte", NA_character_,
  "Notably, our gene regulatory network model predicted that many of these cell identity modules are regulated by canonical cell type-specific hub transcription factors, such as FOXP1 in M12, SOX9 in M11, MYRF in M13, and NKX2.1 in M65 (Fig. 7A,C), which are required for the development of MSNs, astrocytes, oligodendrocytes, and interneurons, respectively",
  "SRY-box transcription factor 9. Hub TF for astrocyte identity (Module M11). SOX9 regulon downregulated in astrocytes in HD.",
  
  # ========== ASTROCYTE MARKERS - REACTIVE ==========
  "GFAP", "Astrocyte", "Astrocyte", "Reactive",
  "Expression of marker genes for all astrocytes (Slc1a3), pan-reactive astrocytes (Gfap), A1 reactive astrocytes (H2-D1), and A2 reactive astrocytes (Tm4sf1); revealing a cluster of 134 reactive astrocytes, enriched for pan-reactive markers such as Gfap (p = 3.6e-14) and Vim (p = 1.2e-9)",
  "Glial fibrillary acidic protein. Pan-reactive astrocyte marker. Increased in HttQ175/+ mice.",
  
  "VIM", "Astrocyte", "Astrocyte", "Reactive",
  "revealing a cluster of 134 reactive astrocytes, enriched for pan-reactive markers such as Gfap (p = 3.6e-14) and Vim (p = 1.2e-9)",
  "Vimentin. Pan-reactive astrocyte marker. Intermediate filament protein.",
  
  "H2-D1", "Astrocyte", "Astrocyte", "A1 neurotoxic",
  "Expression of marker genes for all astrocytes (Slc1a3), pan-reactive astrocytes (Gfap), A1 reactive astrocytes (H2-D1), and A2 reactive astrocytes (Tm4sf1); Many reactive astrocytes expressed markers of the 'A1' neurotoxic subtype (e.g., H2-D1, p = 1.2e-8)",
  "Histocompatibility 2, D region locus 1. A1 neurotoxic reactive astrocyte marker. Also broadly upregulated across cell types in HD.",
  
  "TM4SF1", "Astrocyte", "Astrocyte", "A2 neuroprotective",
  "Expression of marker genes for all astrocytes (Slc1a3), pan-reactive astrocytes (Gfap), A1 reactive astrocytes (H2-D1), and A2 reactive astrocytes (Tm4sf1)",
  "Transmembrane 4 L six family member 1. A2 neuroprotective reactive astrocyte marker.",
  
  # ========== OLIGODENDROCYTE MARKERS ==========
  "MOG", "Oligodendrocyte", "Oligodendrocyte", NA_character_,
  "And genes downregulated in oligodendrocytes were enriched for oligodendrocyte-specific genes (p = 3.32e-155), including Mog, Gjb1, and Cldn11",
  "Myelin oligodendrocyte glycoprotein. Classic oligodendrocyte/myelin marker. Downregulated in HD.",
  
  "GJB1", "Oligodendrocyte", "Oligodendrocyte", NA_character_,
  "And genes downregulated in oligodendrocytes were enriched for oligodendrocyte-specific genes (p = 3.32e-155), including Mog, Gjb1, and Cldn11",
  "Gap junction protein beta 1. Connexin-32. Oligodendrocyte marker. Downregulated in HD.",
  
  "CLDN11", "Oligodendrocyte", "Oligodendrocyte", NA_character_,
  "And genes downregulated in oligodendrocytes were enriched for oligodendrocyte-specific genes (p = 3.32e-155), including Mog, Gjb1, and Cldn11",
  "Claudin 11. Tight junction protein in myelin. Oligodendrocyte marker. Downregulated in HD.",
  
  "MYRF", "Oligodendrocyte", "Oligodendrocyte", NA_character_,
  "Notably, our gene regulatory network model predicted that many of these cell identity modules are regulated by canonical cell type-specific hub transcription factors, such as FOXP1 in M12, SOX9 in M11, MYRF in M13, and NKX2.1 in M65 (Fig. 7A,C), which are required for the development of MSNs, astrocytes, oligodendrocytes, and interneurons, respectively",
  "Myelin regulatory factor. Hub TF for oligodendrocyte identity (Module M13). MYRF regulon downregulated in oligodendrocytes in HD.",
  
  # ========== INTERNEURON MARKERS - SST ==========
  "SST", "Neuron", "Interneuron", "SST+ interneuron",
  "Mentioned as cell type '288 Sst+ interneurons' in results section",
  "Somatostatin. Marker of SST+ GABAergic interneurons.",
  
  # ========== INTERNEURON MARKERS - PVALB ==========
  "PVALB", "Neuron", "Interneuron", "Pvalb+ interneuron",
  "Mentioned as cell type '120 Pvalb+ interneurons' in results section",
  "Parvalbumin. Marker of Pvalb+ GABAergic interneurons (fast-spiking).",
  
  "NKX2-1", "Neuron", "Interneuron", "Pvalb+ interneuron",
  "Notably, our gene regulatory network model predicted that many of these cell identity modules are regulated by canonical cell type-specific hub transcription factors, such as FOXP1 in M12, SOX9 in M11, MYRF in M13, and NKX2.1 in M65 (Fig. 7A,C), which are required for the development of MSNs, astrocytes, oligodendrocytes, and interneurons, respectively",
  "NK2 homeobox 1. Hub TF for Pvalb interneuron identity (Module M65). Required for interneuron development.",
  
  # ========== INTERNEURON MARKERS - CHAT ==========
  "CHAT", "Neuron", "Interneuron", "Chat+ interneuron",
  "Mentioned as cell type '73 Chat+ interneurons' in results section",
  "Choline O-acetyltransferase. Marker of cholinergic interneurons.",
  
  # ========== BROADLY UPREGULATED IN HD (INFLAMMATION) ==========
  "CSF2RA", "Multiple", NA_character_, NA_character_,
  "Thirty genes were upregulated (FDR < 0.05) in five distinct cell types. These included inflammation-related genes such as colony stimulating factor 2 receptor subunit a (Csf2ra), histocompatibility 2, D region locus 1 (H2-D1), and myocardial infarction associated transcript (Miat)",
  "Colony stimulating factor 2 receptor alpha. Inflammation marker. Upregulated across 5+ cell types in HD.",
  
  "MIAT", "Multiple", NA_character_, NA_character_,
  "Thirty genes were upregulated (FDR < 0.05) in five distinct cell types. These included inflammation-related genes such as colony stimulating factor 2 receptor subunit a (Csf2ra), histocompatibility 2, D region locus 1 (H2-D1), and myocardial infarction associated transcript (Miat)",
  "Myocardial infarction associated transcript. lncRNA. Upregulated across 5+ cell types in HD.",
  
  # ========== BROADLY UPREGULATED IN HD (SYNAPTIC) ==========
  "GABRA1", "Multiple", NA_character_, NA_character_,
  "However, broadly upregulated genes also included genes that are not typically associated with inflammation, including synaptic genes like the GABA_A receptor α 1 subunit (Gabra1) and the voltage-gated sodium channel α 9 subunit (Scn9a)",
  "GABA A receptor alpha 1. Synaptic gene. Upregulated across multiple cell types in HD (non-inflammatory).",
  
  "SCN9A", "Multiple", NA_character_, NA_character_,
  "However, broadly upregulated genes also included genes that are not typically associated with inflammation, including synaptic genes like the GABA_A receptor α 1 subunit (Gabra1) and the voltage-gated sodium channel α 9 subunit (Scn9a)",
  "Sodium voltage-gated channel alpha subunit 9. Synaptic gene. Upregulated across multiple cell types in HD (non-inflammatory)."
  
) %>%
  mutate(
    # === ANATOMICAL ===
    brain_region = "Striatum",
    brain_subregion = NA_character_,
    striatal_compartment = case_when(
      gene_symbol == "OPRM1" ~ "Striosome",
      gene_symbol == "EBF1" ~ "Matrix",
      TRUE ~ NA_character_
    ),
    
    # === FUNCTIONAL ===
    neurotransmitter = case_when(
      cell_type == "MSN" ~ "GABA",
      cell_type == "Interneuron" ~ "GABA",
      gene_symbol == "CHAT" ~ "Acetylcholine",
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
      cell_type == "MSN" & is.na(cell_subtype) ~ "Projection neuron",
      cell_type == "Interneuron" ~ "Interneuron",
      TRUE ~ NA_character_
    ),
    
    # === SOURCE INFORMATION ===
    database_source = "Literature_curated",
    source_type = "main_text",
    source_detail = "manually_extracted_from_results_discussion",
    article_source = "Malaiya et al., 2021",
    PMID = "34031253",
    methodology = "snRNA-seq (10x Chromium v3); 14-15mo HttQ175/+ mice; 4524 cells; manual curation",
    n_sources = 1L,
    source_organism = "Mouse",
    
    # === QUALITY ===
    marker_confidence = case_when(
      gene_symbol %in% c("DRD1", "DRD2", "PENK", "GFAP", "MOG", "SST", "PVALB", "CHAT") ~ "Validated",
      gene_symbol %in% c("FOXP1", "SOX9", "MYRF", "NKX2-1", "EBF1") ~ "Validated",
      gene_symbol %in% c("PPP1R1B", "PDE10A", "RGS9", "SLC1A3") ~ "Validated",
      TRUE ~ "Computational"
    ),
    
    marker_specificity = case_when(
      gene_symbol %in% c("DRD1", "DRD2", "PENK", "SST", "PVALB", "CHAT", "GFAP", "MOG") ~ "Top5",
      gene_symbol %in% c("PPP1R1B", "PDE10A", "RGS9", "FOXP1", "SOX9", "MYRF") ~ "Top10",
      TRUE ~ "Enriched"
    ),
    
    # === ABUNDANCE ===
    abundance_metric = NA_character_,
    abundance_value = NA_real_,
    abundance_context = "Malaiya2021_main_text",
    
    # === METADATA ===
    date_added = as.character(Sys.Date()),
    date_modified = NA_character_,
    curator = "EK",
    is_merged = FALSE,
    source_table_id = paste0("Malaiya2021_main_", row_number()),
    
    # === EMPTY FIELDS FOR LATER ===
    gene_id_mouse = NA_character_,
    gene_name = NA_character_,
    gene_function = case_when(
      gene_symbol %in% c("FOXP1", "SOX9", "MYRF", "NKX2-1", "EBF1") ~ "Transcription factor",
      TRUE ~ NA_character_
    ),
    molecular_function_GO = case_when(
      gene_symbol %in% c("FOXP1", "SOX9", "MYRF", "NKX2-1", "EBF1") ~ "DNA-binding transcription factor activity",
      TRUE ~ NA_character_
    ),
    description = NA_character_,
    cell_ontology_id = NA_character_,
    pig_ortholog = NA_character_,
    pig_gene_id = NA_character_,
    ortholog_confidence = NA_character_,
    detected_in_pig_rnaseq = NA,
    pig_baseMean = NA_real_,
    pig_tpm = NA_real_,
    merge_conflicts = NA_character_,
    original_row_ids = NA_character_,
    cell_sub_subtype = NA_character_
  ) %>%
  # Reorder columns to match template
  select(all_of(names(create_empty_marker_table())))

save_marker_table(malaiya2021_main, "malaiya2021_main_text_manual")

# ---- 2. Extended Data Fig 1-1, cell type marker genes ----
# The raw folder is spelt Malaya2021 on disk while the files inside are Malaiya2021_*.

s1_path <- file.path(MARKERS_RAW_DIR, "articles", "Malaya2021", "Malaiya2021_S1.xlsx")
s1_markers_raw <- read_required(s1_path, producer = RAW_INPUT_NOTE, reader = read_excel, sheet = "Marker Genes")

# FILTER OUT: Removed Nuclei and non-significant markers
s1_markers_filtered <- s1_markers_raw %>%
  filter(
    `Cell Type` != "Removed Nuclei",  # Exclude removed nuclei
    `adj. P-Val` <= 0.05               # Only significant markers
  )

message("Malaiya S1: ", nrow(s1_markers_raw), " rows in file, ",
        sum(s1_markers_raw$`Cell Type` == "Removed Nuclei"), " Removed Nuclei and ",
        sum(s1_markers_raw$`adj. P-Val` > 0.05), " non-significant rows dropped, ",
        nrow(s1_markers_filtered), " kept")

# Process and standardize markers
malaiya2021_s1_markers <- s1_markers_filtered %>%
  # Add ranking within each cell type
  group_by(`Cell Type`) %>%
  arrange(desc(`logFC Cell Type vs. Other`)) %>%
  mutate(
    rank_in_celltype = row_number(),
    total_markers_in_celltype = n()
  ) %>%
  ungroup() %>%
  mutate(
    # === GENE INFO ===
    gene_symbol = toupper(Gene),
    
    # === ANATOMICAL ===
    brain_region = "Striatum",
    brain_subregion = NA_character_,
    striatal_compartment = case_when(
      grepl("Patch|Striosome", `Cell Type`, ignore.case = TRUE) ~ "Striosome",
      grepl("Matrix", `Cell Type`, ignore.case = TRUE) ~ "Matrix",
      TRUE ~ NA_character_
    ),
    
    # === CELL TAXONOMY - HIERARCHICAL ===
    cell_class = case_when(
      grepl("MSN|Canonical|Eccentric|Unknown", `Cell Type`, ignore.case = TRUE) ~ "Neuron",
      grepl("IN-", `Cell Type`, ignore.case = TRUE) ~ "Neuron",
      grepl("Astrocyte", `Cell Type`, ignore.case = TRUE) ~ "Astrocyte",
      grepl("Oligodendrocyte", `Cell Type`, ignore.case = TRUE) ~ "Oligodendrocyte",
      grepl("Microglia", `Cell Type`, ignore.case = TRUE) ~ "Microglia",
      grepl("Endothelial", `Cell Type`, ignore.case = TRUE) ~ "Vascular",
      grepl("Polydendrocyte", `Cell Type`, ignore.case = TRUE) ~ "Oligodendrocyte",
      TRUE ~ NA_character_
    ),
    
    # HIERARCHICAL: cell_type (broad) -> cell_subtype (specific) -> cell_sub_subtype (if exists)
    cell_type = case_when(
      grepl("MSN", `Cell Type`, ignore.case = TRUE) ~ "MSN",
      grepl("IN-", `Cell Type`, ignore.case = TRUE) ~ "Interneuron",
      grepl("Astrocyte", `Cell Type`, ignore.case = TRUE) ~ "Astrocyte",
      grepl("Oligodendrocyte", `Cell Type`, ignore.case = TRUE) ~ "Oligodendrocyte",
      grepl("Microglia", `Cell Type`, ignore.case = TRUE) ~ "Microglia",
      grepl("Endothelial", `Cell Type`, ignore.case = TRUE) ~ "Endothelial cell",
      grepl("Polydendrocyte", `Cell Type`, ignore.case = TRUE) ~ "Polydendrocyte",
      TRUE ~ NA_character_
    ),
    
    cell_subtype = case_when(
      `Cell Type` == "D1.MSN" ~ "D1",
      `Cell Type` == "D2.MSN" ~ "D2",
      `Cell Type` == "Canonical MSNs" ~ "Canonical",
      `Cell Type` == "Eccentric MSNs" ~ "Eccentric",
      `Cell Type` == "Unknown.MSN" ~ "Unknown",
      `Cell Type` == "IN-Sst" ~ "SST+ interneuron",
      `Cell Type` == "IN-Pvalb" ~ "Pvalb+ interneuron",
      `Cell Type` == "IN-Chat" ~ "Chat+ interneuron",
      TRUE ~ NA_character_
    ),
    
    cell_sub_subtype = NA_character_,  # Not provided in this dataset
    
    # === FUNCTIONAL ===
    neurotransmitter = case_when(
      cell_type == "MSN" ~ "GABA",
      cell_type == "Interneuron" ~ "GABA",
      TRUE ~ NA_character_
    ),
    
    pathway = case_when(
      `Cell Type` == "D1.MSN" ~ "Direct",
      `Cell Type` == "D2.MSN" ~ "Indirect",
      TRUE ~ NA_character_
    ),
    
    projection_type = case_when(
      `Cell Type` == "D1.MSN" ~ "Striatonigral",
      `Cell Type` == "D2.MSN" ~ "Striatopallidal",
      grepl("MSN", `Cell Type`, ignore.case = TRUE) ~ "Projection neuron",
      grepl("IN-", `Cell Type`, ignore.case = TRUE) ~ "Interneuron",
      TRUE ~ NA_character_
    ),
    
    # === SOURCE INFORMATION ===
    database_source = "Literature_curated",
    source_type = "supplementary_table",
    source_detail = "Extended_Data_Fig1-1_MarkerGenes",
    article_source = "Malaiya et al., 2021",
    PMID = "34031253",
    methodology = "snRNA-seq (10x Chromium v3); 14-15mo HttQ175/+ mice; Seurat v3.0; Wilcoxon rank-sum",
    n_sources = 1L,
    source_organism = "Mouse",
    
    # === QUALITY & RANKING ===
    marker_specificity = rank_specificity(rank_in_celltype, cuts = c(Top5 = 5, Top10 = 10, Top50 = 50)),
    
    marker_confidence = case_when(
      `adj. P-Val` < 0.001 & `logFC Cell Type vs. Other` > 2 ~ "Validated",
      `adj. P-Val` < 0.01 & `logFC Cell Type vs. Other` > 1 ~ "Computational",
      TRUE ~ "Putative"
    ),
    
    # === ABUNDANCE ===
    abundance_metric = "pct_expression",
    abundance_value = `% Non-Zero in Cell Type`,
    abundance_context = "Malaiya2021_snRNAseq_14-15mo_HttQ175",
    
    # === METADATA ===
    citation_text = paste0(
      "Cell type marker (rank ", rank_in_celltype, " of ", total_markers_in_celltype, "). ",
      "log2FC = ", round(`logFC Cell Type vs. Other`, 3), "; ",
      "expressed in ", round(`% Non-Zero in Cell Type` * 100, 1), "% of ", 
      `Cell Type`, " cells vs ", round(`% Non-Zero in Other Cell Types` * 100, 1), 
      "% of other cells; ",
      "FDR = ", format.pval(`adj. P-Val`, digits = 3)
    ),
    
    notes = paste0(
      "From Extended Data Figure 1-1 (Marker Genes sheet). ",
      "snRNA-seq of 14-15mo HttQ175/+ vs Htt+/+ mice (n=4/genotype; 4524 high-quality cells). ",
      "Original cell type: ", `Cell Type`, ". ",
      "Cluster: ", cluster, ". ",
      "Filtered: FDR ≤ 0.05."
    ),
    
    date_added = as.character(Sys.Date()),
    date_modified = NA_character_,
    curator = "EK",
    is_merged = FALSE,
    source_table_id = paste0("Malaiya2021_S1_", cluster, "_", Gene),
    
    # === EMPTY FIELDS FOR LATER ===
    gene_id_mouse = NA_character_,
    gene_name = NA_character_,
    gene_function = NA_character_,
    molecular_function_GO = NA_character_,
    description = NA_character_,
    cell_ontology_id = NA_character_,
    pig_ortholog = NA_character_,
    pig_gene_id = NA_character_,
    ortholog_confidence = NA_character_,
    detected_in_pig_rnaseq = NA,
    pig_baseMean = NA_real_,
    pig_tpm = NA_real_,
    merge_conflicts = NA_character_,
    original_row_ids = NA_character_
  ) %>%
  select(-Gene, -`Cell Type`, -`% Non-Zero in Cell Type`, 
         -`% Non-Zero in Other Cell Types`, -`logFC Cell Type vs. Other`,
         -`P-Value`, -`adj. P-Val`, -cluster, -rank_in_celltype, 
         -total_markers_in_celltype) %>%
  select(all_of(names(create_empty_marker_table())))

save_marker_table(malaiya2021_s1_markers, "malaiya2021_s1_marker_genes")

# ---- 3. Extended Data Fig 2-1, GENIE3 transcription factor regulons ----

s2_path <- file.path(MARKERS_RAW_DIR, "articles", "Malaya2021", "Malaiya2021_S2.xlsx")
s2_genie3_raw <- read_required(s2_path, producer = RAW_INPUT_NOTE, reader = read_excel, sheet = "GENIE3")

message("Malaiya S2: ", nrow(s2_genie3_raw), " TF by cell type pairs, ",
        length(unique(s2_genie3_raw$TF)), " TFs, ", length(unique(s2_genie3_raw$`Cell Type`)), " cell types")

# Process TF regulons
malaiya2021_s2_tfs <- s2_genie3_raw %>%
  # Add ranking within each cell type
  group_by(`Cell Type`) %>%
  arrange(FDR) %>%
  mutate(
    rank_in_celltype = row_number(),
    total_tfs_in_celltype = n()
  ) %>%
  ungroup() %>%
  mutate(
    # === GENE INFO ===
    gene_symbol = toupper(TF),
    
    # === ANATOMICAL ===
    brain_region = "Striatum",
    brain_subregion = NA_character_,
    striatal_compartment = NA_character_,
    
    # === CELL TAXONOMY - HIERARCHICAL ===
    cell_class = case_when(
      grepl("MSN", `Cell Type`, ignore.case = TRUE) ~ "Neuron",
      grepl("IN-", `Cell Type`, ignore.case = TRUE) ~ "Neuron",
      grepl("Astrocyte", `Cell Type`, ignore.case = TRUE) ~ "Astrocyte",
      grepl("Oligodendrocyte", `Cell Type`, ignore.case = TRUE) ~ "Oligodendrocyte",
      grepl("Microglia", `Cell Type`, ignore.case = TRUE) ~ "Microglia",
      grepl("Endothelial", `Cell Type`, ignore.case = TRUE) ~ "Vascular",
      grepl("Polydendrocyte", `Cell Type`, ignore.case = TRUE) ~ "Oligodendrocyte",
      TRUE ~ NA_character_
    ),
    
    cell_type = case_when(
      grepl("MSN", `Cell Type`, ignore.case = TRUE) ~ "MSN",
      grepl("IN-", `Cell Type`, ignore.case = TRUE) ~ "Interneuron",
      grepl("Astrocyte", `Cell Type`, ignore.case = TRUE) ~ "Astrocyte",
      grepl("Oligodendrocyte", `Cell Type`, ignore.case = TRUE) ~ "Oligodendrocyte",
      grepl("Microglia", `Cell Type`, ignore.case = TRUE) ~ "Microglia",
      grepl("Endothelial", `Cell Type`, ignore.case = TRUE) ~ "Endothelial cell",
      grepl("Polydendrocyte", `Cell Type`, ignore.case = TRUE) ~ "Polydendrocyte",
      TRUE ~ NA_character_
    ),
    
    cell_subtype = case_when(
      `Cell Type` == "D1.MSN" ~ "D1",
      `Cell Type` == "D2.MSN" ~ "D2",
      `Cell Type` == "Eccentric MSNs" ~ "Eccentric",
      `Cell Type` == "Unknown.MSN" ~ "Unknown",
      `Cell Type` == "IN-Sst" ~ "SST+ interneuron",
      `Cell Type` == "IN-Pnoc/Pvalb" ~ "Pvalb+ interneuron",
      `Cell Type` == "IN-Chat" ~ "Chat+ interneuron",
      TRUE ~ NA_character_
    ),
    
    cell_sub_subtype = NA_character_,
    
    # === FUNCTIONAL ===
    neurotransmitter = NA_character_,
    pathway = case_when(
      `Cell Type` == "D1.MSN" ~ "Direct",
      `Cell Type` == "D2.MSN" ~ "Indirect",
      TRUE ~ NA_character_
    ),
    projection_type = NA_character_,
    
    # === SOURCE INFORMATION ===
    database_source = "Literature_curated",
    source_type = "supplementary_table",
    source_detail = "Extended_Data_Fig2-1_GENIE3",
    article_source = "Malaiya et al., 2021",
    PMID = "34031253",
    methodology = "snRNA-seq; GENIE3 v1.1; random forest regression; top 180k TF-gene interactions",
    n_sources = 1L,
    source_organism = "Mouse",
    
    # === QUALITY & RANKING ===
    marker_specificity = rank_specificity(rank_in_celltype, cuts = c(Top5 = 5, Top10 = 10, Top50 = 50)),
    
    marker_confidence = case_when(
      FDR < 1e-50 ~ "Validated",
      FDR < 0.01 ~ "Computational",
      TRUE ~ "Putative"
    ),
    
    # === ABUNDANCE ===
    abundance_metric = "regulon_size",
    abundance_value = `nGenes TF Regulon`,
    abundance_context = "Malaiya2021_GENIE3_predicted_targets",
    
    # === METADATA ===
    citation_text = paste0(
      "Transcription factor with ", Direction, "-regulated target genes in HttQ175/+ vs Htt+/+. ",
      "Regulon size: ", `nGenes TF Regulon`, " predicted targets. ",
      "FDR = ", format.pval(FDR, digits = 3), " in ", `Cell Type`, ". ",
      "Rank ", rank_in_celltype, " of ", total_tfs_in_celltype, " TFs."
    ),
    
    notes = paste0(
      "From Extended Data Figure 2-1 (GENIE3 sheet). ",
      "Predicted TF-target relationships from GENIE3 regulatory network. ",
      "Direction: ", Direction, "-regulated in HD. ",
      "Original cell type: ", `Cell Type`, "."
    ),
    
    date_added = as.character(Sys.Date()),
    date_modified = NA_character_,
    curator = "EK",
    is_merged = FALSE,
    source_table_id = paste0("Malaiya2021_S2_", gsub("[./ ]", "_", `Cell Type`), "_", TF),
    
    # === EMPTY FIELDS FOR LATER ===
    gene_id_mouse = NA_character_,
    gene_name = NA_character_,
    gene_function = "Transcription factor",
    molecular_function_GO = "DNA-binding transcription factor activity",
    description = NA_character_,
    cell_ontology_id = NA_character_,
    pig_ortholog = NA_character_,
    pig_gene_id = NA_character_,
    ortholog_confidence = NA_character_,
    detected_in_pig_rnaseq = NA,
    pig_baseMean = NA_real_,
    pig_tpm = NA_real_,
    merge_conflicts = NA_character_,
    original_row_ids = NA_character_
  ) %>%
  select(-`Cell Type`, -TF, -`nGenes TF Regulon`, -Direction, 
         -`P-Value`, -FDR, -rank_in_celltype, -total_tfs_in_celltype) %>%
  select(all_of(names(create_empty_marker_table())))

save_marker_table(malaiya2021_s2_tfs, "malaiya2021_s2_genie3_tfs")
