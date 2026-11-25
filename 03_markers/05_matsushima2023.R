# 05_matsushima2023.R
#
# Matsushima, Pineda et al. 2023 (Nat Commun 14:282), striatal snRNA-seq in human HD and
# zQ175 and R6/2 mice. Two tables, written to data/individual_tables/:
#   matsushima2023_main_text_manual   markers hand-typed from the Results
#   matsushima2023_supplementary      Supplementary Dataset 1, the curated striosome and
#                                     matrix marker columns and the O-D2 marker sheet
# Raw input: data/raw/articles/Matsushima2023/Matsushima2023_S1.xlsx.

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

# PMID_TO_CONFIRM. The original carried two different PMIDs for this paper (37258538 in
# the main-text table, 37490912 in the supplement import) and neither is the paper's
# record. 36650127 is the PubMed record of Matsushima, Pineda et al. 2023, Nat Commun
# 14:282 (PMC9845362), looked up during the cleanup. Confirm before publication.
MATSUSHIMA2023_PMID <- "36650127"

# ---- 1. Main text markers ----

# Create manual marker table
matsushima2023_main <- tibble::tribble(
  ~gene_symbol, ~cell_class, ~cell_type, ~cell_subtype, ~cell_sub_subtype, ~striatal_compartment, ~citation_text, ~notes,
  
  # ========== HYPER-CONSERVED STRIOSOME MARKERS (Universal across D1 and D2) ==========
  "EPHA5", "Neuron", "MSN", NA_character_, NA_character_, "Striosome",
  "The hyper-conserved markers include well-known key transcription factors involved in cell-type differentiation or signatures of every cell type after differentiation; EphaA5, Htr2a, Oprm1, and Rxrg were hyper-conserved striosome markers",
  "Ephrin type-A receptor 5. Hyper-conserved striosome marker (conserved across D1 and D2).",
  
  "HTR2A", "Neuron", "MSN", NA_character_, NA_character_, "Striosome",
  "The hyper-conserved markers include well-known key transcription factors involved in cell-type differentiation or signatures of every cell type after differentiation; EphaA5, Htr2a, Oprm1, and Rxrg were hyper-conserved striosome markers",
  "5-hydroxytryptamine receptor 2A. Serotonin receptor. Hyper-conserved striosome marker.",
  
  "OPRM1", "Neuron", "MSN", NA_character_, NA_character_, "Striosome",
  "The hyper-conserved markers include well-known key transcription factors involved in cell-type differentiation or signatures of every cell type after differentiation; EphaA5, Htr2a, Oprm1, and Rxrg were hyper-conserved striosome markers",
  "Opioid receptor mu 1. Hyper-conserved striosome marker. Classic patch/striosome marker.",
  
  "RXRG", "Neuron", "MSN", NA_character_, NA_character_, "Striosome",
  "The hyper-conserved markers include well-known key transcription factors involved in cell-type differentiation or signatures of every cell type after differentiation; EphaA5, Htr2a, Oprm1, and Rxrg were hyper-conserved striosome markers",
  "Retinoid X receptor gamma. Transcription factor. Hyper-conserved striosome marker.",
  
  # ========== STRIOSOME MORPHOGENESIS MARKERS ==========
  "CDH11", "Neuron", "MSN", NA_character_, NA_character_, "Striosome",
  "Striosome markers overrepresented GO terms related to morphogenesis and projection development",
  "Cadherin 11. Cell adhesion. Striosome morphogenesis marker.",
  
  "LGI1", "Neuron", "MSN", NA_character_, NA_character_, "Striosome",
  "Striosome markers overrepresented GO terms related to morphogenesis and projection development",
  "Leucine rich glioma inactivated 1. Striosome morphogenesis marker.",
  
  "COL25A1", "Neuron", "MSN", NA_character_, NA_character_, "Striosome",
  "Striosome markers overrepresented GO terms related to morphogenesis and projection development",
  "Collagen type XXV alpha 1 chain. Striosome morphogenesis marker.",
  
  "SEMA6D", "Neuron", "MSN", NA_character_, NA_character_, "Striosome",
  "Striosome markers overrepresented GO terms related to morphogenesis and projection development",
  "Semaphorin 6D. Axon guidance. Striosome morphogenesis marker.",
  
  "PHACTR1", "Neuron", "MSN", NA_character_, NA_character_, "Striosome",
  "Especially, genes that are known to interact with actin networks, such as Myo3b, Phactr1 and Ctnna1, are markedly downregulated in striosomes",
  "Phosphatase and actin regulator 1. Actin network interactor. Downregulated in HD striosomes.",
  
  "MYO3B", "Neuron", "MSN", NA_character_, NA_character_, "Striosome",
  "Especially, genes that are known to interact with actin networks, such as Myo3b, Phactr1 and Ctnna1, are markedly downregulated in striosomes",
  "Myosin IIIB. Actin network interactor. Downregulated in HD striosomes.",
  
  "RIPOR2", "Neuron", "MSN", NA_character_, NA_character_, "Striosome",
  "Striosome markers overrepresented GO terms related to morphogenesis and projection development",
  "RIPOR family member 2. Striosome morphogenesis marker.",
  
  "CTNNA1", "Neuron", "MSN", NA_character_, NA_character_, "Striosome",
  "Especially, genes that are known to interact with actin networks, such as Myo3b, Phactr1 and Ctnna1, are markedly downregulated in striosomes",
  "Catenin alpha 1. Actin network interactor. Downregulated in HD striosomes.",
  
  # ========== STRONG FUNCTIONAL STRIOSOME MARKERS ==========
  "NNAT", "Neuron", "MSN", NA_character_, NA_character_, "Striosome",
  "Nnat, an imprinted gene implicated in brain development, is a strong endogenous striosome marker and was downregulated in striosomes of the zQ175 and R6/2 models",
  "Neuronatin. Imprinted gene. Strong striosome marker. Downregulated in HD models.",
  
  "LYPD1", "Neuron", "MSN", NA_character_, NA_character_, "Striosome",
  "Lypd1, identified previously as a prototoxin that acts on nAChR as a snake neurotoxin and as a marker of von Economo neurons, was a robust striosome marker to identify striosomes in zQ175 mice",
  "LY6/PLAUR domain containing 1. Robust striosome marker. Acts on nicotinic receptors.",
  
  "TAC1", "Neuron", "MSN", "D1", NA_character_, "Striosome",
  "Tac1, a marker of striosomes, was found to be downregulated especially in dSPNs, suggestive of an intensified loss of markers of the striosome compartment",
  "Tachykinin precursor 1. Substance P. Striosome marker, enriched in D1 MSNs. Downregulated in HD.",
  
  # ========== HYPER-CONSERVED MATRIX MARKERS (Universal across D1 and D2) ==========
  "EPHA4", "Neuron", "MSN", NA_character_, NA_character_, "Matrix",
  "The hyper-conserved markers include well-known key transcription factors involved in cell-type differentiation or signatures of every cell type after differentiation; Epha4, Id4, and Zfhx3 were those for matrix",
  "Ephrin type-A receptor 4. Hyper-conserved matrix marker (conserved across D1 and D2).",
  
  "ID4", "Neuron", "MSN", NA_character_, NA_character_, "Matrix",
  "The hyper-conserved markers include well-known key transcription factors involved in cell-type differentiation or signatures of every cell type after differentiation; Epha4, Id4, and Zfhx3 were those for matrix",
  "Inhibitor of DNA binding 4. Transcription regulator. Hyper-conserved matrix marker.",
  
  "ZFHX3", "Neuron", "MSN", NA_character_, NA_character_, "Matrix",
  "The hyper-conserved markers include well-known key transcription factors involved in cell-type differentiation or signatures of every cell type after differentiation; Epha4, Id4, and Zfhx3 were those for matrix",
  "Zinc finger homeobox 3. Transcription factor. Hyper-conserved matrix marker.",
  
  "CNTNAP2", "Neuron", "MSN", NA_character_, NA_character_, "Matrix",
  "The matrix marker, Cntnap2, an autism susceptibility gene, with as large a compartmental difference in expression as Epha4",
  "Contactin associated protein 2. Autism susceptibility gene. Strong matrix marker.",
  
  # ========== DIRECT PATHWAY (D1/dSPN) HYPER-CONSERVED MARKERS ==========
  "DRD1", "Neuron", "MSN", "D1", NA_character_, NA_character_,
  "The hyper-conserved markers include well-known key transcription factors involved in cell-type differentiation or signatures of every cell type after differentiation; Drd1, Ebf1, Foxp2, Pdyn, Reln, and Tac1 were those for dSPNs; Drd1 was downregulated in dSPNs of HD models (Fig. 6a, c, d), reflecting their loss of transcriptomic identities",
  "Dopamine receptor D1. Hyper-conserved D1 MSN marker. Downregulated in HD (loss of identity).",
  
  "EBF1", "Neuron", "MSN", "D1", NA_character_, "Matrix",
  "The hyper-conserved markers include well-known key transcription factors involved in cell-type differentiation or signatures of every cell type after differentiation; Drd1, Ebf1, Foxp2, Pdyn, Reln, and Tac1 were those for dSPNs; Ebf1, a well-known factor contributing to dSPNs differentiation, was upregulated in dSPNs (i.e., M-D1 and S-D1, Fig. 6a), but not in iSPNs, as if to rescue the loss of their identities",
  "Early B-cell factor 1. Key TF for D1 MSN differentiation. Matrix-enriched. Upregulated in HD (compensatory).",
  
  "FOXP2", "Neuron", "MSN", "D1", NA_character_, NA_character_,
  "The hyper-conserved markers include well-known key transcription factors involved in cell-type differentiation or signatures of every cell type after differentiation; Drd1, Ebf1, Foxp2, Pdyn, Reln, and Tac1 were those for dSPNs",
  "Forkhead box P2. Transcription factor. Hyper-conserved D1 MSN marker.",
  
  "PDYN", "Neuron", "MSN", "D1", NA_character_, NA_character_,
  "The hyper-conserved markers include well-known key transcription factors involved in cell-type differentiation or signatures of every cell type after differentiation; Drd1, Ebf1, Foxp2, Pdyn, Reln, and Tac1 were those for dSPNs",
  "Prodynorphin. Opioid peptide. Hyper-conserved D1 MSN marker.",
  
  "RELN", "Neuron", "MSN", "D1", NA_character_, NA_character_,
  "The hyper-conserved markers include well-known key transcription factors involved in cell-type differentiation or signatures of every cell type after differentiation; Drd1, Ebf1, Foxp2, Pdyn, Reln, and Tac1 were those for dSPNs; D1 markers overrepresented those related to general development and migration",
  "Reelin. Extracellular matrix glycoprotein. Hyper-conserved D1 MSN marker. Development/migration.",
  
  "ERBB4", "Neuron", "MSN", "D1", NA_character_, NA_character_,
  "D1 markers overrepresented those related to general development and migration",
  "Erb-b2 receptor tyrosine kinase 4. D1 MSN development/migration marker.",
  
  "PLXNA2", "Neuron", "MSN", "D1", NA_character_, NA_character_,
  "D1 markers overrepresented those related to general development and migration",
  "Plexin A2. Axon guidance receptor. D1 MSN development/migration marker.",
  
  "EPHB1", "Neuron", "MSN", "D1", NA_character_, NA_character_,
  "D1 markers overrepresented those related to general development and migration",
  "Ephrin type-B receptor 1. D1 MSN development/migration marker.",
  
  "NRG3", "Neuron", "MSN", "D1", NA_character_, NA_character_,
  "D1 markers overrepresented those related to general development and migration",
  "Neuregulin 3. D1 MSN development/migration marker.",
  
  "ISL1", "Neuron", "MSN", "D1", NA_character_, NA_character_,
  "D1 markers overrepresented those related to general development and migration",
  "ISL LIM homeobox 1. Transcription factor. D1 MSN development/migration marker.",
  
  # ========== INDIRECT PATHWAY (D2/iSPN) HYPER-CONSERVED MARKERS ==========
  "DRD2", "Neuron", "MSN", "D2", NA_character_, NA_character_,
  "The hyper-conserved markers include well-known key transcription factors involved in cell-type differentiation or signatures of every cell type after differentiation; Drd2, Oprd1, and Penk were those for iSPNs",
  "Dopamine receptor D2. Hyper-conserved D2 MSN marker.",
  
  "OPRD1", "Neuron", "MSN", "D2", NA_character_, NA_character_,
  "The hyper-conserved markers include well-known key transcription factors involved in cell-type differentiation or signatures of every cell type after differentiation; Drd2, Oprd1, and Penk were those for iSPNs",
  "Opioid receptor delta 1. Hyper-conserved D2 MSN marker.",
  
  "PENK", "Neuron", "MSN", "D2", NA_character_, NA_character_,
  "The hyper-conserved markers include well-known key transcription factors involved in cell-type differentiation or signatures of every cell type after differentiation; Drd2, Oprd1, and Penk were those for iSPNs",
  "Proenkephalin. Hyper-conserved D2 MSN marker.",
  
  "CHRM3", "Neuron", "MSN", "D2", NA_character_, NA_character_,
  "We also found Chrm3, coding muscarinic ACh receptor 3, to be as prominent an iSPN marker as Drd2 itself (Fig. 6b), and it was upregulated in O-D2 cells in R6/2 mice",
  "Cholinergic receptor muscarinic 3. Prominent D2 MSN marker (as strong as Drd2). Upregulated in O-D2.",
  
  # ========== SPECIES CONSERVATION NOTE ==========
  "CNTN5", "Neuron", "MSN", NA_character_, NA_character_, NA_character_,
  "For example, CNTN5 is a striosome marker in human, but a matrix marker in rodents",
  "Contactin 5. Example of species-divergent compartmental marker (Striosome in human, Matrix in rodent)."
  
) %>%
  mutate(
    # === ANATOMICAL ===
    brain_region = "Striatum",
    brain_subregion = NA_character_,
    # striatal_compartment already defined in tribble
    
    # === FUNCTIONAL ===
    neurotransmitter = case_when(
      cell_type == "MSN" ~ "GABA",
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
      TRUE ~ NA_character_
    ),
    
    # === SOURCE INFORMATION ===
    database_source = "Literature_curated",
    source_type = "main_text",
    source_detail = "manually_extracted_from_results",
    article_source = "Matsushima et al., 2023",
    PMID = MATSUSHIMA2023_PMID,
    methodology = "snRNA-seq; human Grade 1 HD + zQ175/R6/2 mouse models; manual curation",
    n_sources = 1L,
    source_organism = "Mouse/Human",
    
    # === QUALITY ===
    marker_confidence = case_when(
      gene_symbol %in% c("EPHA5", "HTR2A", "OPRM1", "RXRG", "EPHA4", "ID4", "ZFHX3") ~ "Validated",
      gene_symbol %in% c("DRD1", "DRD2", "PENK", "EBF1", "FOXP2") ~ "Validated",
      gene_symbol %in% c("NNAT", "LYPD1", "CNTNAP2", "CHRM3") ~ "Validated",
      TRUE ~ "Computational"
    ),
    
    marker_specificity = case_when(
      gene_symbol %in% c("EPHA5", "HTR2A", "OPRM1", "RXRG", "EPHA4", "ID4", "ZFHX3") ~ "Top5",
      gene_symbol %in% c("DRD1", "DRD2", "PENK", "NNAT", "LYPD1", "CNTNAP2") ~ "Top10",
      TRUE ~ "Enriched"
    ),
    
    # === ABUNDANCE ===
    abundance_metric = NA_character_,
    abundance_value = NA_real_,
    abundance_context = "Matsushima2023_main_text",
    
    # === METADATA ===
    date_added = as.character(Sys.Date()),
    date_modified = NA_character_,
    curator = "EK",
    is_merged = FALSE,
    source_table_id = paste0("Matsushima2023_main_", row_number()),
    
    # === EMPTY FIELDS FOR LATER ===
    gene_id_mouse = NA_character_,
    gene_name = NA_character_,
    gene_function = case_when(
      gene_symbol %in% c("EBF1", "FOXP2", "RXRG", "ID4", "ZFHX3", "ISL1") ~ "Transcription factor",
      TRUE ~ NA_character_
    ),
    molecular_function_GO = case_when(
      gene_symbol %in% c("EBF1", "FOXP2", "RXRG", "ID4", "ZFHX3", "ISL1") ~ "DNA-binding transcription factor activity",
      gene_symbol %in% c("HTR2A", "OPRM1", "DRD1", "DRD2", "OPRD1", "CHRM3") ~ "G protein-coupled receptor activity",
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
    original_row_ids = NA_character_
  ) %>%
  # Reorder columns to match template
  select(all_of(names(create_empty_marker_table())))

save_marker_table(matsushima2023_main, "matsushima2023_main_text_manual")

# ---- 2. Supplementary Dataset 1, curated striosome and matrix markers plus O-D2 markers ----

s1_file <- file.path(MARKERS_RAW_DIR, "articles", "Matsushima2023", "Matsushima2023_S1.xlsx")

# === IMPORT CURATED MARKERS (SHEET 2) ===
curated_raw <- read_required(s1_file, producer = RAW_INPUT_NOTE, reader = read_excel, sheet = "Curated markers")

# Get column names (these are the source descriptions)
source_descriptions <- names(curated_raw)

# Create empty list to store markers from each source
all_markers <- list()

# Process each column
for (i in 1:ncol(curated_raw)) {
  source_desc <- source_descriptions[i]
  genes <- curated_raw[[i]]
  
  # Remove NAs
  genes <- genes[!is.na(genes)]
  
  if (length(genes) > 0) {
    # Extract source paper from description
    source_paper <- case_when(
      grepl("Banghart", source_desc, ignore.case = TRUE) ~ "Banghart et al., 2015",
      grepl("Smith", source_desc, ignore.case = TRUE) ~ "Smith et al., 2016",
      grepl("Meletis", source_desc, ignore.case = TRUE) ~ "Martin et al., 2019",
      grepl("Saunders", source_desc, ignore.case = TRUE) ~ "Saunders et al., 2018",
      grepl("TRAP", source_desc, ignore.case = TRUE) ~ "Matsushima lab TRAP-seq 2016",
      grepl("P172", source_desc, ignore.case = TRUE) ~ "Matsushima lab FACS",
      grepl("literature", source_desc, ignore.case = TRUE) ~ "Crittenden & Graybiel, 2011",
      TRUE ~ "Matsushima lab data"
    )
    
    # Determine compartment from column description
    compartment <- case_when(
      grepl("Strio|striosome|patch", source_desc, ignore.case = TRUE) ~ "Striosome",
      grepl("Matrix", source_desc, ignore.case = TRUE) ~ "Matrix",
      TRUE ~ NA_character_
    )
    
    # Create dataframe for this source
    source_df <- tibble(
      gene_symbol = toupper(genes),
      source_column = source_desc,
      source_paper = source_paper,
      striatal_compartment = compartment,
      column_index = i,
      n_genes_in_source = length(genes)
    )
    
    all_markers[[i]] <- source_df
  } else {
    message("Curated markers column ", i, " (", source_desc, ") holds no genes and is skipped")
  }
}

# Combine all sources
matsushima_curated <- bind_rows(all_markers) %>%
  mutate(
    # === CELL INFO ===
    cell_class = "Neuron",
    cell_type = "Medium spiny neuron",
    cell_subtype = NA_character_,
    cell_sub_subtype = NA_character_,
    
    # === ANATOMICAL ===
    brain_region = "Striatum",
    brain_subregion = NA_character_,
    
    # === FUNCTIONAL ===
    gene_function = NA_character_,
    neurotransmitter = "GABA",
    pathway = NA_character_,
    projection_type = "Projection neuron",
    
    # === SOURCE INFORMATION ===
    database_source = "Literature_curated",
    source_type = "supplementary_table",
    source_detail = "Suppl_Dataset1_curated_markers",
    article_source = "Matsushima et al., 2023",
    PMID = MATSUSHIMA2023_PMID,
    methodology = "Multi-source curation; snRNA-seq validation",
    n_sources = 1L,
    source_organism = "Mouse",
    
    # === QUALITY ===
    marker_confidence = case_when(
      source_paper %in% c("Banghart et al., 2015", "Smith et al., 2016", 
                          "Martin et al., 2019", "Saunders et al., 2018") ~ "Validated",
      TRUE ~ "Computational"
    ),
    marker_specificity = "Top50",  # These are curated top markers
    
    # === ABUNDANCE ===
    abundance_metric = NA_character_,
    abundance_value = NA_real_,
    abundance_context = NA_character_,
    
    # === METADATA ===
    citation_text = paste0("Curated striosome/matrix marker from ", source_paper, 
                          ". Selected by Matsushima et al., 2023 from: ", source_column),
    notes = paste0("From Matsushima 2023 Supplementary Dataset 1, curated markers sheet. ",
                  "Original source: ", source_paper, ". ",
                  "Column ", column_index, " with ", n_genes_in_source, " genes total."),
    date_added = as.character(Sys.Date()),
    date_modified = NA_character_,
    curator = "EK",
    is_merged = FALSE,
    source_table_id = paste0("Matsushima2023_S1_curated_col", column_index, "_", row_number()),
    
    # === EMPTY FIELDS ===
    gene_id_mouse = NA_character_,
    gene_name = NA_character_,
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
  select(-source_column, -source_paper, -column_index, -n_genes_in_source) %>%
  select(all_of(names(create_empty_marker_table())))

message("Curated markers: ", nrow(matsushima_curated), " rows from ", length(all_markers), " source columns")

# === IMPORT O-D2 MARKERS (SHEET 3) ===
od2_raw <- read_excel(s1_file, sheet = "O-D2 markers", skip = 2)  # Skip description rows

# Get first column (should contain gene names)
od2_genes <- od2_raw[[1]]
od2_genes <- od2_genes[!is.na(od2_genes)]

matsushima_od2 <- tibble(
  gene_symbol = toupper(od2_genes),
  
  # === CELL INFO ===
  cell_class = "Neuron",
  cell_type = "Medium spiny neuron",
  cell_subtype = "D2-MSN",
  cell_sub_subtype = "Outlier-D2",
  
  # === ANATOMICAL ===
  brain_region = "Striatum",
  brain_subregion = NA_character_,
  striatal_compartment = NA_character_,
  
  # === FUNCTIONAL ===
  gene_function = NA_character_,
  neurotransmitter = "GABA",
  pathway = "Indirect",
  projection_type = "Projection neuron",
  
  # === SOURCE INFORMATION ===
  database_source = "Literature_curated",
  source_type = "supplementary_table",
  source_detail = "Suppl_Dataset1_O-D2_markers",
  article_source = "Matsushima et al., 2023",
  PMID = MATSUSHIMA2023_PMID,
  methodology = "snRNA-seq; differential expression analysis; abs(log2FC) > 0.1, p < 1e-05 in O-D2",
  n_sources = 1L,
  source_organism = "Mouse",
  
  # === QUALITY ===
  marker_confidence = "Validated",
  marker_specificity = "Top50",
  
  # === ABUNDANCE ===
  abundance_metric = NA_character_,
  abundance_value = NA_real_,
  abundance_context = NA_character_,
  
  # === METADATA ===
  citation_text = "Outlier-D2 (O-D2) marker: abs(log2FC) > 0.1, p < 1e-05 in O-D2 vs other cell types. O-D2 is a distinct small D2 subcluster transcriptomically closer to striosomal identity, provisionally named and likely distinct from eccentric SPNs.",
  notes = "From Matsushima 2023 Supplementary Dataset 1, O-D2 markers sheet. O-D2 shows most prominent dysregulation in HD models. Distinct from eccentric SPNs.",
  date_added = as.character(Sys.Date()),
  date_modified = NA_character_,
  curator = "EK",
  is_merged = FALSE,
  
  # === EMPTY FIELDS ===
  gene_id_mouse = NA_character_,
  gene_name = NA_character_,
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
  mutate(source_table_id = paste0("Matsushima2023_S1_OD2_", row_number())) %>%
  select(all_of(names(create_empty_marker_table())))

message("O-D2 markers: ", nrow(matsushima_od2), " rows")

# === COMBINE BOTH ===
matsushima2023_supplementary <- bind_rows(
  matsushima_curated,
  matsushima_od2
) %>%
  distinct(gene_symbol, cell_subtype, cell_sub_subtype, striatal_compartment, .keep_all = TRUE)

message("Supplementary table after distinct(): ", nrow(matsushima2023_supplementary), " rows")

save_marker_table(matsushima2023_supplementary, "matsushima2023_supplementary")
