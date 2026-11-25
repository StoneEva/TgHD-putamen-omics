# 03_martin2019.R
#
# Märtin et al. 2019 (Cell Rep), spatiomolecular map of the striatum, snRNA-seq.
# Markers hand-typed from the main text, written to data/individual_tables/martin2019_main.
# No raw input.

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

# PMID_TO_CONFIRM. The source chunk carried Stanley 2020's PMID (31883795) by a paste
# error and gave no citation of its own. 31875543 is the PubMed record of Märtin et al.
# 2019, A Spatiomolecular Map of the Striatum, Cell Rep 29:4320-4333.e5, looked up
# during the cleanup. Confirm against the paper before the database is published.
MARTIN2019_PMID <- "31875543"

# Manual entry for Martin et al., 2019 - Main text markers
martin2019_main <- tribble(
  ~gene_symbol, ~cell_class, ~cell_type, ~cell_subtype, ~cell_sub_subtype, 
  ~gene_function, ~striatal_compartment, ~marker_confidence, ~citation_text,
  
  # === CANONICAL SPN MARKERS ===
  "DRD1", "Neuron", "Medium spiny neuron", "D1-MSN", NA,
  "Dopamine receptor", NA, "Canonical",
  "the division of SPNs into D1+ (Drd1a) and D2+ (Drd2, Adora2a) populations",
  
  "DRD2", "Neuron", "Medium spiny neuron", "D2-MSN", NA,
  "Dopamine receptor", NA, "Canonical",
  "the division of SPNs into D1+ (Drd1a) and D2+ (Drd2, Adora2a) populations",
  
  "ADORA2A", "Neuron", "Medium spiny neuron", "D2-MSN", NA,
  "Adenosine receptor", NA, "Canonical",
  "the division of SPNs into D1+ (Drd1a) and D2+ (Drd2, Adora2a) populations",
  
  "PPP1R1B", "Neuron", "Medium spiny neuron", NA, NA,
  "Protein phosphatase regulator", NA, "Canonical",
  "the striatal marker Ppp1r1b (also known as DARPP-32, expressed in 99% of nuclei)",
  
  "TAC1", "Neuron", "Medium spiny neuron", "D1-MSN", NA,
  "Neuropeptide", "Striosome", "Canonical",
  "we found that some of the proposed patch markers (i.e., Tshz1, Tac1, Nnat) in these studies are enriched in patch clusters",
  
  "PDYN", "Neuron", "Medium spiny neuron", "D1-MSN", NA,
  "Neuropeptide", NA, "Canonical",
  "most Oprm1:tdTomato+ cells displayed characteristic marker expression of the D1-type SPN, including Pdyn and Tac1",
  
  # === STRIOSOME (PATCH) MARKERS ===
  "OPRM1", "Neuron", "Medium spiny neuron", "D1-MSN", NA,
  "Mu opioid receptor", "Striosome", "Canonical",
  "We genetically labeled the Oprm1+ striatal neurons... We found that Sema5b expression can molecularly define Oprm1+ striatal cells found in the patch compartment",
  
  "SEMA5B", "Neuron", "Medium spiny neuron", NA, NA,
  "Semaphorin", "Striosome", "Validated",
  "We found that Sema5b expression labeled the majority of Oprm1:tdTomato+ patch cells... Sema5b expression can molecularly define Oprm1+ striatal cells found in the patch compartment",
  
  "MFGE8", "Neuron", "Medium spiny neuron", NA, NA,
  "Secreted glycoprotein", "Striosome", "Computational",
  "markers preferentially labeling patch clusters (e.g., Sema5b, Mfge8, Kremen1, Pde1c)",
  
  "KREMEN1", "Neuron", "Medium spiny neuron", NA, NA,
  "Transmembrane protein", "Striosome", "Computational",
  "markers preferentially labeling patch clusters (e.g., Sema5b, Mfge8, Kremen1, Pde1c)",
  
  "PDE1C", "Neuron", "Medium spiny neuron", NA, NA,
  "Phosphodiesterase", "Striosome", "Computational",
  "markers preferentially labeling patch clusters (e.g., Sema5b, Mfge8, Kremen1, Pde1c)",
  
  "LYPD1", "Neuron", "Medium spiny neuron", NA, NA,
  "GPI-anchored protein", "Striosome", "Computational",
  "In addition to the Sema5b-Id4 division, we found a number of other markers that support this patch-matrix division (patch: Mfge8, Kremen1, Pde1c, Lypd1)",
  
  "TSHZ1", "Neuron", "Medium spiny neuron", NA, NA,
  "Transcription factor", "Striosome", "Computational",
  "we found that some of the proposed patch markers (i.e., Tshz1, Tac1, Nnat) in these studies are enriched in patch clusters in our dataset. We indeed found expression of Tshz1 in patch SPNs, including in putative patches in the marmoset brain",
  
  "NNAT", "Neuron", "Medium spiny neuron", NA, NA,
  "Proteolipid", "Striosome", "Computational",
  "we found that some of the proposed patch markers (i.e., Tshz1, Tac1, Nnat) in these studies are enriched in patch clusters in our dataset",
  
  "RAB3B", "Neuron", "Medium spiny neuron", NA, NA,
  "GTPase", "Striosome", "Computational",
  "other patch markers (Nnat, Rab3b) labeled patches in medial or central striatum",
  
  "NECAB1", "Neuron", "Medium spiny neuron", NA, NA,
  "Calcium binding protein", "Striosome", "Computational",
  "Necab1 was enriched in the D2+ SPNs and the Col11a1+ SPNs and showed higher expression in putative D1+ patch versus D1+ matrix",
  
  "ASIC4", "Neuron", "Medium spiny neuron", "D1-MSN", NA,
  "Ion channel", NA, "Computational",
  "In our snRNA-seq data, Asic4 expression predominantly labeled D1+ SPNs in both patch and matrix",
  
  # === MATRIX MARKERS ===
  "ID4", "Neuron", "Medium spiny neuron", NA, NA,
  "Transcription factor", "Matrix", "Validated",
  "Id4 is a marker for matrix striatal cells as well as for exopatch Oprm1+ striatal cells... Oprm1:tdTomato− cells as well as exopatch Oprm1:tdTomato+ cells lacked Sema5b expression",
  
  "SGK1", "Neuron", "Medium spiny neuron", NA, NA,
  "Serine/threonine kinase", "Matrix", "Computational",
  "markers labeling matrix clusters (e.g., Id4, Sgk1, Epha4, Sv2b)",
  
  "EPHA4", "Neuron", "Medium spiny neuron", NA, NA,
  "Receptor tyrosine kinase", "Matrix", "Computational",
  "markers labeling matrix clusters (e.g., Id4, Sgk1, Epha4, Sv2b)",
  
  "SV2B", "Neuron", "Medium spiny neuron", NA, NA,
  "Synaptic vesicle protein", "Matrix", "Computational",
  "markers labeling matrix clusters (e.g., Id4, Sgk1, Epha4, Sv2b)",
  
  # === INTERNEURONS ===
  "SST", "Neuron", "Interneuron", "NPY interneuron", NA,
  "Neuropeptide", NA, "Validated",
  "cluster 14: Sst+, Npy+, Nxph2+",
  
  "NPY", "Neuron", "Interneuron", "NPY interneuron", NA,
  "Neuropeptide", NA, "Validated",
  "cluster 14: Sst+, Npy+, Nxph2+",
  
  "NXPH2", "Neuron", "Interneuron", "NPY interneuron", NA,
  "Neuropeptide receptor ligand", NA, "Validated",
  "cluster 14: Sst+, Npy+, Nxph2+",
  
  "TH", "Neuron", "Interneuron", "Cholinergic interneuron", NA,
  "Enzyme", NA, "Validated",
  "cluster 15: Th+",
  
  "PVALB", "Neuron", "Interneuron", "Fast-spiking interneuron", NA,
  "Calcium binding protein", NA, "Validated",
  "cluster 16: Pvalb+, Pthlh+",
  
  "PTHLH", "Neuron", "Interneuron", "Fast-spiking interneuron", NA,
  "Hormone-like peptide", NA, "Validated",
  "cluster 16: Pvalb+, Pthlh+"
  
) %>%
  mutate(
    # === AUTO-FILL ANATOMICAL ===
    brain_region = "Striatum",
    brain_subregion = "Dorsal striatum",
    
    # === AUTO-FILL FUNCTIONAL ===
    neurotransmitter = case_when(
  cell_type == "Medium spiny neuron" ~ "GABA",
  cell_subtype == "NPY interneuron" ~ "GABA",
  cell_subtype == "Fast-spiking interneuron" ~ "GABA",
  cell_subtype == "Cholinergic interneuron" ~ "Acetylcholine",
  TRUE ~ NA_character_
),
    pathway = case_when(
      cell_subtype == "D1-MSN" ~ "Direct",
      cell_subtype == "D2-MSN" ~ "Indirect",
      TRUE ~ NA_character_
    ),
    projection_type = case_when(
  cell_type == "Medium spiny neuron" ~ "Projection neuron",
  cell_type == "Interneuron" ~ "Interneuron",
  TRUE ~ NA_character_
),
    
    # === AUTO-FILL SOURCE INFORMATION ===
    database_source = "Literature_curated",
    source_type = "main_text",
    source_detail = "main_paper",
    article_source = "Martin et al., 2019",
    PMID = MARTIN2019_PMID,
    methodology = "snRNA-seq; nuclear isolation; FACS; Smart-seq2",
    n_sources = 1L,
    source_organism = "Mouse",
    
    # === AUTO-FILL METADATA ===
    date_added = as.character(Sys.Date()),
    date_modified = NA_character_,
    curator = "EK",
    is_merged = FALSE,
    source_table_id = paste0("Martin2019_main_", row_number()),
    
    # === EMPTY FIELDS FOR LATER ===
    gene_id_mouse = NA_character_,
    gene_name = NA_character_,
    molecular_function_GO = NA_character_,
    description = NA_character_,
    cell_ontology_id = NA_character_,
    marker_specificity = NA_character_,
    abundance_metric = NA_character_,
    abundance_value = NA_real_,
    abundance_context = NA_character_,
    pig_ortholog = NA_character_,
    pig_gene_id = NA_character_,
    ortholog_confidence = NA_character_,
    detected_in_pig_rnaseq = NA,
    pig_baseMean = NA_real_,
    pig_tpm = NA_real_,
    notes = NA_character_,
    merge_conflicts = NA_character_,
    original_row_ids = NA_character_
  ) %>%
  # Reorder columns to match template
  select(all_of(names(create_empty_marker_table())))

save_marker_table(martin2019_main, "martin2019_main")
