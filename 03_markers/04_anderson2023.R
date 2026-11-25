# 04_anderson2023.R
#
# Anderson et al. 2023 (PMID 37494946), striatal development scRNA-seq, hub transcription
# factors and the oligodendrocyte lineage. Markers hand-typed from the main text, written
# to data/individual_tables/anderson2023_main. No raw input.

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

# Manual entry for Anderson et al., 2023 - Main text markers
anderson2023_main <- tribble(
  ~gene_symbol, ~cell_class, ~cell_type, ~cell_subtype, ~cell_sub_subtype, 
  ~gene_function, ~striatal_compartment, ~marker_confidence, ~citation_text,
  
  # === CANONICAL SPN MARKERS ===
  "DRD1", "Neuron", "Medium spiny neuron", "D1-MSN", NA,
  "Dopamine receptor", NA, "Canonical",
  "Direct pathway SPNs (dSPNs): Drd1 (dopamine receptor-1) - Anderson et al., 2023 (Fig. 2D, Fig. S2A)",
  
  "TAC1", "Neuron", "Medium spiny neuron", "D1-MSN", NA,
  "Neuropeptide", NA, "Canonical",
  "Direct pathway SPNs (dSPNs): Tac1 - Anderson et al., 2023 (Fig. 2D, Fig. S2A)",
  
  "DRD2", "Neuron", "Medium spiny neuron", "D2-MSN", NA,
  "Dopamine receptor", NA, "Canonical",
  "Indirect pathway SPNs (iSPNs): Drd2 (dopamine receptor-2) - Anderson et al., 2023 (Fig. 2E, Fig. S2A)",
  
  "PENK", "Neuron", "Medium spiny neuron", "D2-MSN", NA,
  "Neuropeptide", NA, "Canonical",
  "Indirect pathway SPNs (iSPNs): Penk - Anderson et al., 2023 (Fig. 2E, Fig. S2A)",
  
  # === SHARED SPN HUB TRANSCRIPTION FACTORS ===
  "FOXP1", "Neuron", "Medium spiny neuron", NA, NA,
  "Transcription factor", NA, "Validated",
  "Shared SPN hub transcription factors (both dSPN and iSPN): Foxp1 - Anderson et al., 2023 (Fig. 3); also Anderson et al., 2020 - strongly associated with autism and intellectual disability, deletion severely affects iSPNs",
  
  "MYT1L", "Neuron", "Medium spiny neuron", NA, NA,
  "Transcription factor", NA, "Validated",
  "Shared SPN hub transcription factors (both dSPN and iSPN): Myt1l - Anderson et al., 2023 (Fig. 3)",
  
  "MEIS2", "Neuron", "Medium spiny neuron", NA, NA,
  "Transcription factor", NA, "Validated",
  "Shared SPN hub transcription factors (both dSPN and iSPN): Meis2 - Anderson et al., 2023 (Fig. 3)",
  
  "CSDE1", "Neuron", "Medium spiny neuron", NA, NA,
  "RNA-binding protein", NA, "Validated",
  "Shared SPN hub transcription factors (both dSPN and iSPN): Csde1 - Anderson et al., 2023 (Fig. 3)",
  
  # === D1-MSN HUB TRANSCRIPTION FACTORS ===
  "SOX11", "Neuron", "Medium spiny neuron", "D1-MSN", NA,
  "Transcription factor", NA, "Validated",
  "dSPN-specific hub transcription factors: Sox11 - Anderson et al., 2023 (Fig. 3A) - enriched in early-born neurons",
  
  "SOX4", "Neuron", "Medium spiny neuron", "D1-MSN", NA,
  "Transcription factor", NA, "Validated",
  "dSPN-specific hub transcription factors: Sox4 - Anderson et al., 2023 (Fig. 3A) - enriched in early-born neurons",
  
  "BCL11B", "Neuron", "Medium spiny neuron", "D1-MSN", NA,
  "Transcription factor", NA, "Validated",
  "dSPN-specific hub transcription factors: Bcl11b - Anderson et al., 2023 (Fig. 3A)",
  
  "YBX1", "Neuron", "Medium spiny neuron", "D1-MSN", NA,
  "RNA-binding protein", NA, "Validated",
  "dSPN-specific hub transcription factors: Ybx1 - Anderson et al., 2023 (Fig. 3A)",
  
  "EBF1", "Neuron", "Medium spiny neuron", "D1-MSN", NA,
  "Transcription factor", NA, "Validated",
  "dSPN-specific hub transcription factors: Ebf1 - Anderson et al., 2023 (Fig. 3A)",
  
  # === D2-MSN HUB TRANSCRIPTION FACTORS ===
  "RARB", "Neuron", "Medium spiny neuron", "D2-MSN", NA,
  "Transcription factor", NA, "Validated",
  "iSPN-specific hub transcription factors: Rarb - Anderson et al., 2023 (Fig. 3B)",
  
  "NR1D1", "Neuron", "Medium spiny neuron", "D2-MSN", NA,
  "Nuclear receptor", NA, "Validated",
  "iSPN-specific hub transcription factors: Nr1d1 - Anderson et al., 2023 (Fig. 3B)",
  
  "TEF", "Neuron", "Medium spiny neuron", "D2-MSN", NA,
  "Transcription factor", NA, "Validated",
  "iSPN-specific hub transcription factors: Tef - Anderson et al., 2023 (Fig. 3B)",
  
  "DBP", "Neuron", "Medium spiny neuron", "D2-MSN", NA,
  "Transcription factor", NA, "Validated",
  "iSPN-specific hub transcription factors: Dbp - Anderson et al., 2023 (Fig. 3B)",
  
  # === INTERNEURONS ===
  "CHAT", "Neuron", "Interneuron", "Cholinergic interneuron", NA,
  "Enzyme", NA, "Canonical",
  "Cholinergic interneurons: Chat - Anderson et al., 2023 (Fig. 4B); Munoz-Manchado et al., 2018",
  
  "PVALB", "Neuron", "Interneuron", "Fast-spiking interneuron", NA,
  "Calcium binding protein", NA, "Canonical",
  "Parvalbumin interneurons: Pvalb - Anderson et al., 2023 (Fig. 4B, 4C); Munoz-Manchado et al., 2018; Tepper et al., 2018 - displays continuous gradients of gene expression",
  
  "NPY", "Neuron", "Interneuron", "NPY interneuron", NA,
  "Neuropeptide", NA, "Canonical",
  "NPY/SST/NOS interneurons (co-expressing, molecularly discrete): Npy (Neuropeptide Y) - Anderson et al., 2023 (Fig. 4B); Munoz-Manchado et al., 2018; Tepper et al., 2018",
  
  "NOS1", "Neuron", "Interneuron", "NPY interneuron", NA,
  "Enzyme", NA, "Canonical",
  "NPY/SST/NOS interneurons (co-expressing, molecularly discrete): Nos1 (Nitric oxide synthase 1) - Anderson et al., 2023 (Fig. 4B); Tepper et al., 2018",
  
  "SST", "Neuron", "Interneuron", "NPY interneuron", NA,
  "Neuropeptide", NA, "Canonical",
  "NPY/SST/NOS interneurons (co-expressing, molecularly discrete): Sst (Somatostatin) - Anderson et al., 2023 (Fig. 4B); Munoz-Manchado et al., 2018; Tepper et al., 2018",
  
  "CALB2", "Neuron", "Interneuron", "Calretinin interneuron", NA,
  "Calcium binding protein", NA, "Validated",
  "Calretinin interneurons: Calb2 - Anderson et al., 2023 (Fig. 4B); Tepper et al., 2018",
  
  "CALB1", "Neuron", "Interneuron", "Calbindin interneuron", NA,
  "Calcium binding protein", NA, "Validated",
  "Calbindin interneurons: Calb1 (Calbindin 1) - Anderson et al., 2023 (Fig. 4B)",
  
  "TH", "Neuron", "Interneuron", "TH interneuron", NA,
  "Enzyme", NA, "Validated",
  "Tyrosine hydroxylase interneurons (molecularly discrete): Th (Tyrosine hydroxylase) - Anderson et al., 2023 (Fig. 4B); Munoz-Manchado et al., 2018",
  
  "CCK", "Neuron", "Interneuron", "CCK interneuron", NA,
  "Neuropeptide", NA, "Validated",
  "CCK interneurons (molecularly discrete): Cck - Munoz-Manchado et al., 2018",
  
  # === OLIGODENDROCYTES - GENERAL ===
  "OLIG1", "Oligodendrocyte", "Oligodendrocyte", NA, NA,
  "Transcription factor", NA, "Canonical",
  "General oligodendrocyte marker: Olig1 - Anderson et al., 2023 (pseudobulk analysis section)",
  
  # === OLIGODENDROCYTE PRECURSOR CELLS (OPCs) ===
  "PDGFRA", "Oligodendrocyte", "Oligodendrocyte precursor", NA, NA,
  "Growth factor receptor", NA, "Canonical",
  "Oligodendrocyte Precursor Cells (OPCs): Pdgfra - Anderson et al., 2023 (Fig. 5C)",
  
  "CSPG4", "Oligodendrocyte", "Oligodendrocyte precursor", NA, NA,
  "Proteoglycan", NA, "Canonical",
  "Oligodendrocyte Precursor Cells (OPCs): Cspg4 - Anderson et al., 2023 (Fig. 5C)",
  
  "TMEM100", "Oligodendrocyte", "Oligodendrocyte precursor", NA, NA,
  "Transmembrane protein", NA, "Validated",
  "Oligodendrocyte Precursor Cells (OPCs): Tmem100 - Anderson et al., 2023 (Fig. 5C); Dimou & Gotz, 2014; Marques et al., 2016 - previously associated with astrocytes or radial glia, consistent with OPC origin from radial glia-like cells",
  
  # === MATURE OLIGODENDROCYTES ===
  "KLK6", "Oligodendrocyte", "Mature oligodendrocyte", NA, NA,
  "Protease", NA, "Validated",
  "Mature Oligodendrocytes (MOLs): Klk6 - Anderson et al., 2023 (Fig. 5B, 5C) - late oligodendrocyte differentiation",
  
  "APOD", "Oligodendrocyte", "Mature oligodendrocyte", NA, NA,
  "Lipocalin", NA, "Validated",
  "Mature Oligodendrocytes (MOLs): Apod - Anderson et al., 2023 (Fig. 5B, 5C) - late oligodendrocyte differentiation",
  
  "PMP22", "Oligodendrocyte", "Mature oligodendrocyte", NA, NA,
  "Membrane protein", NA, "Validated",
  "Mature Oligodendrocytes (MOLs): Pmp22 - Anderson et al., 2023 (Fig. 5C); Marques et al., 2016; Cahoy et al., 2008 - enriched in myelinating cells",
  
  "MOBP", "Oligodendrocyte", "Mature oligodendrocyte", NA, NA,
  "Myelin protein", NA, "Validated",
  "Mature Oligodendrocytes (MOLs): Mobp - Anderson et al., 2023 (Fig. 5D-F, Fig. S3) - mature oligodendrocyte marker, upregulated with Foxp1 deletion in iSPNs, confirmed at protein level by Western blot",
  
  "MAL", "Oligodendrocyte", "Mature oligodendrocyte", NA, NA,
  "Myelin protein", NA, "Validated",
  "Myelin-Forming Oligodendrocytes (MFOLs): Mal - Anderson et al., 2023 (Fig. 5C) - myelin formation",
  
  "OPALIN", "Oligodendrocyte", "Mature oligodendrocyte", NA, NA,
  "Myelin protein", NA, "Validated",
  "Myelin-Forming Oligodendrocytes (MFOLs): Opalin - Anderson et al., 2023 (Fig. 5C) - myelin formation"
  
) %>%
  mutate(
    # === AUTO-FILL ANATOMICAL ===
    brain_region = "Striatum",
    brain_subregion = NA_character_,
    
    # === AUTO-FILL FUNCTIONAL ===
    neurotransmitter = case_when(
      cell_type == "Medium spiny neuron" ~ "GABA",
      cell_subtype == "Cholinergic interneuron" ~ "Acetylcholine",
      cell_subtype %in% c("NPY interneuron", "Fast-spiking interneuron", "Calretinin interneuron", 
                         "Calbindin interneuron", "TH interneuron", "CCK interneuron") ~ "GABA",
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
    article_source = "Anderson et al., 2023",
    PMID = "37494946",
    methodology = "scRNA-seq; developmental trajectory analysis; 7 published datasets combined",
    n_sources = 1L,
    source_organism = "Mouse",
    
    # === AUTO-FILL METADATA ===
    date_added = as.character(Sys.Date()),
    date_modified = NA_character_,
    curator = "EK",
    is_merged = FALSE,
    source_table_id = paste0("Anderson2023_main_", row_number()),
    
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

save_marker_table(anderson2023_main, "anderson2023_main")
