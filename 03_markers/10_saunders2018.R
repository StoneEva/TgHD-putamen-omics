# 10_saunders2018.R
#
# Saunders et al. 2018 (Cell, PMID 30096314), mouse brain Drop-seq atlas, canonical and
# eccentric SPN markers and patch markers. Markers hand-typed from the main text, written
# to data/individual_tables/saunders2018_main. No raw input.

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

# Manual entry for Saunders et al., 2018 - Mouse brain cell atlas markers
saunders2018_main <- tribble(
  ~gene_symbol, ~cell_class, ~cell_type, ~cell_subtype, ~cell_sub_subtype, 
  ~gene_function, ~striatal_compartment, ~marker_confidence, ~citation_text,
  
  # ===== CANONICAL SPN MARKERS - Direct Pathway (dSPN) =====
  "DRD1", "Neuron", "Medium spiny neuron", "D1-MSN", "Canonical dSPN",
  "D1 dopamine receptor", NA, "Canonical",
  "Two large clusters corresponded to dSPNs (cluster 10, n = 30,835 cells) and iSPNs (cluster 11, n = 25,305) and were distinguished by 68 differentially expressed genes, including known and undescribed pathway markers. Expression of markers used to distinguish canonical iSPNs from dSPNs, such as Drd1 and Adora2a.",
  
  # ===== CANONICAL SPN MARKERS - Indirect Pathway (iSPN) =====
  "ADORA2A", "Neuron", "Medium spiny neuron", "D2-MSN", "Canonical iSPN",
  "A2a adenosine receptor", NA, "Canonical",
  "Two large clusters corresponded to dSPNs (cluster 10, n = 30,835 cells) and iSPNs (cluster 11, n = 25,305) and were distinguished by 68 differentially expressed genes, including known and undescribed pathway markers. Expression of markers used to distinguish canonical iSPNs from dSPNs, such as Drd1 and Adora2a.",
  
  # ===== PAN-SPN MARKER =====
  "PPP1R1B", "Neuron", "Medium spiny neuron", NA, NA,
  "DARPP-32 (protein phosphatase 1 regulatory subunit 1B)", NA, "Canonical",
  "Surprisingly, about 4% of SPNs (Ppp1r1b+) were observed in a third, smaller cluster that also expressed Adora2a and Drd1 (cluster 13: n = 2,744 cells; 4.5% of Ppp1r1b+ neurons). NOTE: Pan-SPN marker used to identify all striatal projection neurons.",
  
  # ===== ECCENTRIC SPN (eSPN) MARKERS - Novel Discovery =====
  "OTOF", "Neuron", "Medium spiny neuron", "Eccentric SPN", NA,
  "Otoferlin", NA, "Validated",
  "Surprisingly, about 4% of SPNs (Ppp1r1b+) were observed in a third, smaller cluster that also expressed Adora2a and Drd1 (cluster 13: n = 2,744 cells; 4.5% of Ppp1r1b+ neurons). eSPN markers (Cacng5, Otof, and Casz1). Figure 7 shows Otof as a pan-eSPN marker distinguishing them from canonical SPNs. CRITICAL: eSPNs represent ~4% of all SPNs and co-express BOTH Drd1 and Adora2a.",
  
  "CASZ1", "Neuron", "Medium spiny neuron", "Eccentric SPN", NA,
  "Castor zinc finger 1", NA, "Validated",
  "eSPN markers (Cacng5, Otof, and Casz1). Distinguishes eccentric SPNs from canonical dSPNs and iSPNs.",
  
  "CACNG5", "Neuron", "Medium spiny neuron", "Eccentric SPN", NA,
  "Calcium voltage-gated channel auxiliary subunit gamma 5", NA, "Validated",
  "eSPN markers (Cacng5, Otof, and Casz1). Voltage-gated calcium channel subunit enriched in eccentric SPNs.",
  
  "PCDH8", "Neuron", "Medium spiny neuron", "Eccentric SPN", NA,
  "Protocadherin 8", NA, "Validated",
  "Figure 7D shows Pcdh8 enriched in eSPNs. Cell adhesion molecule marking eccentric SPN population.",
  
  # ===== ULTRA-RARE eSPN SUBTYPE (Cluster 13-5) =====
  "TH", "Neuron", "Medium spiny neuron", "Eccentric SPN", "Ultra-rare Th+ eSPN (0.3%)",
  "Tyrosine hydroxylase", NA, "Validated",
  "We validated additional eSPN diversity predicted by Drop-seq, including an ultra-rare eSPN Adora2a+/Th+/Npffr1+ subtype (13-5) that accounts for just 0.3% of all SPNs (n = 88 cells). One clue about the anatomical identity of eSPNs comes from this small Th+ population, as spiny Th+ principal cells with similar spatial arrangement to eSPNs have been observed in striatum and appear to be dynamically regulated by dopamine.",
  
  "NPFFR1", "Neuron", "Medium spiny neuron", "Eccentric SPN", "Ultra-rare Th+ eSPN (0.3%)",
  "Neuropeptide FF receptor 1", NA, "Validated",
  "We validated additional eSPN diversity predicted by Drop-seq, including an ultra-rare eSPN Adora2a+/Th+/Npffr1+ subtype (13-5) that accounts for just 0.3% of all SPNs (n = 88 cells). Ultra-rare eccentric SPN subtype representing 0.3% of all striatal projection neurons.",
  
  # ===== PAN-PATCH MARKERS (both dSPN and iSPN) =====
  "TAC1", "Neuron", "Medium spiny neuron", NA, NA,
  "Tachykinin precursor 1 (substance P)", "Striosome", "Canonical",
  "We observed classic (Tac1) and undescribed (Tshz1) pan-patch markers. Known patch markers such as Tac1 and Pdyn. Classic striosome/patch marker expressed in both direct and indirect pathway neurons.",
  
  "TSHZ1", "Neuron", "Medium spiny neuron", NA, NA,
  "Teashirt zinc finger homeobox 1", "Striosome", "Validated",
  "We observed classic (Tac1) and undescribed (Tshz1) pan-patch markers. Novel pan-patch marker discovered through Drop-seq analysis, expressed in both dSPN and iSPN patches.",
  
  "PDYN", "Neuron", "Medium spiny neuron", NA, NA,
  "Prodynorphin", "Striosome", "Validated",
  "Known patch markers such as Tac1 and Pdyn. Neuropeptide precursor enriched in striosomal compartment.",
  
  # ===== PATCH-SPECIFIC BY PATHWAY =====
  "ASIC4", "Neuron", "Medium spiny neuron", "D2-MSN", NA,
  "Acid sensing ion channel 4", "Striosome (iSPN-specific)",
  "Validated",
  "Genes enriched in either iSPN (Asic4) or dSPN (Necab1) patches. The patch compartment differentially modifies dSPN vs iSPN transcriptomes. For example: Asic4: matrix dSPN-specific → becomes expressed in BOTH patch dSPN and iSPN. This suggests patch/matrix distinctions aren't uniform across pathways.",
  
  "NECAB1", "Neuron", "Medium spiny neuron", "D1-MSN", NA,
  "N-terminal EF-hand calcium binding protein 1", "Striosome (dSPN-specific)",
  "Validated",
  "Genes enriched in either iSPN (Asic4) or dSPN (Necab1) patches. Calcium-binding protein specifically enriched in direct pathway striosomal neurons.",
  
  # ===== CHOLINERGIC INTERNEURONS =====
  "CHAT", "Neuron", "Interneuron", "Cholinergic interneuron", NA,
  "Choline acetyltransferase", NA, "Validated",
  "Cluster 1 (n = 437 cells) containing cholinergic neurons. All known striatal interneuron types account for 3.9% of total neurons. Cholinergic interneurons show minimal heterogeneity, only 'Neurofilament-like signal (IC 4)'."
  
) %>%
  mutate(
    # === AUTO-FILL ANATOMICAL ===
    brain_region = "Striatum",
    brain_subregion = case_when(
      cell_sub_subtype == "Ultra-rare Th+ eSPN (0.3%)" ~ "Scattered Th+ principal cells",
      striatal_compartment == "Striosome" ~ "Striosome/Patch",
      striatal_compartment == "Striosome (iSPN-specific)" ~ "Striosome (iSPN subset)",
      striatal_compartment == "Striosome (dSPN-specific)" ~ "Striosome (dSPN subset)",
      TRUE ~ NA_character_
    ),
    
    # === AUTO-FILL FUNCTIONAL ===
    neurotransmitter = case_when(
      cell_type == "Medium spiny neuron" ~ "GABA",
      cell_subtype == "Cholinergic interneuron" ~ "Acetylcholine",
      TRUE ~ NA_character_
    ),
    pathway = case_when(
      cell_subtype == "D1-MSN" & cell_sub_subtype == "Canonical dSPN" ~ "Direct",
      cell_subtype == "D2-MSN" & cell_sub_subtype == "Canonical iSPN" ~ "Indirect",
      cell_subtype == "Eccentric SPN" ~ "Direct/Indirect (co-expresses both)",
      TRUE ~ NA_character_
    ),
    projection_type = case_when(
      cell_type == "Medium spiny neuron" ~ "Projection neuron",
      cell_subtype == "Cholinergic interneuron" ~ "Local interneuron",
      TRUE ~ NA_character_
    ),
    
    # === AUTO-FILL SOURCE INFORMATION ===
    database_source = "Literature_curated",
    source_type = "main_text",
    source_detail = "Drop-seq_690k_cells_ICA_analysis",
    article_source = "Saunders et al., 2018",
    PMID = "30096314",
    methodology = "Drop-seq; n=690,000 cells from 9 brain regions; Independent Components Analysis (ICA) for biological vs technical signal separation; 565 transcriptionally distinct populations",
    n_sources = 1L,
    source_organism = "Mouse",
    
    # === AUTO-FILL METADATA ===
    date_added = as.character(Sys.Date()),
    date_modified = NA_character_,
    curator = "EK",
    is_merged = FALSE,
    source_table_id = paste0("Saunders2018_main_", row_number()),
    
    # === EMPTY FIELDS FOR LATER ===
    gene_id_mouse = NA_character_,
    gene_name = NA_character_,
    molecular_function_GO = NA_character_,
    description = NA_character_,
    cell_ontology_id = NA_character_,
    marker_specificity = case_when(
      marker_confidence == "Canonical" & gene_symbol %in% c("DRD1", "ADORA2A") ~ "Canonical pathway marker (dSPN vs iSPN)",
      gene_symbol == "PPP1R1B" ~ "Pan-SPN marker (all MSNs)",
      cell_subtype == "Eccentric SPN" & is.na(cell_sub_subtype) ~ "Eccentric SPN-specific (~4% of all SPNs)",
      cell_sub_subtype == "Ultra-rare Th+ eSPN (0.3%)" ~ "Ultra-rare eSPN subtype (0.3% of all SPNs)",
      gene_symbol %in% c("TAC1", "TSHZ1", "PDYN") ~ "Pan-patch (striosome, both pathways)",
      striatal_compartment == "Striosome (iSPN-specific)" ~ "Patch-specific iSPN marker",
      striatal_compartment == "Striosome (dSPN-specific)" ~ "Patch-specific dSPN marker",
      cell_subtype == "Cholinergic interneuron" ~ "Cholinergic interneuron",
      TRUE ~ "General marker"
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
      gene_symbol %in% c("OTOF", "CASZ1", "CACNG5", "PCDH8") ~ "ECCENTRIC SPNs: Novel third category beyond canonical dSPN/iSPN. Co-express BOTH Drd1 and Adora2a. ~4% of all SPNs. May be 'molecularly camouflaged' in Drd1-Cre/Adora2a-Cre studies.",
      cell_sub_subtype == "Ultra-rare Th+ eSPN (0.3%)" ~ "Ultra-rare eSPN subtype: Adora2a+/Th+/Npffr1+. Only 88 cells (0.3% of SPNs). Spiny Th+ principal cells dynamically regulated by dopamine.",
      gene_symbol == "ASIC4" ~ "Patch compartment differentially modifies pathways: ASIC4 is matrix dSPN-specific but becomes expressed in BOTH patch dSPN AND iSPN",
      gene_symbol == "TSHZ1" ~ "Novel pan-patch marker discovered via Drop-seq, expressed in both dSPN and iSPN patches",
      gene_symbol == "CHAT" ~ "Cholinergic interneurons show minimal heterogeneity (only Neurofilament IC signal)",
      gene_symbol == "PPP1R1B" ~ "DARPP-32: Pan-SPN marker used to identify all striatal projection neurons across canonical and eccentric subtypes",
      TRUE ~ NA_character_
    ),
    merge_conflicts = NA_character_,
    original_row_ids = NA_character_
  ) %>%
  # Reorder columns to match template
  select(all_of(names(create_empty_marker_table())))

save_marker_table(saunders2018_main, "saunders2018_main")
