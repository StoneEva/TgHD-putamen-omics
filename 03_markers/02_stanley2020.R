# 02_stanley2020.R
#
# Stanley et al. 2020 (Neuron, PMID 31883795), discrete and continuous striatal neuron types.
# Markers hand-typed from the main text, written to data/individual_tables/stanley2020_main.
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

# Manual entry for Stanley et al., 2020 - Striatal neuron discrete and continuous types
stanley2020_main <- tribble(
  ~gene_symbol, ~cell_class, ~cell_type, ~cell_subtype, ~cell_sub_subtype, 
  ~gene_function, ~striatal_compartment, ~marker_confidence, ~citation_text,
  
  # ===== DISCRETE TYPE MARKERS - D1 MSNs =====
  "DRD1A", "Neuron", "Medium spiny neuron", "D1-MSN", NA,
  "D1 dopamine receptor", NA, "Canonical",
  "We and others previously found that most cells are clearly classified as D1 or D2 SPNs. tSNE projection resulted in clear separation in tSNE space between D1 and D2 SPNs, consistent with our previous findings that D1 and D2 SPNs are discrete types with no overlap.",
  
  "TAC1", "Neuron", "Medium spiny neuron", "D1-MSN", NA,
  "Tachykinin precursor 1 (substance P)", NA, "Canonical",
  "We and others previously found that most cells are clearly classified as D1 or D2 SPNs. In situ stain of Tac1 (red) and Penk (blue) RNAscope probes in the dorsal striatum showed that Tac1/Penk expression in situ was very strongly bimodal, with few intermediates.",
  
  # ===== DISCRETE TYPE MARKERS - D2 MSNs =====
  "DRD2", "Neuron", "Medium spiny neuron", "D2-MSN", NA,
  "D2 dopamine receptor", NA, "Canonical",
  "We and others previously found that most cells are clearly classified as D1 or D2 SPNs. tSNE projection resulted in clear separation in tSNE space between D1 and D2 SPNs, consistent with our previous findings that D1 and D2 SPNs are discrete types with no overlap.",
  
  "PENK", "Neuron", "Medium spiny neuron", "D2-MSN", NA,
  "Proenkephalin", NA, "Canonical",
  "We and others previously found that most cells are clearly classified as D1 or D2 SPNs. In situ stain of Tac1 (red) and Penk (blue) RNAscope probes in the dorsal striatum showed that Tac1/Penk expression in situ was very strongly bimodal, with few intermediates.",
  
  # ===== DISCRETE TYPE MARKERS - D1H (D1 Hybrid) - Nxph4 subtype =====
  "NXPH4", "Neuron", "Medium spiny neuron", "D1-MSN", "D1H-Nxph4 (hybrid)",
  "Neurexophilin 4", NA, "Validated",
  "We also identified two other major clusters: a subtype expressing Nxph4 and Pcdh8 that we had previously reported as D1-Pcdh8. Because of this hybrid-like expression, we name it the D1H SPN. The D1H-Nxph4 cells were intermingled with classical D1 and D2 cells in the dorsal striatum and clustered in ventrolateral structures, primarily the lateral stripe of the striatum (LSS).",
  
  "PCDH8", "Neuron", "Medium spiny neuron", "D1-MSN", "D1H-Pcdh8 (hybrid)",
  "Protocadherin 8", NA, "Validated",
  "We also identified two other major clusters: a subtype expressing Nxph4 and Pcdh8 that we had previously reported as D1-Pcdh8. Finally, we show that a subtype, which we previously referred to as D1-Pcdh8, co-expresses Drd1a and the rare 'short' isoform of the D2 receptor. Because of this hybrid-like expression, we name it the D1H SPN.",
  
  # ===== DISCRETE TYPE MARKERS - D1H - Tac2 subtype =====
  "TAC2", "Neuron", "Medium spiny neuron", "D1-MSN", "D1H-Tac2 (hybrid)",
  "Tachykinin precursor 2", NA, "Validated",
  "We observed the Tac2+ D1H subtype only in discrete ventromedial clusters and scattered throughout the medial shell region. D1H-Tac2 cells are generally not observed in the caudate putamen (CPu) or in more caudal sections. The D1H subtype had been previously reported in the dorsal striatum, but the discrete ventral clusters were not reported.",
  
  # ===== DISCRETE TYPE MARKERS - Islands of Calleja (ICj) =====
  "RREB1", "Neuron", "Medium spiny neuron", "D1-MSN", "Islands of Calleja",
  "Ras responsive element binding protein 1", NA, "Validated",
  "We also identified two other major clusters: a cluster expressing Drd1a and Rreb1 that we identified as SPNs located in the islands of Calleja (ICj). We next found that expression of the discrete ICj type's marker genes changed in a discrete step along a spatial axis from the OT to the ICj. This matches with previous cytoarchitectural observations that the ICj appeared discretely separated from the rest of the striatum.",
  
  "CRTAC1", "Neuron", "Medium spiny neuron", "D1-MSN", "Islands of Calleja",
  "Cartilage acidic protein 1", NA, "Validated",
  "Expression of markers of major SPN types overlaid on tSNE projections shows Crtac1 as ICj marker. We next found that expression of the discrete ICj type's marker genes changed in a discrete step along a spatial axis from the OT to the ICj.",
  
  "TNNT1", "Neuron", "Medium spiny neuron", "D1-MSN", "Islands of Calleja",
  "Troponin T1", NA, "Validated",
  "We identified a cluster expressing Drd1a and Rreb1 that we identified as SPNs located in the islands of Calleja (ICj). Tnnt1 shown in anatomical maps as ICj-specific marker.",
  
  "SYNPR", "Neuron", "Medium spiny neuron", "D1-MSN", "Islands of Calleja",
  "Synaptoporin", NA, "Validated",
  "Expression of Synpr along the diffusion pseudotime rank of cells computed between a D1 cluster and a D2 cluster. In situ quantification of Synpr expression, showing a discrete, step-like change from the OT region to the ICj region. Used to define ICj boundary.",
  
  # ===== CONTINUOUS GRADIENT MARKERS - Dorsolateral-Ventromedial Axis (SHARED D1/D2) =====
  "CNR1", "Neuron", "Medium spiny neuron", NA, NA,
  "Cannabinoid receptor 1", "Dorsolateral-enriched", "Validated",
  "We previously found that the heterogeneity within discrete subtypes mapped to spatial subdivisions of the striatum and that this spatial heterogeneity was gradient-like in scRNA-seq. In situ quantification of the Cnr1 and Crym continuous markers revealed a gradient consisting of a 250-fold change in relative expression along the full 2-mm-long dorsolateral-ventromedial axis. Crym is highest and Cnr1 is lowest in the medial NAcc. Genes defining dorsolateral and ventromedial compartments of the striatum represented in scRNA-seq data and in situ stains from the Allen Mouse Brain Atlas.",
  
  "CRYM", "Neuron", "Medium spiny neuron", NA, NA,
  "μ-crystallin", "Ventromedial-enriched", "Validated",
  "In situ quantification of the Cnr1 and Crym continuous markers revealed a gradient consisting of a 250-fold change in relative expression along the full 2-mm-long dorsolateral-ventromedial axis. The dorsomedial part of the striatum has moderate Crym expression and low Cnr1 expression. Crym is highest and Cnr1 is lowest in the medial NAcc. Genes defining dorsolateral and ventromedial compartments of the striatum represented in scRNA-seq data and in situ stains.",
  
  "CXCL14", "Neuron", "Medium spiny neuron", NA, NA,
  "C-X-C motif chemokine ligand 14", "Dorsolateral-enriched", "Validated",
  "Expression of Cnr1, Crym, and Cxcl14 along the diffusion pseudotime rank of cells computed between a D1 dorsal cluster (red) and a D1 ventral cluster (blue). The dorsolateral gradient peaks at a specific location between the rostral and caudal CPu, where Cxcl14 is expressed in the extreme dorsolateral aspect, and the ventromedial gradient peaks in the NAcc.",
  
  "GFRA1", "Neuron", "Medium spiny neuron", NA, NA,
  "GDNF family receptor alpha 1", "NAcc-enriched", "Validated",
  "We also observed several genes, such as Gfra1, to be more restricted to the NAcc, but we did not find any gene that clearly defined a hard boundary between the CPu and NAcc.",
  
  # ===== CONTINUOUS GRADIENT MARKERS - Medial Shell (SHARED D1/D2/D1H) =====
  "STARD5", "Neuron", "Medium spiny neuron", NA, NA,
  "StAR related lipid transfer domain containing 5", "Medial shell", "Validated",
  "The medial aspect of the shell region (mShell) was clearly labeled by Stard5 and Stra6, which were also limited to a single cluster of cells in D1, D2, and D1H SPNs. Genes defining the medial shell compartment of the striatum represented in scRNA-seq data and in situ stains from the Allen Mouse Brain Atlas. Similarly, we found that the medial shell gene program was a gradient from the NAcc to the dorsal tip of the medial shell.",
  
  "STRA6", "Neuron", "Medium spiny neuron", NA, NA,
  "Stimulated by retinoic acid 6", "Medial shell", "Validated",
  "The medial aspect of the shell region (mShell) was clearly labeled by Stard5 and Stra6, which were also limited to a single cluster of cells in D1, D2, and D1H SPNs. Genes defining the medial shell compartment of the striatum represented in scRNA-seq data and in situ stains from the Allen Mouse Brain Atlas.",
  
  "SERPINB2", "Neuron", "Medium spiny neuron", "D1-MSN", NA,
  "Serpin family B member 2", "Medial shell subset", "Validated",
  "We found a small number of cells expressing Serpinb2 and Npsr1 in D1 SPNs, which the in situ database showed to be highly specific to a novel subregion of the medial shell. Genes defining a small subset of D1 SPNs and marking a previously undescribed subregion of the medial shell of the striatum.",
  
  "NPSR1", "Neuron", "Medium spiny neuron", "D1-MSN", NA,
  "Neuropeptide S receptor 1", "Medial shell subset", "Validated",
  "We found a small number of cells expressing Serpinb2 and Npsr1 in D1 SPNs, which the in situ database showed to be highly specific to a novel subregion of the medial shell.",
  
  # ===== CONTINUOUS GRADIENT MARKERS - Patch-Matrix Axis (SHARED D1/D2) =====
  "KREMEN1", "Neuron", "Medium spiny neuron", NA, NA,
  "Kringle containing transmembrane protein 1", "Striosome", "Validated",
  "Genes correlated to the patch-matrix markers Kremen1, Sema5b, and Id4 formed a gradient in both D1 and D2 cells that was orthogonal to the Cnr1-Crym gradient. In situ, the patches appear to lack discrete boundaries. Genes defining patch and matrix compartments of the striatum represented in scRNA-seq data and in situ stains from the Allen Mouse Brain Atlas.",
  
  "SEMA5B", "Neuron", "Medium spiny neuron", NA, NA,
  "Semaphorin 5B", "Striosome", "Validated",
  "Genes correlated to the patch-matrix markers Kremen1, Sema5b, and Id4 formed a gradient in both D1 and D2 cells that was orthogonal to the Cnr1-Crym gradient. Subregions were often best classified by combinations of marker genes (e.g., we classified cells in the ventral patch by co-expression of the Sema5b patch marker and the Crym ventral striatum marker).",
  
  "ID4", "Neuron", "Medium spiny neuron", NA, NA,
  "Inhibitor of DNA binding 4", "Matrix", "Validated",
  "Genes correlated to the patch-matrix markers Kremen1, Sema5b, and Id4 formed a gradient in both D1 and D2 cells that was orthogonal to the Cnr1-Crym gradient. Genes defining patch and matrix compartments of the striatum represented in scRNA-seq data and in situ stains from the Allen Mouse Brain Atlas.",
  
  # ===== CONTINUOUS GRADIENT MARKERS - NAcc-specific =====
  "NRP2", "Neuron", "Medium spiny neuron", "D1-MSN", NA,
  "Neuropilin 2", "NAcc", "Validated",
  "We observed one cluster of D1 SPNs with genes specific to the flat part of the olfactory tubercle (OT) and an adjacent cluster with genes specific to the OT ruffles. Genes defining the olfactory tubercle (OT) flat and ruffle compartments of the striatum represented in scRNA-seq data and in situ stains. NAcc marker shown in anatomical map.",
  
  # ===== CONTINUOUS GRADIENT MARKERS - Olfactory Tubercle (OT) =====
  "NTS", "Neuron", "Medium spiny neuron", "D1-MSN", NA,
  "Neurotensin", "OT-flat", "Validated",
  "We observed one cluster of D1 SPNs with genes specific to the flat part of the olfactory tubercle (OT). The scRNA-seq data showed a sharp but continuous transition between Nts and Cxcl14, a marker enriched in the OT ruffles. We stained for these genes and found that their expression changed continuously from the flat part of the OT to the Cxcl14+ OT ruffles over just 150 μm. The expression of Nts was graded along the transition from the NAcc to the OT.",
  
  "DNER", "Neuron", "Medium spiny neuron", "D1-MSN", NA,
  "Delta/notch like EGF repeat containing", "OT-ruffle", "Validated",
  "We also identified an expression gradient within the OT ruffles where Dner increased with proximity to the pial surface in OT ruffles. Genes defining the olfactory tubercle (OT) flat and ruffle compartments represented in scRNA-seq data.",
  
  # ===== D2-HTR7 VENTROMEDIAL PATCH MARKERS (Novel Discovery) =====
  "HTR7", "Neuron", "Medium spiny neuron", "D2-MSN", "Ventromedial patch (D2H)",
  "5-hydroxytryptamine receptor 7", "Ventromedial patch", "Validated",
  "As reported previously, a subtype of D2 SPNs (D2-Htr7) co-expresses Penk and Tac1. Our scRNA-seq analysis predicts that it is continuous with the D2-patch cells. Because the D2-patch cells have a distinct spatial distribution, and we have shown that continuous subtypes are anatomically related, we hypothesized that the spatial distribution of the D2-Htr7 cells would also be patch-like. We found that Tac1+/Htr7+/Th+ cells appeared more ventromedial than most of the patches marked by Kremen1 or Sema5b. We therefore define a novel spatial compartment of the striatum composed of medial shell patches containing Tac1+/Htr7+/Th+ D2 SPNs that appear to be the medial shell extension of the D2 patch system.",
  
  "TH", "Neuron", "Medium spiny neuron", "D2-MSN", "Ventromedial patch (D2H)",
  "Tyrosine hydroxylase", "Ventromedial patch", "Validated",
  "We found that Tac1+/Htr7+/Th+ cells appeared more ventromedial than most of the patches marked by Kremen1 or Sema5b. Htr7+/Tac1+ cells were 14 times more likely to be Th+ than Htr7-/Tac1+ cells, matching the scRNA-seq data. We found patches of cells that were significantly enriched for Htr7+/Th+ cells primarily in the medial shell region. Intriguingly, the Th+ cells did not express Ddc, suggesting that they do not metabolize dopamine but instead use tyrosine hydroxylase in a different pathway.",
  
  # ===== TRANSCRIPTION FACTORS - D1H Identity Determination =====
  "ISL1", "Neuron", "Medium spiny neuron", "D1-MSN", "D1H (TF regulator)",
  "ISL LIM homeobox 1", NA, "Validated",
  "To determine which TFs might control Drd2 expression in D1H-Nxph4 neurons, we also measured the correlation of each TF to Drd2 across all SPNs. Isl1 was the most highly anticorrelated to Drd2 throughout all SPNs and de-enriched in the D1H-Nxph4 subtype. This suggests that Isl1 is an inhibitor of Drd2 expression in D1H-Nxph4 cells. However, because Isl1 is not expressed in D1H-Nxph4 cells, it cannot be solely responsible for turning on Drd1a expression.",
  
  "SP9", "Neuron", "Medium spiny neuron", "D1-MSN", "D1H (TF regulator)",
  "Sp9 transcription factor", NA, "Validated",
  "Sp9 was the most highly correlated to Drd2 and enriched in the D1H-Nxph4 cell type. This suggests that Sp9 is an activator of Drd2 expression in D1H-Nxph4 cells. Together, our results suggest Isl1 as a Drd2 repressor, Sp9 as a Drd2 activator, and Foxp2 as a Drd1a activator. Sp9 and Isl1 are required for proper formation of D2 and D1 neurons.",
  
  "FOXP2", "Neuron", "Medium spiny neuron", "D1-MSN", "D1H (TF regulator)",
  "Forkhead box P2", NA, "Validated",
  "We measured the correlation of each enriched TF to Drd1a and found that Foxp2 was by far the most positively correlated to Drd1a among TFs enriched in D1H-Nxph4 cells. Together, our results suggest Isl1 as a Drd2 repressor, Sp9 as a Drd2 activator, and Foxp2 as a Drd1a activator."
  
) %>%
  mutate(
    # === AUTO-FILL ANATOMICAL ===
    brain_region = "Striatum",
    brain_subregion = case_when(
      cell_sub_subtype == "Islands of Calleja" ~ "Islands of Calleja",
      striatal_compartment == "Medial shell" ~ "Medial shell",
      striatal_compartment == "NAcc" ~ "Nucleus accumbens",
      striatal_compartment == "OT-flat" ~ "Olfactory tubercle (flat)",
      striatal_compartment == "OT-ruffle" ~ "Olfactory tubercle (ruffles)",
      striatal_compartment == "Ventromedial patch" ~ "Ventromedial shell patches",
      TRUE ~ NA_character_
    ),
    
    # === AUTO-FILL FUNCTIONAL ===
    neurotransmitter = case_when(
      cell_type == "Medium spiny neuron" ~ "GABA",
      TRUE ~ NA_character_
    ),
    pathway = case_when(
      cell_subtype == "D1-MSN" ~ "Direct",
      cell_subtype == "D2-MSN" ~ "Indirect",
      grepl("D1H", cell_sub_subtype) ~ "Direct/Indirect hybrid",
      TRUE ~ NA_character_
    ),
    projection_type = case_when(
      cell_type == "Medium spiny neuron" ~ "Projection neuron",
      TRUE ~ NA_character_
    ),
    
    # === AUTO-FILL SOURCE INFORMATION ===
    database_source = "Literature_curated",
    source_type = "main_text",
    source_detail = "scRNA-seq_SmartSeq2_plus_quantitative_in_situ",
    article_source = "Stanley et al., 2020",
    PMID = "31883795",
    methodology = "scRNA-seq (SmartSeq2, n=1,211 cells); quantitative RNAscope in situ; gap c discreteness metric; diffusion pseudotime analysis",
    n_sources = 1L,
    source_organism = "Mouse",
    
    # === AUTO-FILL METADATA ===
    date_added = as.character(Sys.Date()),
    date_modified = NA_character_,
    curator = "EK",
    is_merged = FALSE,
    source_table_id = paste0("Stanley2020_main_", row_number()),
    
    # === EMPTY FIELDS FOR LATER ===
    gene_id_mouse = NA_character_,
    gene_name = NA_character_,
    molecular_function_GO = NA_character_,
    description = NA_character_,
    cell_ontology_id = NA_character_,
    marker_specificity = case_when(
      marker_confidence == "Canonical" ~ "Canonical MSN type marker",
      gene_symbol %in% c("NXPH4", "PCDH8", "TAC2") ~ "D1H hybrid subtype-specific",
      gene_symbol %in% c("RREB1", "CRTAC1", "TNNT1", "SYNPR") ~ "Islands of Calleja-specific",
      gene_symbol %in% c("CNR1", "CRYM") ~ "Conserved spatial gradient (D1/D2)",
      gene_symbol %in% c("KREMEN1", "SEMA5B", "ID4") ~ "Patch-matrix gradient (D1/D2)",
      gene_symbol %in% c("STARD5", "STRA6") ~ "Medial shell gradient (D1/D2/D1H)",
      gene_symbol %in% c("HTR7", "TH") ~ "Ventromedial patch (D2H novel discovery)",
      gene_symbol %in% c("ISL1", "SP9", "FOXP2") ~ "Transcription factor (D1H identity regulator)",
      TRUE ~ "Spatial gradient marker"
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
      gene_symbol %in% c("NXPH4", "PCDH8") ~ "D1H hybrid neurons: Co-express DRD1A + DRD2 short isoform (34% vs 8% in D2). Scattered in dorsal striatum + clustered in lateral stripe.",
      gene_symbol == "TAC2" ~ "D1H-Tac2 subtype: Ventromedial clusters only, absent from caudal CPu",
      gene_symbol %in% c("CNR1", "CRYM") ~ "250-fold gradient over 2mm dorsolateral-ventromedial axis. Conserved in D1, D2, and D1H types.",
      gene_symbol %in% c("KREMEN1", "SEMA5B", "ID4") ~ "Patch-matrix gradient: Continuous, no discrete boundaries. Orthogonal to dorsolateral-ventromedial axis.",
      gene_symbol == "HTR7" ~ "NOVEL: D2-Htr7 ventromedial patches - extension of D2 patch system into medial shell",
      gene_symbol == "TH" ~ "Th+ cells in D2-Htr7 do NOT express Ddc - non-dopaminergic tyrosine hydroxylase function",
      gene_symbol %in% c("ISL1", "SP9", "FOXP2") ~ "ISL1 = Drd2 repressor; SP9 = Drd2 activator; FOXP2 = Drd1a activator in D1H neurons",
      gene_symbol == "CXCL14" ~ "Peaks in extreme dorsolateral CPu at mid rostral-caudal level",
      gene_symbol %in% c("NTS", "DNER") ~ "OT gradient changes over just 150μm - ultra-fine spatial resolution",
      TRUE ~ NA_character_
    ),
    merge_conflicts = NA_character_,
    original_row_ids = NA_character_
  ) %>%
  # Reorder columns to match template
  select(all_of(names(create_empty_marker_table())))

save_marker_table(stanley2020_main, "stanley2020_main")
