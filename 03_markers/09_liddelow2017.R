# 09_liddelow2017.R
#
# Liddelow et al. 2017 (Nature 541:481, PMID 28099414), pan-reactive, A1 and A2 reactive
# astrocyte markers plus the three microglia-derived A1 inducers. Markers hand-typed from
# Figure 1a, Extended Data Fig 10 and the Methods, written to
# data/individual_tables/Liddelow2017_reactive_astrocytes. No raw input.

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

# Manual entry for Liddelow et al., 2017 - Neurotoxic reactive astrocytes
# Reference: Nature 541, 481–487 (2017)
# DOI: 10.1038/nature21029
# PMID: 28099414
#
# Gene lists from:
#   - Figure 1a (heat map showing Pan-reactive, A1-specific, A2-specific markers)
#   - Extended Data Figure 10 (single-cell C3 analysis, gene cassettes)
#   - Methods (qPCR validation panels)
#   - Zamanian et al. 2012 (J Neurosci 32:6391-6410) - original reactive astrocyte profiling
#
# Key findings:
#   - A1 (neurotoxic) astrocytes induced by LPS/neuroinflammation via microglia-secreted Il-1α, TNF, C1q
#   - A2 (neuroprotective) astrocytes induced by ischemia (MCAO model)
#   - Pan-reactive genes shared by both phenotypes
#   - A1 astrocytes abundant in HD (30-60% of GFAP+ astrocytes in caudate nucleus)

liddelow2017_main <- tribble(
  ~gene_symbol, ~cell_class, ~cell_type, ~cell_subtype, ~cell_sub_subtype,
  ~gene_function, ~striatal_compartment, ~marker_confidence, ~citation_text,
  
  # =============================================================================
  # PAN-REACTIVE ASTROCYTE MARKERS
  # Genes upregulated in both LPS (A1) and ischemia (A2) induced reactivity
  # From Figure 1a and Zamanian et al. 2012
  # =============================================================================
  
  "LCN2", "Glia", "Astrocyte", "Reactive", "Pan-reactive",
  "Lipocalin 2 (NGAL)", NA, "Validated",
  "Lcn2 is a pan-reactive astrocyte marker, highly upregulated in both neuroinflammatory and ischemic reactive astrocytes (Figure 1a). One of the most robust markers of astrocyte reactivity. Zamanian et al. 2012 identified Lcn2 as a strong marker of reactive astrocyte phenotype.",
  
  "STEAP4", "Glia", "Astrocyte", "Reactive", "Pan-reactive",
  "Six-transmembrane epithelial antigen of prostate 4", NA, "Validated",
  "Pan-reactive astrocyte marker from Figure 1a. Upregulated in both LPS and MCAO-induced reactive astrocytes.",
  
  "S1PR3", "Glia", "Astrocyte", "Reactive", "Pan-reactive",
  "Sphingosine-1-phosphate receptor 3", NA, "Validated",
  "Pan-reactive astrocyte marker from Figure 1a. Sphingosine signaling receptor upregulated in both A1 and A2 reactive states.",
  
  "TIMP1", "Glia", "Astrocyte", "Reactive", "Pan-reactive",
  "Tissue inhibitor of metalloproteinases 1", NA, "Validated",
  "Pan-reactive astrocyte marker from Figure 1a. Matrix remodeling regulator upregulated in reactive astrocytes.",
  
  "HSPB1", "Glia", "Astrocyte", "Reactive", "Pan-reactive",
  "Heat shock protein family B member 1 (HSP27)", NA, "Validated",
  "Pan-reactive astrocyte marker from Figure 1a. Stress response protein upregulated during astrocyte activation.",
  
  "CXCL10", "Glia", "Astrocyte", "Reactive", "Pan-reactive",
  "C-X-C motif chemokine ligand 10 (IP-10)", NA, "Validated",
  "Pan-reactive astrocyte marker from Figure 1a. Chemokine highly upregulated with age and in neuroinflammation. Clarke et al. 2018 PNAS showed Cxcl10 is one of most highly upregulated aging-induced reactive genes.",
  
  "CD44", "Glia", "Astrocyte", "Reactive", "Pan-reactive",
  "CD44 antigen (hyaluronate receptor)", NA, "Validated",
  "Pan-reactive astrocyte marker from Figure 1a. Cell adhesion molecule upregulated in reactive astrocytes. Also found upregulated in HD patients' tissue (HD-specific: GFAP, CD44, OSMR, FKBP5, STEAP4, CXCL10).",
  
  "OSMR", "Glia", "Astrocyte", "Reactive", "Pan-reactive",
  "Oncostatin M receptor", NA, "Validated",
  "Pan-reactive astrocyte marker from Figure 1a. IL-6 family cytokine receptor involved in astrocyte activation signaling.",
  
  "CP", "Glia", "Astrocyte", "Reactive", "Pan-reactive",
  "Ceruloplasmin (ferroxidase)", NA, "Validated",
  "Pan-reactive astrocyte marker from Figure 1a. Iron metabolism protein upregulated during astrocyte activation.",
  
  "SERPINA3N", "Glia", "Astrocyte", "Reactive", "Pan-reactive",
  "Serine protease inhibitor A3N (mouse)", NA, "Validated",
  "Pan-reactive astrocyte marker from Figure 1a and Zamanian et al. 2012. Serpina3n identified as strong marker of reactive astrocyte phenotype. Human ortholog: SERPINA3.",
  
  "ASPG", "Glia", "Astrocyte", "Reactive", "Pan-reactive",
  "Asparaginase", NA, "Validated",
  "Pan-reactive astrocyte marker from Figure 1a. Metabolic enzyme upregulated in reactive astrocytes.",
  
  "VIM", "Glia", "Astrocyte", "Reactive", "Pan-reactive",
  "Vimentin", NA, "Validated",
  "Pan-reactive astrocyte marker from Figure 1a. Intermediate filament protein. 'Revealing a cluster of 134 reactive astrocytes, enriched for pan-reactive markers such as Gfap (p = 3.6e-14) and Vim (p = 1.2e-9)'",
  
  "GFAP", "Glia", "Astrocyte", "Reactive", "Pan-reactive",
  "Glial fibrillary acidic protein", NA, "Canonical",
  "Canonical pan-reactive astrocyte marker from Figure 1a. 'Expression of marker genes for all astrocytes (Slc1a3), pan-reactive astrocytes (Gfap), A1 reactive astrocytes (H2-D1), and A2 reactive astrocytes (Tm4sf1)'. Classical marker of astrogliosis.",
  
  "FKBP5", "Glia", "Astrocyte", "Reactive", "Pan-reactive",
  "FK506-binding protein 5", NA, "Validated",
  "Pan-reactive astrocyte marker. Stress response protein. Found upregulated in HD patients' tissue alongside GFAP, CD44, OSMR, STEAP4, CXCL10.",
  
  # =============================================================================
  # A1 NEUROTOXIC ASTROCYTE MARKERS
  # Specifically upregulated by LPS/neuroinflammation, NOT by ischemia
  # From Figure 1a, Extended Data Fig 10, and text
  # =============================================================================
  
  "H2-T23", "Glia", "Astrocyte", "A1 neurotoxic", NA,
  "Histocompatibility 2, T region locus 23 (MHC class I)", NA, "Validated",
  "A1-specific neurotoxic astrocyte marker from Figure 1a. MHC class I molecule, part of antigen presentation pathway upregulated in A1 astrocytes.",
  
  "SERPING1", "Glia", "Astrocyte", "A1 neurotoxic", NA,
  "Serpin family G member 1 (C1 inhibitor)", NA, "Validated",
  "A1-specific neurotoxic astrocyte marker from Figure 1a. Complement cascade inhibitor paradoxically upregulated in A1. By gene transcriptome analyses, Zamanian et al. (2012) found that 57 genes, such as C3, GBP2, H2-D1, and Serping1, were preferentially expressed in LPS-induced A1 reactive astrocytes.",
  
  "H2-D1", "Glia", "Astrocyte", "A1 neurotoxic", NA,
  "Histocompatibility 2, D region locus 1 (MHC class I)", NA, "Validated",
  "A1-specific neurotoxic astrocyte marker from Figure 1a. 'Expression of marker genes for all astrocytes (Slc1a3), pan-reactive astrocytes (Gfap), A1 reactive astrocytes (H2-D1), and A2 reactive astrocytes (Tm4sf1); Many reactive astrocytes expressed markers of the A1 neurotoxic subtype (e.g., H2-D1, p = 1.2e-8)'",
  
  "GGTA1", "Glia", "Astrocyte", "A1 neurotoxic", NA,
  "Glycoprotein galactosyltransferase alpha 1,3", NA, "Validated",
  "A1-specific neurotoxic astrocyte marker from Figure 1a. Enzyme involved in glycosylation.",
  
  "IIGP1", "Glia", "Astrocyte", "A1 neurotoxic", NA,
  "Interferon-inducible GTPase 1", NA, "Validated",
  "A1-specific neurotoxic astrocyte marker from Figure 1a. Interferon-induced protein. Also called Ligp1 in some contexts.",
  
  "GBP2", "Glia", "Astrocyte", "A1 neurotoxic", NA,
  "Guanylate-binding protein 2", NA, "Validated",
  "A1-specific neurotoxic astrocyte marker from Figure 1a. 'C3 and GBP2 as specific markers of A1 astrocytes' - confirmed in human brain (Hartmann et al. 2019). Found upregulated in HD: C3, SRGN, and GBP2 (A1-reactive).",
  
  "FBLN5", "Glia", "Astrocyte", "A1 neurotoxic", NA,
  "Fibulin 5", NA, "Validated",
  "A1-specific neurotoxic astrocyte marker from Figure 1a. Extracellular matrix protein. Neurotoxic reactive astrocyte markers (e.g., GBP2, PSMB8, FBLN5, SERPING1).",
  
  "UGT1A1", "Glia", "Astrocyte", "A1 neurotoxic", NA,
  "UDP glucuronosyltransferase 1A1", NA, "Validated",
  "A1-specific neurotoxic astrocyte marker from Figure 1a. Metabolic enzyme.",
  
  "FKBP5", "Glia", "Astrocyte", "A1 neurotoxic", NA,
  "FK506-binding protein 5", NA, "Validated",
  "A1-specific neurotoxic astrocyte marker from Figure 1a. Note: FKBP5 appears in both pan-reactive and A1-specific lists depending on context/intensity.",
  
  "PSMB8", "Glia", "Astrocyte", "A1 neurotoxic", NA,
  "Proteasome 20S subunit beta 8 (immunoproteasome)", NA, "Validated",
  "A1-specific neurotoxic astrocyte marker from Figure 1a. Immunoproteasome component. Neurotoxic reactive astrocyte markers (e.g., GBP2, PSMB8, FBLN5, SERPING1).",
  
  "SRGN", "Glia", "Astrocyte", "A1 neurotoxic", NA,
  "Serglycin", NA, "Validated",
  "A1-specific neurotoxic astrocyte marker from Figure 1a. Proteoglycan. Found upregulated in HD: C3, SRGN, and GBP2 (A1-reactive).",
  
  "AMIGO2", "Glia", "Astrocyte", "A1 neurotoxic", NA,
  "Adhesion molecule with Ig-like domain 2", NA, "Validated",
  "A1-specific neurotoxic astrocyte marker from Figure 1a. Cell adhesion protein.",
  
  "C3", "Glia", "Astrocyte", "A1 neurotoxic", NA,
  "Complement component 3", NA, "Canonical",
  "KEY A1 CANONICAL MARKER. 'Because complement component 3 (C3) is one of the most characteristic and highly upregulated genes in A1 astrocytes and is not expressed by ischaemic A2 reactive astrocytes (Extended Data Fig. 10), we carried out in situ hybridization and immunochemistry on post-mortem tissue' (Figure 5). In HD caudate: around 30-60% of astrocytes are C3-positive A1 astrocytes.",
  
  "C4B", "Glia", "Astrocyte", "A1 neurotoxic", NA,
  "Complement component 4B", NA, "Validated",
  "A1-specific neurotoxic astrocyte marker. 'These genes included those involved in the complement (C3 and C4B), cytokine pathway (Cxcl10), antigen presentation (H2-D1 and H2-K1)' - Clarke et al. 2018 PNAS.",
  
  "H2-K1", "Glia", "Astrocyte", "A1 neurotoxic", NA,
  "Histocompatibility 2, K1 (MHC class I)", NA, "Validated",
  "A1-specific neurotoxic astrocyte marker. MHC class I molecule. 'These genes included those involved in the complement (C3 and C4B), cytokine pathway (Cxcl10), antigen presentation (H2-D1 and H2-K1)'",
  
  "CFB", "Glia", "Astrocyte", "A1 neurotoxic", NA,
  "Complement factor B", NA, "Validated",
  "A1-specific marker validated in human MS tissue. 'Additional markers of A1 reactive astrocytes include complement factor B (CFB, b)' (Extended Data Figure 11).",
  
  "MX1", "Glia", "Astrocyte", "A1 neurotoxic", NA,
  "MX dynamin-like GTPase 1", NA, "Validated",
  "A1-specific marker validated in human MS tissue. 'myxovirus (influenza virus) resistance gene MX dynamin Like GTPase 1 (MX1, c). Both CFB and MX1 co-localised 100% with C3' (Extended Data Figure 11).",
  
  # =============================================================================
  # A2 NEUROPROTECTIVE ASTROCYTE MARKERS
  # Specifically upregulated by ischemia (MCAO), NOT by LPS/neuroinflammation
  # From Figure 1a
  # =============================================================================
  
  "CLCF1", "Glia", "Astrocyte", "A2 neuroprotective", NA,
  "Cardiotrophin-like cytokine factor 1", NA, "Validated",
  "A2-specific neuroprotective astrocyte marker from Figure 1a. Neurotrophic cytokine. 'A2s up-regulated many neurotrophic factors and we thus postulated that A2s are protective.'",
  
  "TGM1", "Glia", "Astrocyte", "A2 neuroprotective", NA,
  "Transglutaminase 1", NA, "Validated",
  "A2-specific neuroprotective astrocyte marker from Figure 1a.",
  
  "PTX3", "Glia", "Astrocyte", "A2 neuroprotective", NA,
  "Pentraxin 3", NA, "Validated",
  "A2-specific neuroprotective astrocyte marker from Figure 1a. Pattern recognition receptor. 'By gene transcriptome analyses, Zamanian et al. (2012) found that... 150 genes, such as S100a10, PTX3, S1Pr3, and Tweak, were preferentially expressed in ischemia-induced A2 reactive astrocytes.'",
  
  "S100A10", "Glia", "Astrocyte", "A2 neuroprotective", NA,
  "S100 calcium-binding protein A10", NA, "Validated",
  "A2-specific neuroprotective astrocyte marker from Figure 1a. 'S100A10-positive reactive astrocytes (S100A10, Slc10a16, PTX3, S1pr3, Tgm1, Hspb1) were significantly activated on the first day after SCI and then gradually decreased.'",
  
  "SPHK1", "Glia", "Astrocyte", "A2 neuroprotective", NA,
  "Sphingosine kinase 1", NA, "Validated",
  "A2-specific neuroprotective astrocyte marker from Figure 1a. Lipid signaling enzyme.",
  
  "CD109", "Glia", "Astrocyte", "A2 neuroprotective", NA,
  "CD109 molecule", NA, "Validated",
  "A2-specific neuroprotective astrocyte marker from Figure 1a. TGF-beta co-receptor. Found in HD: EMP1, CD14, and CD109 (A2-reactive).",
  
  "PTGS2", "Glia", "Astrocyte", "A2 neuroprotective", NA,
  "Prostaglandin-endoperoxide synthase 2 (COX-2)", NA, "Validated",
  "A2-specific neuroprotective astrocyte marker from Figure 1a. Inflammatory mediator with complex roles.",
  
  "EMP1", "Glia", "Astrocyte", "A2 neuroprotective", NA,
  "Epithelial membrane protein 1", NA, "Validated",
  "A2-specific neuroprotective astrocyte marker from Figure 1a. 'We observed that a greater number of Slc1a3+ astrocytes expressed the A1-specific gene C3 (22 ± 3% of astrocytes in the aged striatum), and not the A2-specific gene Emp1 (9 ± 3%)' - Clarke et al. 2018 PNAS.",
  
  "SLC10A6", "Glia", "Astrocyte", "A2 neuroprotective", NA,
  "Solute carrier family 10 member 6", NA, "Validated",
  "A2-specific neuroprotective astrocyte marker from Figure 1a. Transporter protein.",
  
  "TM4SF1", "Glia", "Astrocyte", "A2 neuroprotective", NA,
  "Transmembrane 4 L six family member 1", NA, "Validated",
  "A2-specific neuroprotective astrocyte marker from Figure 1a. 'Expression of marker genes for all astrocytes (Slc1a3), pan-reactive astrocytes (Gfap), A1 reactive astrocytes (H2-D1), and A2 reactive astrocytes (Tm4sf1)'",
  
  "B3GNT5", "Glia", "Astrocyte", "A2 neuroprotective", NA,
  "UDP-GlcNAc:betaGal beta-1,3-N-acetylglucosaminyltransferase 5", NA, "Validated",
  "A2-specific neuroprotective astrocyte marker from Figure 1a. Glycosylation enzyme.",
  
  "CD14", "Glia", "Astrocyte", "A2 neuroprotective", NA,
  "CD14 molecule (LPS co-receptor)", NA, "Validated",
  "A2-specific neuroprotective astrocyte marker from Figure 1a. Found in HD: EMP1, CD14, and CD109 (A2-reactive). Note: CD14 also expressed by microglia.",
  
  "STAT3", "Glia", "Astrocyte", "A2 neuroprotective", NA,
  "Signal transducer and activator of transcription 3", NA, "Validated",
  "A2-associated transcription factor. 'The expression of the A2-specific gene Stat3 was significantly decreased in all three brain regions of IL1α−/−;Tnf−/−;C1qa−/− knockout mice' - Clarke et al. 2018 PNAS.",
  
  # =============================================================================
  # A1 INDUCERS (microglia-secreted cytokines)
  # These are NOT astrocyte markers but included for completeness of the A1 pathway
  # =============================================================================
  
  "IL1A", "Glia", "Microglia", "Activated microglia", "A1 inducer",
  "Interleukin 1 alpha", NA, "Validated",
  "A1-inducing cytokine secreted by activated microglia. 'We show that activated microglia induce A1 astrocytes by secreting Il-1α, TNF and C1q, and that these cytokines together are necessary and sufficient to induce A1 astrocytes.'",
  
  "TNF", "Glia", "Microglia", "Activated microglia", "A1 inducer",
  "Tumor necrosis factor", NA, "Validated",
  "A1-inducing cytokine secreted by activated microglia. 'We show that activated microglia induce A1 astrocytes by secreting Il-1α, TNF and C1q, and that these cytokines together are necessary and sufficient to induce A1 astrocytes.'",
  
  "C1QA", "Glia", "Microglia", "Activated microglia", "A1 inducer",
  "Complement C1q A chain", NA, "Validated",
  "A1-inducing complement component secreted by activated microglia. 'We show that activated microglia induce A1 astrocytes by secreting Il-1α, TNF and C1q, and that these cytokines together are necessary and sufficient to induce A1 astrocytes.' IL1α−/−Tnf−/−C1qa−/− triple-knockout mice fail to produce A1 astrocytes."
  
) %>%
  mutate(
    # === AUTO-FILL ANATOMICAL ===
    brain_region = "Brain (pan-CNS)",
    brain_subregion = NA_character_,
    
    # === AUTO-FILL FUNCTIONAL (NA for glia) ===
    neurotransmitter = NA_character_,
    pathway = case_when(
      cell_subtype == "A1 neurotoxic" ~ "Complement cascade; MHC class I; Neuroinflammation",
      cell_subtype == "A2 neuroprotective" ~ "Neurotrophic factors; Tissue repair",
      cell_subtype == "Reactive" ~ "Astrogliosis",
      TRUE ~ NA_character_
    ),
    projection_type = NA_character_,
    
    # === AUTO-FILL SOURCE INFORMATION ===
    database_source = "Literature_curated",
    source_type = "primary_research",
    source_detail = "Figure_1a_reactive_astrocyte_markers; Extended_Data_Fig10; Methods_qPCR_panel",
    article_source = "Liddelow et al., 2017",
    PMID = "28099414",
    methodology = "Gene profiling of purified reactive astrocytes; in vitro A1 induction (Il-1α/TNF/C1q); in vivo LPS and MCAO models; human post-mortem tissue validation; single-cell qPCR",
    n_sources = 1L,
    source_organism = "Mouse (primary); Human (validation in neurodegenerative diseases)",
    
    # === AUTO-FILL METADATA ===
    date_added = as.character(Sys.Date()),
    date_modified = NA_character_,
    curator = "EK",
    is_merged = FALSE,
    source_table_id = paste0("Liddelow2017_", row_number()),
    
    # === EMPTY FIELDS FOR LATER ===
    gene_id_mouse = NA_character_,
    gene_name = NA_character_,
    molecular_function_GO = NA_character_,
    description = NA_character_,
    cell_ontology_id = NA_character_,
    marker_specificity = case_when(
      gene_symbol == "C3" ~ "Canonical A1 marker (validated in HD, AD, PD, ALS, MS)",
      gene_symbol == "GBP2" ~ "A1-specific (C3+GBP2 co-localization validated)",
      gene_symbol %in% c("S100A10", "EMP1") ~ "A2-specific marker",
      cell_subtype == "A1 neurotoxic" ~ "A1-specific (LPS-induced)",
      cell_subtype == "A2 neuroprotective" ~ "A2-specific (ischemia-induced)",
      cell_subtype == "Reactive" ~ "Pan-reactive (both A1 and A2)",
      cell_sub_subtype == "A1 inducer" ~ "Microglia-derived A1 inducer",
      TRUE ~ NA_character_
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
      gene_symbol == "C3" ~ "KEY A1 MARKER: ~60% of astrocytes C3+ in AD prefrontal cortex, ~30-60% in HD caudate. C3 NOT expressed by A2 astrocytes.",
      gene_symbol == "SERPINA3N" ~ "Mouse gene; human ortholog is SERPINA3",
      gene_symbol == "CD14" ~ "Also expressed by microglia; context-dependent interpretation needed",
      gene_symbol %in% c("H2-D1", "H2-K1", "H2-T23") ~ "Mouse MHC class I; human orthologs HLA-A/B/C",
      gene_symbol == "ADGRE1" ~ "Mouse F4/80; minimal human expression",
      gene_symbol == "FKBP5" ~ "Appears in both pan-reactive and A1-specific lists depending on intensity threshold",
      TRUE ~ NA_character_
    ),
    merge_conflicts = NA_character_,
    original_row_ids = NA_character_
  )

# This table keeps the tribble plus mutate column order (no reorder to the schema). The
# merge binds by column name, so the order does not matter there, and it is kept so the
# saved files stay comparable with the ones the database was built from.
save_marker_table(liddelow2017_main, "Liddelow2017_reactive_astrocytes")
