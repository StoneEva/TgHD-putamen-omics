# 11_pathway_sets.R
#
# Three hand-typed gene sets with cell_class "Pathway", written to data/individual_tables/:
#   handley2017_urea_metabolism        Handley et al. 2017 (PNAS, PMID 29203660), OVT73 sheep NanoString panel
#   hsp_stress_response_proteostasis   heat shock proteins, Malla et al. 2021 (PMID 34630118) and reviews
#   dna_repair_somatic_expansion       DNA repair and somatic expansion modifiers, Handsaker et al. 2025 and reviews
# These three tables use bind_rows() with the empty schema, a flat metadata mutate() and a
# Date-class date_added, which the CSV round trip in the merge makes equivalent to the
# character dates of the other sources. No raw input.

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

# ---- 1. Handley 2017, OVT73 sheep striatum NanoString panel ----
# Source: https://doi.org/10.1073/pnas.1711243115
# NanoString-validated genes in OVT73 HD sheep striatum. cell_class "Pathway" separates
# these gene sets from the cell-type markers; markers_to_GSEA_lists.Rmd builds one set
# per cell_type, so each table here becomes its own set.

# Initialize empty table
handley2017_urea <- create_empty_marker_table()

# OVT73 sheep striatum panel from Handley 2017
urea_data <- tribble(
  ~gene_symbol, ~cell_class, ~cell_type, ~cell_subtype, ~cell_sub_subtype, 
  ~gene_function, ~striatal_compartment, ~marker_confidence, ~citation_text,
  
  # === OVT73 HD SHEEP STRIATUM PANEL, NanoString-validated (Handley 2017) ===
  # cell_type was renamed from Urea_metabolism to OVT73_sheep_panel. These are the
  # genes Handley assayed in the sheep striatum, not urea cycle enzymes. The source
  # table id and the file stem keep handley2017_urea_metabolism, which is provenance only.
  "AP2S1", "Pathway", "OVT73_sheep_panel", NA, NA,
  "Adaptor protein", NA, "Validated",
  "NanoString-validated in OVT73 HD sheep striatum (Handley et al. 2017 PNAS)",
  
  "AVPR1A", "Pathway", "OVT73_sheep_panel", NA, NA,
  "Vasopressin receptor", NA, "Validated",
  "NanoString-validated in OVT73 HD sheep striatum (Handley et al. 2017 PNAS)",
  
  "CBS", "Pathway", "OVT73_sheep_panel", NA, NA,
  "Cystathionine beta-synthase", NA, "Validated",
  "NanoString-validated in OVT73 HD sheep striatum (Handley et al. 2017 PNAS)",
  
  "CHST8", "Pathway", "OVT73_sheep_panel", NA, NA,
  "Carbohydrate sulfotransferase", NA, "Validated",
  "NanoString-validated in OVT73 HD sheep striatum (Handley et al. 2017 PNAS)",
  
  "CMTM5", "Pathway", "OVT73_sheep_panel", NA, NA,
  "CKLF-like MARVEL transmembrane", NA, "Validated",
  "NanoString-validated in OVT73 HD sheep striatum (Handley et al. 2017 PNAS)",
  
  "CNTN2", "Pathway", "OVT73_sheep_panel", NA, NA,
  "Contactin-2", NA, "Validated",
  "NanoString-validated in OVT73 HD sheep striatum (Handley et al. 2017 PNAS)",
  
  "CPAMD8", "Pathway", "OVT73_sheep_panel", NA, NA,
  "C3/PZP alpha-2-macroglobulin", NA, "Validated",
  "NanoString-validated in OVT73 HD sheep striatum (Handley et al. 2017 PNAS)",
  
  "ETV5", "Pathway", "OVT73_sheep_panel", NA, NA,
  "ETS transcription factor", NA, "Validated",
  "NanoString-validated in OVT73 HD sheep striatum (Handley et al. 2017 PNAS)",
  
  "FEZF2", "Pathway", "OVT73_sheep_panel", NA, NA,
  "Zinc finger transcription factor", NA, "Validated",
  "NanoString-validated in OVT73 HD sheep striatum (Handley et al. 2017 PNAS)",
  
  "HPN", "Pathway", "OVT73_sheep_panel", NA, NA,
  "Hepsin", NA, "Validated",
  "NanoString-validated in OVT73 HD sheep striatum (Handley et al. 2017 PNAS)",
  
  "HSD17B12", "Pathway", "OVT73_sheep_panel", NA, NA,
  "Hydroxysteroid dehydrogenase", NA, "Validated",
  "NanoString-validated in OVT73 HD sheep striatum (Handley et al. 2017 PNAS)",
  
  "ITGB4", "Pathway", "OVT73_sheep_panel", NA, NA,
  "Integrin beta-4", NA, "Validated",
  "NanoString-validated in OVT73 HD sheep striatum (Handley et al. 2017 PNAS)",
  
  "MYL4", "Pathway", "OVT73_sheep_panel", NA, NA,
  "Myosin light chain", NA, "Validated",
  "NanoString-validated in OVT73 HD sheep striatum (Handley et al. 2017 PNAS)",
  
  "OTX2", "Pathway", "OVT73_sheep_panel", NA, NA,
  "Homeobox transcription factor", NA, "Validated",
  "NanoString-validated in OVT73 HD sheep striatum (Handley et al. 2017 PNAS)",
  
  "OXTR", "Pathway", "OVT73_sheep_panel", NA, NA,
  "Oxytocin receptor", NA, "Validated",
  "NanoString-validated in OVT73 HD sheep striatum (Handley et al. 2017 PNAS)",
  
  "PRKG1", "Pathway", "OVT73_sheep_panel", NA, NA,
  "cGMP-dependent protein kinase", NA, "Validated",
  "NanoString-validated in OVT73 HD sheep striatum (Handley et al. 2017 PNAS)",
  
  "RHCG", "Pathway", "OVT73_sheep_panel", NA, NA,
  "Rh family C glycoprotein", NA, "Validated",
  "NanoString-validated in OVT73 HD sheep striatum; ammonia/urea transport (Handley et al. 2017 PNAS)",
  
  "SIAH3", "Pathway", "OVT73_sheep_panel", NA, NA,
  "E3 ubiquitin ligase", NA, "Validated",
  "NanoString-validated in OVT73 HD sheep striatum (Handley et al. 2017 PNAS)",
  
  "SLC14A1", "Pathway", "OVT73_sheep_panel", NA, NA,
  "Urea transporter", NA, "Validated",
  "NanoString-validated in OVT73 HD sheep striatum; direct urea transport (Handley et al. 2017 PNAS)",
  
  "SLC5A7", "Pathway", "OVT73_sheep_panel", NA, NA,
  "Choline transporter", NA, "Validated",
  "NanoString-validated in OVT73 HD sheep striatum (Handley et al. 2017 PNAS)",
  
  "SMOC2", "Pathway", "OVT73_sheep_panel", NA, NA,
  "SPARC-related modular calcium-binding", NA, "Validated",
  "NanoString-validated in OVT73 HD sheep striatum (Handley et al. 2017 PNAS)",
  
  "TF", "Pathway", "OVT73_sheep_panel", NA, NA,
  "Transferrin", NA, "Validated",
  "NanoString-validated in OVT73 HD sheep striatum (Handley et al. 2017 PNAS)",
  
  "ZNF804A", "Pathway", "OVT73_sheep_panel", NA, NA,
  "Zinc finger protein", NA, "Validated",
  "NanoString-validated in OVT73 HD sheep striatum (Handley et al. 2017 PNAS)"
)

# Combine with empty template
handley2017_urea <- bind_rows(handley2017_urea, urea_data)

# Add metadata columns
handley2017_urea <- handley2017_urea %>%
  dplyr::mutate(
    database_source = "Literature_curated",
    source_type = "supplementary_table",
    source_detail = "Table_S1",
    article_source = "Handley_2017",
    PMID = "29203660",
    methodology = "NanoString",
    source_organism = "Sheep",
    marker_specificity = "OVT73_sheep_validated",
    date_added = Sys.Date(),
    curator = "EK",
    notes = "Urea metabolism markers from OVT73 HD sheep model; brain urea increase is early HD pathogenic event",
    source_table_id = "handley2017_urea_metabolism"
  )

save_marker_table(handley2017_urea, "handley2017_urea_metabolism")

# ---- 2. Heat shock proteins, proteostasis and stress response ----
# Primary source: Malla et al. 2021 (PMID 34630118), supported by HSP and chaperone reviews.
# HSP expression changes direction across HD stages: upregulated in presymptomatic brain
# (compensatory stress response), reduced or absent in symptomatic stages, especially in
# MSNs (loss of protein quality control).

hsp_markers <- create_empty_marker_table()

# Data from Malla 2021 and HSP literature
hsp_data <- tribble(
  ~gene_symbol, ~cell_class, ~cell_type, ~cell_subtype, ~cell_sub_subtype,
  ~gene_function, ~striatal_compartment, ~marker_confidence, ~citation_text,
  
  # === CORE HSP MARKERS FROM MALLA 2021 ===
  "DNAJB1", "Pathway", "Proteostasis", NA, NA,
  "DnaJ/HSP40 family B member 1", NA, "Validated",
  "Upregulated presymptomatic, absent symptomatic MSNs (Malla et al. 2021)",
  
  "HSPA1B", "Pathway", "Proteostasis", NA, NA,
  "Heat shock protein 70 family member 1B", NA, "Validated",
  "Suppresses polyglutamine aggregation (Malla et al. 2021)",
  
  "HSPB1", "Pathway", "Proteostasis", NA, NA,
  "Heat shock protein beta-1/HSP27", NA, "Validated",
  "Upregulated presymptomatic, copes with protein misfolding (Malla et al. 2021)",
  
  "HSPH1", "Pathway", "Proteostasis", NA, NA,
  "Heat shock protein 105/110", NA, "Computational",
  "Nucleotide exchange factor for HSP70s (Malla et al. 2021)",
  
  "HSPA1A", "Pathway", "Proteostasis", NA, NA,
  "Heat shock protein 70 family member 1A", NA, "Computational",
  "Suppresses polyglutamine aggregation (Malla et al. 2021)",
  
  "CRYAB", "Pathway", "Proteostasis", NA, NA,
  "Crystallin alpha B", NA, "Computational",
  "Small heat shock protein, suppresses polyglutamine aggregation (Malla et al. 2021)",
  
  "HSF1", "Pathway", "Proteostasis", NA, NA,
  "Heat shock transcription factor 1", NA, "Validated",
  "Master regulator, binding depleted in HD (Malla et al. 2021)",
  
  # === ADDITIONAL HSP70 FAMILY ===
  "HSPA8", "Pathway", "Proteostasis", NA, NA,
  "Heat shock cognate 70/HSC70", NA, "Computational",
  "Constitutive cytoplasmic HSP70, protein quality control",
  
  "HSPA5", "Pathway", "Proteostasis", NA, NA,
  "Glucose-regulated protein 78/BiP", NA, "Computational",
  "Endoplasmic reticulum HSP70 chaperone, ER stress response",
  
  "HSPA9", "Pathway", "Proteostasis", NA, NA,
  "Glucose-regulated protein 75/mortalin", NA, "Computational",
  "Mitochondrial HSP70 chaperone, interacts with HSP60",
  
  # === HSP90 FAMILY ===
  "HSP90AA1", "Pathway", "Proteostasis", NA, NA,
  "Heat shock protein 90 alpha", NA, "Computational",
  "Abundant chaperone, therapeutic target, inhibition induces HSP70/40",
  
  "HSP90AB1", "Pathway", "Proteostasis", NA, NA,
  "Heat shock protein 90 beta", NA, "Computational",
  "Cytosolic HSP90, protein quality control and client remodeling",
  
  "TRAP1", "Pathway", "Proteostasis", NA, NA,
  "TNF receptor-associated protein 1", NA, "Computational",
  "Mitochondrial HSP90 paralog, oxidative stress response",
  
  # === HSP40/DNAJ CO-CHAPERONES ===
  "DNAJA1", "Pathway", "Proteostasis", NA, NA,
  "DnaJ/HSP40 family A member 1/HDJ2", NA, "Computational",
  "Type I HSP40 co-chaperone, regulates HSP70 ATPase activity",
  
  "DNAJA3", "Pathway", "Proteostasis", NA, NA,
  "DnaJ/HSP40 family A member 3/TID-1", NA, "Computational",
  "Mitochondrial HSP40 with long and short isoforms",
  
  "DNAJB4", "Pathway", "Proteostasis", NA, NA,
  "DnaJ/HSP40 family B member 4/HLJ1", NA, "Computational",
  "Inhibits invasion, promotes UV-induced apoptosis via JNK",
  
  "DNAJB6", "Pathway", "Proteostasis", NA, NA,
  "DnaJ/HSP40 family B member 6", NA, "Computational",
  "Suppresses polyglutamine aggregation in mammalian cells",
  
  "DNAJB9", "Pathway", "Proteostasis", NA, NA,
  "DnaJ/HSP40 family B member 9/ERdj4", NA, "Computational",
  "ER-resident HSP40, upregulated after stress",
  
  # === CHAPERONIN COMPLEX ===
  "HSPD1", "Pathway", "Proteostasis", NA, NA,
  "Heat shock protein 60/HSP60", NA, "Computational",
  "Mitochondrial chaperonin, interacts with HSP10 and mitochondrial HSP70",
  
  "HSPE1", "Pathway", "Proteostasis", NA, NA,
  "Heat shock protein 10/HSP10", NA, "Computational",
  "Mitochondrial co-chaperonin, works with HSP60 in UPRmt",
  
  "CCT2", "Pathway", "Proteostasis", NA, NA,
  "Chaperonin containing TCP1 subunit 2", NA, "Computational",
  "TRiC/CCT complex component, folds actin and tubulin",
  
  # === SMALL HSPs ===
  "HSPB8", "Pathway", "Proteostasis", NA, NA,
  "Heat shock protein beta-8/HSP22", NA, "Computational",
  "Small HSP, protein quality control and autophagy",
  
  "HSPB2", "Pathway", "Proteostasis", NA, NA,
  "Heat shock protein beta-2", NA, "Computational",
  "Small HSP, chaperone activity in muscle and neuronal proteostasis"
)

hsp_markers <- bind_rows(hsp_markers, hsp_data)

# Add metadata
hsp_markers <- hsp_markers %>%
  dplyr::mutate(
    database_source = "Literature_curated",
    source_type = "meta_analysis",
    source_detail = "Malla2021_plus_HSP_reviews",
    article_source = "Malla et al. 2021 + HSP literature",
    PMID = "34630118",
    methodology = "Meta-analysis",
    source_organism = "Homo sapiens",
    marker_specificity = "Stress_response_proteostasis",
    date_added = Sys.Date(),
    curator = "EK",
    notes = "HSP expression changes direction across HD stages: upregulated presymptomatic, reduced symptomatic. Complete HSP70-HSP40-HSP90 chaperone machinery.",
    source_table_id = "hsp_stress_response_proteostasis"
  )

save_marker_table(hsp_markers, "hsp_stress_response_proteostasis")

# ---- 3. DNA repair and somatic CAG expansion modifiers ----
# Primary source: Handsaker et al. 2025 (Cell, somatic CAG expansion)
# Supporting: DNA repair literature, GWAS modifier studies
# 
# These genes modify HD age of onset and somatic CAG repeat expansion.
# Key pathways: Mismatch repair (MMR), Base excision repair (BER),
# DNA damage response (ATM/ATR), and single-strand break repair (SSBR)

dna_repair_markers <- create_empty_marker_table()

# Data from Handsaker 2025 and DNA repair literature
dna_repair_data <- tribble(
  ~gene_symbol, ~cell_class, ~cell_type, ~cell_subtype, ~cell_sub_subtype,
  ~gene_function, ~striatal_compartment, ~marker_confidence, ~citation_text,
  
  # === MISMATCH REPAIR (MMR) - CORE MODIFIERS ===
  "MSH3", "Pathway", "DNA_repair", NA, NA,
  "MutS homolog 3", NA, "Validated",
  "MMR gene, modifies HD onset, enhances CAG instability (Handsaker et al. 2025)",
  
  "MSH2", "Pathway", "DNA_repair", NA, NA,
  "MutS homolog 2", NA, "Validated",
  "MMR gene, modifies disease timing, prevents CAG stability when deficient (Handsaker et al. 2025)",
  
  "MSH6", "Pathway", "DNA_repair", NA, NA,
  "MutS homolog 6", NA, "Validated",
  "MMR gene, forms MutSalpha with MSH2, CAG expansion NOT attenuated by Msh6 knockout (Handsaker et al. 2025)",
  
  "MLH1", "Pathway", "DNA_repair", NA, NA,
  "MutL homolog 1", NA, "Validated",
  "MMR gene, modifies HD onset, controlled by FAN1 retention (Handsaker et al. 2025)",
  
  "MLH3", "Pathway", "DNA_repair", NA, NA,
  "MutL homolog 3", NA, "Validated",
  "MMR gene, forms MutLgamma, knockout attenuates CAG expansion (Handsaker et al. 2025)",
  
  "PMS1", "Pathway", "DNA_repair", NA, NA,
  "PMS1 homolog 1", NA, "Validated",
  "MMR gene, affects motor onset timing, stabilizes repeats when reduced (Handsaker et al. 2025)",
  
  "PMS2", "Pathway", "DNA_repair", NA, NA,
  "PMS1 homolog 2", NA, "Validated",
  "MMR gene, modifies motor symptom onset, harbors endonuclease activated by PCNA (Handsaker et al. 2025)",
  
  "EXO1", "Pathway", "DNA_repair", NA, NA,
  "Exonuclease 1", NA, "Computational",
  "5' to 3' exonuclease, excises mismatch after MutLalpha cleavage",
  
  # === DNA REPAIR ENZYMES ===
  "FAN1", "Pathway", "DNA_repair", NA, NA,
  "Fanconi anemia nuclease 1", NA, "Validated",
  "Multiple HD modifier effects, controls MMR assembly via MLH1 retention (Handsaker et al. 2025)",
  
  "LIG1", "Pathway", "DNA_repair", NA, NA,
  "DNA ligase 1", NA, "Validated",
  "DNA maintenance gene, genetic variation modifies HD motor onset (Handsaker et al. 2025)",
  
  # === BASE EXCISION REPAIR (BER) ===
  "OGG1", "Pathway", "DNA_repair", NA, NA,
  "8-oxoguanine DNA glycosylase", NA, "Validated",
  "Initiates age-dependent CAG expansion, recognizes oxidative damage at repeats (Handsaker et al. 2025)",
  
  "MUTYH", "Pathway", "DNA_repair", NA, NA,
  "MutY DNA glycosylase", NA, "Computational",
  "Adenine DNA glycosylase, combines with OGG1 to induce CAG/CTG instability",
  
  "POLB", "Pathway", "DNA_repair", NA, NA,
  "DNA polymerase beta", NA, "Validated",
  "BER polymerase, strand displacement contributes to CAG expansion with FEN1 imbalance (Handsaker et al. 2025)",
  
  "FEN1", "Pathway", "DNA_repair", NA, NA,
  "Flap endonuclease 1", NA, "Validated",
  "5'-flap endonuclease, low striatal activity leads to CAG expansion via slipped strands (Handsaker et al. 2025)",
  
  "XRCC1", "Pathway", "DNA_repair", NA, NA,
  "X-ray repair cross-complementing 1", NA, "Validated",
  "BER scaffold protein, interacts with LIG3/POLB/PARP1, brain-enriched",
  
  "LIG3", "Pathway", "DNA_repair", NA, NA,
  "DNA ligase 3", NA, "Computational",
  "Seals nicks in BER, brain-enriched, essential for post-mitotic neurons",
  
  "PNKP", "Pathway", "DNA_repair", NA, NA,
  "Polynucleotide kinase 3'-phosphatase", NA, "Validated",
  "DNA end-processing enzyme, impaired by mHTT leading to ATM hyperactivation (Handsaker et al. 2025)",
  
  "NEIL1", "Pathway", "DNA_repair", NA, NA,
  "Nei-like DNA glycosylase 1", NA, "Computational",
  "Removes oxidized pyrimidines, BER pathway",
  
  "NEIL2", "Pathway", "DNA_repair", NA, NA,
  "Nei-like DNA glycosylase 2", NA, "Computational",
  "DNA glycosylase, processes oxidative DNA damage in BER",
  
  "PARP1", "Pathway", "DNA_repair", NA, NA,
  "Poly(ADP-ribose) polymerase 1", NA, "Computational",
  "DNA damage sensor, activates BER, interacts with XRCC1",
  
  # === DNA DAMAGE RESPONSE KINASES ===
  "ATM", "Pathway", "DNA_repair", NA, NA,
  "Ataxia telangiectasia mutated", NA, "Validated",
  "DDR kinase, hyperactivated in HD, inhibition reduces mHTT toxicity (Handsaker et al. 2025)",
  
  "ATR", "Pathway", "DNA_repair", NA, NA,
  "ATM and Rad3-related", NA, "Validated",
  "DDR kinase, inhibition increases CAG expansions/contractions MSH2/XPA-dependent (Handsaker et al. 2025)",
  
  "PRKDC", "Pathway", "DNA_repair", NA, NA,
  "DNA-dependent protein kinase catalytic subunit", NA, "Computational",
  "DNA-PKcs, binds DSBs with Ku80 for NHEJ repair, activates DDR",
  
  # === NUCLEOTIDE EXCISION REPAIR ===
  "XPA", "Pathway", "DNA_repair", NA, NA,
  "Xeroderma pigmentosum group A", NA, "Computational",
  "NER damage recognition, ATR-mediated CAG expansion/contraction depends on MSH2 and XPA",
  
  "ERCC1", "Pathway", "DNA_repair", NA, NA,
  "ERCC excision repair 1", NA, "Computational",
  "NER endonuclease, compromised NER exhibits PD-like pathology in mice",
  
  # === SINGLE-STRAND BREAK REPAIR ===
  "APTX", "Pathway", "DNA_repair", NA, NA,
  "Aprataxin", NA, "Computational",
  "DNA end-processing enzyme, mutations cause ataxia, required for neuronal SSBR",
  
  "TDP1", "Pathway", "DNA_repair", NA, NA,
  "Tyrosyl-DNA phosphodiesterase 1", NA, "Computational",
  "Removes topoisomerase I-DNA complexes, required for neuronal SSBR with ROS damage"
)

dna_repair_markers <- bind_rows(dna_repair_markers, dna_repair_data)

# Add metadata
dna_repair_markers <- dna_repair_markers %>%
  dplyr::mutate(
    database_source = "Literature_curated",
    source_type = "GWAS_modifiers",
    source_detail = "Handsaker2025_plus_DNA_repair_reviews",
    article_source = "Handsaker et al. 2025 + DNA repair literature",
    PMID = "38242108",
    methodology = "Single-cell CAG measurement, GWAS",
    source_organism = "Homo sapiens",
    marker_specificity = "DNA_repair_somatic_expansion",
    date_added = Sys.Date(),
    curator = "EK",
    notes = "DNA repair genes modify HD onset and drive somatic CAG expansion. MMR promotes expansion, BER initiates via OGG1/FEN1/POLB imbalance. Genetic polymorphisms affect disease timing.",
    source_table_id = "dna_repair_somatic_expansion"
  )

save_marker_table(dna_repair_markers, "dna_repair_somatic_expansion")
