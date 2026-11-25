# 08_jurga2020.R
#
# Jurga et al. 2020 (PMID 32655581), review of microglia and macrophage markers.
# Markers hand-typed from the review, written to data/individual_tables/jurga2020_main_corrected.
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

# Manual entry for Jurga et al., 2020 - Microglia and macrophage markers
# General, resident, macrophage, M1 and M2 markers. MRC1 and CD163 are entered twice on
# purpose, once as perivascular macrophage markers and once as M2 activation markers.
jurga2020_main <- tribble(
  ~gene_symbol, ~cell_class, ~cell_type, ~cell_subtype, ~cell_sub_subtype, 
  ~gene_function, ~striatal_compartment, ~marker_confidence, ~citation_text,
  
  # ===== GENERAL MICROGLIA MARKERS (regardless of activation state) =====
  
  # === Surface/Membrane Proteins ===
  "AIF1", "Microglia", "Microglia", "General marker", NA,
  "Calcium-binding adapter (IBA1)", NA, "Validated",
  "The most commonly used protein marker of microglia activation is an elevated level of IBA-1. This is a member of the calcium-binding protein group... Its functions are related to the reorganization of microglial cytoskeleton and support of the phagocytosis process.",
  
  "ITGAM", "Microglia", "Microglia", "General marker", NA,
  "Integrin alpha M (CD11b, CR3A)", NA, "Validated",
  "The popular microglia marker protein CD11b (also known as integrin alpha M, ITGAM; complement receptor 3 alpha, CR3A) is an alpha subunit that, along with CD18 (also named integrin beta chain-2, ITGB2), constructs an integrin complement receptor 3 (CR3, also known as macrophage 1 antigen, MAC-1).",
  
  "CD68", "Microglia", "Microglia", "General marker", NA,
  "Macrosialin (lysosomal protein)", NA, "Validated",
  "CD68 receptor, macrosialin, is a transmembrane protein localized in cellular, lysosomal, and endosomal membranes of monocytes and macrophages/microglia. This protein level is strongly upregulated during inflammation and has the ability to internalize from the cell surface to endosomes immediately after stimulation.",
  
  "CD14", "Microglia", "Microglia", "General marker", NA,
  "TLR co-receptor", NA, "Validated",
  "CD14 is a co-receptor for transmembrane TLR4 and endosomal TLR7/9, presenting antigens to them.",
  
  "PTPRC", "Microglia", "Microglia", "General marker", NA,
  "Receptor tyrosine phosphatase (CD45)", NA, "Validated",
  "The structure of CD45 (also known as receptor-type tyrosine-protein phosphatase C, PTPRC) includes an enzymatic subunit, and CD45 is a positive regulator of T-cell activation. In the adult brain, subtle differences in CD45 protein amount can be detected between microglia expressing CD11b+/CD45low and macrophages expressing CD11b+/CD45high. CD45 expression increases in microglia upon inflammation and with aging.",
  
  "CD80", "Microglia", "Microglia", "General marker", NA,
  "Co-stimulatory receptor (B7-1)", NA, "Validated",
  "CD80 and CD86 (also known as B7–1 and B7–2, respectively), CD28, and intercellular adhesion molecule 1 (ICAM1) generate co-stimulatory signals after MHCII activation.",
  
  "CSF1R", "Microglia", "Microglia", "General marker", NA,
  "Colony-stimulating factor 1 receptor (CD115)", NA, "Validated",
  "CD115 (macrophage colony-stimulating factor 1 receptor, M-CSF-R, or colony-stimulating factor 1 receptor, CSF-1R) belongs to the cell-surface receptor tyrosine kinase family. CD115 recognizes pro-inflammatory ligands like IL-34 or CSF-1, which are cytokines controlling the proliferation, differentiation, and general functioning of macrophages/microglia. CD115 depletion or inhibition leads to robust microglia death.",
  
  "CX3CR1", "Microglia", "Microglia", "General marker", NA,
  "Fractalkine receptor", NA, "Validated",
  "Protein CX3CR1 is a transmembrane, G-coupled CX3CL1 (fractalkine) receptor mediating its functions related to microglia migration and adhesion.",
  
  "ADGRE1", "Microglia", "Microglia", "General marker", NA,
  "Cell surface glycoprotein (F4/80, EMR1)", NA, "Validated",
  "The cell surface glycoprotein, F4/80 (also known as adhesion G protein-coupled receptor E1 or EGF-like module-containing mucin-like hormone receptor-like 1, EMR1), is described as one of the most specific markers of murine macrophages and microglia while its expression in human was not confirmed. NOTE: Mouse-specific marker, not expressed in human.",
  
  "FCER1G", "Microglia", "Microglia", "General marker", NA,
  "IgE receptor", NA, "Validated",
  "FCER1G is high-affinity IgE receptor, which associates with pattern recognition, C-type lectin-like receptor CLEC4D, and CLEC4E. This induces downstream signaling leading to the maturation of antigen-presenting cells.",
  
  "FCGR3B", "Microglia", "Microglia", "General marker", NA,
  "Fc receptor (CD16)", NA, "Validated",
  "CD16 (low-affinity immunoglobulin gamma Fc region receptor III-B) is an Fc receptor detecting IgG antibodies and engaged in phagocytosis processes.",
  
  # === Intracellular Proteins - MOST SPECIFIC RESIDENT MICROGLIA MARKERS ===
  "TMEM119", "Microglia", "Microglia", "Resident microglia (specific)", NA,
  "Transmembrane protein 119", NA, "Validated",
  "To the current knowledge, the most specific general microglia markers are transmembrane protein 119 (TMEM119) and purinergic receptor P2Y12R. TMEM119 was indicated to allow microglia to be distinguished from peripheral macrophages.",
  
  "P2RY12", "Microglia", "Microglia", "Resident microglia (specific)", NA,
  "Purinergic receptor P2Y12", NA, "Validated",
  "P2Y12R is a metabotropic purinoceptor detecting nucleotides like ATP, being released during injuries. It is considered along with TMEM119 as one of the most specific microglial markers, expressed only by yolk sac-derived cells.",
  
  "HEXB", "Microglia", "Microglia", "Resident microglia (specific)", NA,
  "β-hexosaminidase subunit β", NA, "Validated",
  "The development of microglia and maintenance of their identity relies on the transcription factors SALL1 and Pu.1... This was confirmed in human microglial cells, which exclusively expressed P2Y12R and TMEM119 with additional high expression of... HexB.",
  
  "SPI1", "Microglia", "Microglia", "General marker", NA,
  "Transcription factor (Pu.1)", NA, "Validated",
  "The development of microglia and maintenance of their identity relies on the transcription factors SALL1 and Pu.1. The transcription factors Pu.1 and Myb were also indicated to allow microglia (Pu.1-dependent transcription) to be distinguished from peripheral macrophages (Myb-dependent).",
  
  "SALL1", "Microglia", "Microglia", "General marker", NA,
  "Transcription factor", NA, "Validated",
  "The development of microglia and maintenance of their identity relies on the transcription factors SALL1 and Pu.1.",
  
  "VIM", "Microglia", "Microglia", "General marker", NA,
  "Vimentin (intermediate filament)", NA, "Validated",
  "Vimentin, the major intermediate filament, is also used as a general marker of microglia (or macrophages). During inflammation, it is cleaved by calpains into short fragments that shuttle signaling molecules (like MAP-kinases) to the nucleus.",
  
  "FTH1", "Microglia", "Microglia", "General marker", NA,
  "Ferritin heavy chain", NA, "Validated",
  "Another important microglial multimeric complex protein is ferritin, which is responsible for iron storage and its homeostasis and is upregulated due to microglia activation.",
  
  "FCRLS", "Microglia", "Microglia", "Resident microglia (specific)", NA,
  "Fc receptor-like S", NA, "Validated",
  "Listed as TGFβ-dependent signaling marker for microglia distinction from peripheral macrophages.",
  
  "SIRPA", "Microglia", "Microglia", "General marker", NA,
  "Signal regulatory protein alpha", NA, "Validated",
  "neuronal CD47 and sialylation are cell-surface proteins recognized by microglial signal regulatory protein α (SIRPα; Barclay and Van den Berg, 2014) and Siglec receptors.",
  
  "SLC2A5", "Microglia", "Microglia", "General marker", NA,
  "Glucose/fructose transporter (GLUT5)", NA, "Validated",
  "the glucose transporter GLUT5 (SLC2A5), which is classified, however, as a fructose transporter because of its affinity levels, is exclusively microglial.",
  
  "SIGLECH", "Microglia", "Microglia", "Resident microglia (specific)", NA,
  "Sialic acid-binding Ig-like lectin H", NA, "Validated",
  "Siglec-H was also indicated as a marker for microglia in mice, absent from CNS-associated macrophages and CNS-infiltrating monocytes except for a minor subset of cells. NOTE: Mouse-specific marker.",
  
  # ===== PERIVASCULAR MACROPHAGE MARKERS (vs resident microglia) =====
  # NOTE: CD206 and CD163 also serve as M2 activation markers - see M2 section
  "MRC1", "Microglia", "Perivascular macrophage", NA, NA,
  "Mannose receptor (CD206)", NA, "Validated",
  "Three main markers were chosen to distinguish perivascular macrophages (CD11b+/CD206high/CD163+) from resident microglia (CD11b+/CD206low/−/CD163−). It has to be noted that, despite undetectable levels in physiological conditions, CD206 and CD163 are expressed in the activated M2 anti-inflammatory microglial phenotype.",
  
  "CD163", "Microglia", "Perivascular macrophage", NA, NA,
  "Scavenger receptor", NA, "Validated",
  "Three main markers were chosen to distinguish perivascular macrophages (CD11b+/CD206high/CD163+) from resident microglia (CD11b+/CD206low/−/CD163−). It has to be noted that, despite undetectable levels in physiological conditions, CD206 and CD163 are expressed in the activated M2 anti-inflammatory microglial phenotype.",
  
  "CD44", "Microglia", "Infiltrating macrophage", NA, NA,
  "Hyaluronic acid receptor", NA, "Validated",
  "One of the distinct molecules is the CD44 marker reported to be expressed only by infiltrating cells and not on resident microglia. NOTE: ABSENT in microglia, PRESENT in infiltrating macrophages.",
  
  "SIGLEC1", "Microglia", "Infiltrating macrophage", NA, NA,
  "Sialoadhesin (CD169)", NA, "Validated",
  "examining the gene transcription of adult microglia compared to peripheral cells has suggested that microglia lack CD169. NOTE: ABSENT in microglia, PRESENT in macrophages.",
  
  # ===== ACTIVATED MICROGLIA MARKERS (common to M1 and M2) =====
  "CD40", "Microglia", "Microglia", "Activated (M1/M2 common)", NA,
  "TNF receptor superfamily member 5", NA, "Validated",
  "CD40 (tumor necrosis factor receptor superfamily member 5) induces signal-regulated kinase (ERK) activation and immune factor secretion.",
  
  "CD86", "Microglia", "Microglia", "Activated (M1/M2 common)", NA,
  "Co-stimulatory receptor (B7-2)", NA, "Validated",
  "Levels of CD86 (also known as T-lymphocyte activation antigen CD86 or B7–2), a membrane co-stimulatory receptor responsible for immune cell proliferation and IL-2 production, as well as CD40, are upregulated in activated M1 microglia.",
  
  "HLA-DRA", "Microglia", "Microglia", "Activated (M1/M2 common)", NA,
  "MHC class II (antigen presentation)", NA, "Validated",
  "MHC II complex mobilizes immune cells to inflammatory response in pathological conditions.",
  
  "FCGR2A", "Microglia", "Microglia", "Activated (M1/M2 common)", NA,
  "Fc receptor (CD32)", NA, "Validated",
  "CD32 cluster of differentiation 32 low-affinity immunoglobulin gamma Fc region receptor II membrane receptor for the Fc region of IgG; induces inflammatory signals.",
  
  "TSPO", "Microglia", "Microglia", "Activated (M1/M2 common)", NA,
  "Translocator protein", NA, "Validated",
  "Activation of rat microglia in vitro by LPS and IFNγ increases the amount of mitochondria and is associated with increased expression of TSPO. TSPO can serve as an excellent pro-inflammatory activation marker.",
  
  "MKI67", "Microglia", "Microglia", "Activated (proliferating)", NA,
  "Ki-67 (proliferation marker)", NA, "Validated",
  "activated microglia have enhanced expression of proliferation markers from different cell-cycle phases: Ki-67 (G1, S and G2 phase, mitosis), cyclin A (S and G2 phase, mitosis), and cyclin B (mitosis).",
  
  "MMP9", "Microglia", "Microglia", "Activated (M1/M2 common)", NA,
  "Matrix metalloproteinase 9", NA, "Validated",
  "matrix metalloproteinases regulate the bioavailability of cytokines and chemokines in inflammation... MMP-9 promotes pro-inflammatory IL-1β maturation.",
  
  "MMP12", "Microglia", "Microglia", "Activated (M1/M2 common)", NA,
  "Matrix metalloproteinase 12", NA, "Validated",
  "regulates bioavailability of cytokines and chemokines in inflammation.",
  
  # ===== M1 PRO-INFLAMMATORY PHENOTYPE =====
  
  # === M1 TRANSCRIPTION FACTORS (Master Regulators) ===
  "STAT1", "Microglia", "Microglia", "M1 pro-inflammatory", "Transcription factor",
  "STAT1 pathway activation", NA, "Validated",
  "Classical M1 blood cell-derived macrophage polarization is activated by the TLR- and IFN-mediated signal transducer and activator of transcription 1 (STAT1) signaling pathway.",
  
  "IRF5", "Microglia", "Microglia", "M1 pro-inflammatory", "Transcription factor",
  "Interferon regulatory factor 5", NA, "Validated",
  "In consequence, transcription factor interferon regulatory factor 5 (IRF5) undergoes upregulation and stimulates the production of pro-inflammatory factors such as IL-12, IL-23, and TNF.",
  
  "NFKB1", "Microglia", "Microglia", "M1 pro-inflammatory", "Transcription factor",
  "Nuclear factor kappa B subunit 1", NA, "Validated",
  "iNOS promotes the synthesis of inflammatory factors (IL-6) and is related with expression of transcription factors (e.g., IRF-1 and NF-κB)",
  
  # === M1 ENZYMATIC MARKERS ===
  "NOS2", "Microglia", "Microglia", "M1 pro-inflammatory", "Enzymatic",
  "Inducible nitric oxide synthase (iNOS)", NA, "Validated",
  "iNOS is an enzyme producing NO from L-arginine. Its functions in organisms are diverse, but in microglia, it promotes response against tumors and pathogens via NO production. The level of iNOS in quiescent glia is almost undetectable.",
  
  # === M1 PRO-INFLAMMATORY CYTOKINES ===
  "IL1B", "Microglia", "Microglia", "Cytokine", "M1 pro-inflammatory",
  "Interleukin-1 beta", NA, "Validated",
  "Pro-inflammatory cytokines (such as the IL-1 family, IL-6, IL-12, IL-17, IL-18, IL-23, TNFα, and IFNγ) are responsible for the maintenance of inflammation.",
  
  "IL6", "Microglia", "Microglia", "Cytokine", "M1 pro-inflammatory",
  "Interleukin-6", NA, "Validated",
  "Pro-inflammatory cytokines (such as the IL-1 family, IL-6, IL-12, IL-17, IL-18, IL-23, TNFα, and IFNγ) are responsible for the maintenance of inflammation.",
  
  "IL12A", "Microglia", "Microglia", "Cytokine", "M1 pro-inflammatory",
  "Interleukin-12 subunit alpha", NA, "Validated",
  "Pro-inflammatory cytokines (such as the IL-1 family, IL-6, IL-12, IL-17, IL-18, IL-23, TNFα, and IFNγ) are responsible for the maintenance of inflammation.",
  
  "IL12B", "Microglia", "Microglia", "Cytokine", "M1 pro-inflammatory",
  "Interleukin-12 subunit beta", NA, "Validated",
  "Pro-inflammatory cytokines (such as the IL-1 family, IL-6, IL-12, IL-17, IL-18, IL-23, TNFα, and IFNγ) are responsible for the maintenance of inflammation.",
  
  "IL17A", "Microglia", "Microglia", "Cytokine", "M1 pro-inflammatory",
  "Interleukin-17A", NA, "Validated",
  "Pro-inflammatory cytokines (such as the IL-1 family, IL-6, IL-12, IL-17, IL-18, IL-23, TNFα, and IFNγ) are responsible for the maintenance of inflammation.",
  
  "IL18", "Microglia", "Microglia", "Cytokine", "M1 pro-inflammatory",
  "Interleukin-18", NA, "Validated",
  "Pro-inflammatory cytokines (such as the IL-1 family, IL-6, IL-12, IL-17, IL-18, IL-23, TNFα, and IFNγ) are responsible for the maintenance of inflammation.",
  
  "IL23A", "Microglia", "Microglia", "Cytokine", "M1 pro-inflammatory",
  "Interleukin-23 subunit alpha", NA, "Validated",
  "Pro-inflammatory cytokines (such as the IL-1 family, IL-6, IL-12, IL-17, IL-18, IL-23, TNFα, and IFNγ) are responsible for the maintenance of inflammation.",
  
  "TNF", "Microglia", "Microglia", "Cytokine", "M1 pro-inflammatory",
  "Tumor necrosis factor alpha", NA, "Validated",
  "Pro-inflammatory cytokines (such as the IL-1 family, IL-6, IL-12, IL-17, IL-18, IL-23, TNFα, and IFNγ) are responsible for the maintenance of inflammation.",
  
  "IFNG", "Microglia", "Microglia", "Cytokine", "M1 pro-inflammatory",
  "Interferon gamma", NA, "Validated",
  "Pro-inflammatory cytokines (such as the IL-1 family, IL-6, IL-12, IL-17, IL-18, IL-23, TNFα, and IFNγ) are responsible for the maintenance of inflammation.",
  
  # === M1 PRO-INFLAMMATORY CHEMOKINES ===
  "CCL5", "Microglia", "Microglia", "Chemokine", "M1 pro-inflammatory",
  "C-C motif chemokine ligand 5 (RANTES)", NA, "Validated",
  "The role of chemokines (e.g., CCL5, CCL20, CXCL1, CXCL9, CXCL10) is to recruit immune cells.",
  
  "CCL20", "Microglia", "Microglia", "Chemokine", "M1 pro-inflammatory",
  "C-C motif chemokine ligand 20", NA, "Validated",
  "The role of chemokines (e.g., CCL5, CCL20, CXCL1, CXCL9, CXCL10) is to recruit immune cells.",
  
  "CXCL1", "Microglia", "Microglia", "Chemokine", "M1 pro-inflammatory",
  "C-X-C motif chemokine ligand 1", NA, "Validated",
  "The role of chemokines (e.g., CCL5, CCL20, CXCL1, CXCL9, CXCL10) is to recruit immune cells.",
  
  "CXCL9", "Microglia", "Microglia", "Chemokine", "M1 pro-inflammatory",
  "C-X-C motif chemokine ligand 9", NA, "Validated",
  "The role of chemokines (e.g., CCL5, CCL20, CXCL1, CXCL9, CXCL10) is to recruit immune cells.",
  
  "CXCL10", "Microglia", "Microglia", "Chemokine", "M1 pro-inflammatory",
  "C-X-C motif chemokine ligand 10", NA, "Validated",
  "The role of chemokines (e.g., CCL5, CCL20, CXCL1, CXCL9, CXCL10) is to recruit immune cells.",
  
  # ===== M2 ANTI-INFLAMMATORY PHENOTYPE =====
  
  # === M2 TRANSCRIPTION FACTORS (Master Regulators) - CRITICAL! ===
  "STAT3", "Microglia", "Microglia", "M2 anti-inflammatory", "Transcription factor",
  "STAT3 pathway activation via IL-10", NA, "Validated",
  "Alternative M2 macrophages, on the other hand, engage the STAT6 pathway via IL-4 and IL-13 induction or STAT3 via IL-10.",
  
  "STAT6", "Microglia", "Microglia", "M2 anti-inflammatory", "Transcription factor",
  "STAT6 pathway activation via IL-4/IL-13", NA, "Validated",
  "Alternative M2 macrophages, on the other hand, engage the STAT6 pathway via IL-4 and IL-13 induction or STAT3 via IL-10.",
  
  "PPARG", "Microglia", "Microglia", "M2 anti-inflammatory", "Transcription factor",
  "PPARγ transcription factor", NA, "Validated",
  "This pathway induces CD206 (also known as mannose receptor MRC1), FIZZ1 (also known as resistin-like α), or Ym1 (known as chitinase 3–like 3, CHI3L3), peroxisome proliferator-activated receptors gamma and delta (PPARγ, PPARδ), and ARG1. M2 activation is induced by the presence of IL-4, IL-13, or IL-10, ligation of Fc receptors, or activation of PPARγ transcription factor.",
  
  "PPARD", "Microglia", "Microglia", "M2 anti-inflammatory", "Transcription factor",
  "PPARδ transcription factor", NA, "Validated",
  "This pathway induces CD206 (also known as mannose receptor MRC1), FIZZ1 (also known as resistin-like α), or Ym1 (known as chitinase 3–like 3, CHI3L3), peroxisome proliferator-activated receptors gamma and delta (PPARγ, PPARδ), and ARG1.",
  
  # === M2 SURFACE MARKERS (also listed under macrophages) ===
  "MRC1", "Microglia", "Microglia", "M2 anti-inflammatory", "Surface marker",
  "Mannose receptor (CD206)", NA, "Validated",
  "CD206, a receptor localized in cellular and endosomal membranes that is responsible for endocytosis processes via detection of pathogenic glycoproteins and polysaccharide chains. It has to be noted that, despite undetectable levels in physiological conditions, CD206 and CD163 are expressed in the activated M2 anti-inflammatory microglial phenotype.",
  
  "CD163", "Microglia", "Microglia", "M2 anti-inflammatory", "Surface marker",
  "Hemoglobin scavenger receptor", NA, "Validated",
  "The hemoglobin scavenger receptor CD163 is responsible for clearing oxidative hemoglobin, which, in consequence, leads to subsequent degradation of heme by heme oxygenase-1 (HO-1) and production of Fe2+, CO, and the anti-inflammatory metabolites. It has to be noted that, despite undetectable levels in physiological conditions, CD206 and CD163 are expressed in the activated M2 anti-inflammatory microglial phenotype.",
  
  # === M2 ENZYMATIC MARKERS (Mouse-specific!) ===
  "ARG1", "Microglia", "Microglia", "M2 anti-inflammatory", "Enzymatic",
  "Arginase 1", NA, "Validated",
  "ARG1 is an enzyme converting an amino acid arginine into ornithine and urea, further metabolized to proline and polyamides needed for wound healing or tissue remodeling; expressed in mice, not confirmed in human. The overexpression of ARG1 leads to downregulation of NO production and iNOS expression, which enables M1/M2 distinction. NOTE: Competes with iNOS for arginine substrate - ARG1/iNOS ratio used to determine M1/M2 balance.",
  
  "CHI3L3", "Microglia", "Microglia", "M2 anti-inflammatory", "Enzymatic",
  "Chitinase-like protein 3 (Ym1)", NA, "Validated",
  "Ym1 and FIZZ1 are factors whose release is dependent on the levels of anti-inflammatory cytokines IL-4 and IL-13. heparin-binding lectin; prevents degradation of extracellular matrix components; expressed in mice, not confirmed in human.",
  
  "RETNLA", "Microglia", "Microglia", "M2 anti-inflammatory", "Enzymatic",
  "Resistin-like alpha (FIZZ1)", NA, "Validated",
  "Ym1 and FIZZ1 are factors whose release is dependent on the levels of anti-inflammatory cytokines IL-4 and IL-13. mediates interactions between sensory nerves and inflammatory cells in lung; blocks nerve growth factor-induced survival of dorsal root ganglion neurons; expressed in mice, not confirmed in human.",
  
  # === M2 ANTI-INFLAMMATORY CYTOKINES ===
  "IL4", "Microglia", "Microglia", "Cytokine", "M2 anti-inflammatory",
  "Interleukin-4", NA, "Validated",
  "M2 activation is induced by the presence of IL-4, IL-13, or IL-10. IL-4 engages STAT6 pathway.",
  
  "IL10", "Microglia", "Microglia", "Cytokine", "M2 anti-inflammatory",
  "Interleukin-10", NA, "Validated",
  "M2 activation is induced by the presence of IL-4, IL-13, or IL-10. IL-10 engages STAT3 pathway. To identify the predominance of M1 or M2 phenotype in a tissue or culture, the ratios of marker amounts of both states can be compared, e.g., IL-12 released by M1 microglia and IL-10 released by M2 cells.",
  
  "IL13", "Microglia", "Microglia", "Cytokine", "M2 anti-inflammatory",
  "Interleukin-13", NA, "Validated",
  "M2 activation is induced by the presence of IL-4, IL-13, or IL-10. IL-13 engages STAT6 pathway.",
  
  "TGFB1", "Microglia", "Microglia", "Cytokine", "M2 anti-inflammatory",
  "Transforming growth factor beta 1", NA, "Validated",
  "The effect of this activation is release of anti-inflammatory cytokines (such as IL-10 and TGFβ), growth factors (insulin-like growth factor I, fibroblast growth factor), colony-stimulating factor 1 (CSF-1), neurotrophic factors (nerve growth factor, brain-derived neurotrophic factor, neurotrophins 4/5, glial cell–derived neurotrophic factor) and pro-survival factor progranulin.",
  
  "IL1RN", "Microglia", "Microglia", "Cytokine", "M2 anti-inflammatory",
  "Interleukin-1 receptor antagonist (IL-1Ra)", NA, "Validated",
  "anti-inflammatory cytokines are also used as M2 phenotype markers: IL-1 receptor antagonist (IL-1Ra), IL-4, TGFβ, and IL-10",
  
  "IL4R", "Microglia", "Microglia", "Cytokine", "M2 anti-inflammatory",
  "Interleukin-4 receptor alpha", NA, "Validated",
  "common IL-4 and IL-13 receptor antagonist (IL-4Ra)",
  
  # === M2 ANTI-INFLAMMATORY CHEMOKINES ===
  "CCL2", "Microglia", "Microglia", "Chemokine", "M2 anti-inflammatory",
  "C-C motif chemokine ligand 2 (MCP-1)", NA, "Validated",
  "chemokines (e.g., CCL2, CCL22, CCL17, CCL24) are secreted by M2 microglia in order to shut down the ongoing inflammation.",
  
  "CCL17", "Microglia", "Microglia", "Chemokine", "M2 anti-inflammatory",
  "C-C motif chemokine ligand 17 (TARC)", NA, "Validated",
  "chemokines (e.g., CCL2, CCL22, CCL17, CCL24) are secreted by M2 microglia in order to shut down the ongoing inflammation.",
  
  "CCL22", "Microglia", "Microglia", "Chemokine", "M2 anti-inflammatory",
  "C-C motif chemokine ligand 22 (MDC)", NA, "Validated",
  "chemokines (e.g., CCL2, CCL22, CCL17, CCL24) are secreted by M2 microglia in order to shut down the ongoing inflammation.",
  
  "CCL24", "Microglia", "Microglia", "Chemokine", "M2 anti-inflammatory",
  "C-C motif chemokine ligand 24 (Eotaxin-2)", NA, "Validated",
  "chemokines (e.g., CCL2, CCL22, CCL17, CCL24) are secreted by M2 microglia in order to shut down the ongoing inflammation.",
  
  # === M2 GROWTH FACTORS & NEUROTROPHIC FACTORS ===
  "BDNF", "Microglia", "Microglia", "Growth factor", "M2 anti-inflammatory",
  "Brain-derived neurotrophic factor", NA, "Validated",
  "The effect of this activation is release of anti-inflammatory cytokines (such as IL-10 and TGFβ), growth factors (insulin-like growth factor I, fibroblast growth factor), colony-stimulating factor 1 (CSF-1), neurotrophic factors (nerve growth factor, brain-derived neurotrophic factor, neurotrophins 4/5, glial cell–derived neurotrophic factor) and pro-survival factor progranulin.",
  
  "CSF1", "Microglia", "Microglia", "Growth factor", "M2 anti-inflammatory",
  "Colony-stimulating factor 1", NA, "Validated",
  "The effect of this activation is release of anti-inflammatory cytokines (such as IL-10 and TGFβ), growth factors (insulin-like growth factor I, fibroblast growth factor), colony-stimulating factor 1 (CSF-1), neurotrophic factors (nerve growth factor, brain-derived neurotrophic factor, neurotrophins 4/5, glial cell–derived neurotrophic factor) and pro-survival factor progranulin.",
  
  "FGF2", "Microglia", "Microglia", "Growth factor", "M2 anti-inflammatory",
  "Fibroblast growth factor 2", NA, "Validated",
  "The effect of this activation is release of anti-inflammatory cytokines (such as IL-10 and TGFβ), growth factors (insulin-like growth factor I, fibroblast growth factor), colony-stimulating factor 1 (CSF-1), neurotrophic factors (nerve growth factor, brain-derived neurotrophic factor, neurotrophins 4/5, glial cell–derived neurotrophic factor) and pro-survival factor progranulin.",
  
  "GDNF", "Microglia", "Microglia", "Growth factor", "M2 anti-inflammatory",
  "Glial cell-derived neurotrophic factor", NA, "Validated",
  "The effect of this activation is release of anti-inflammatory cytokines (such as IL-10 and TGFβ), growth factors (insulin-like growth factor I, fibroblast growth factor), colony-stimulating factor 1 (CSF-1), neurotrophic factors (nerve growth factor, brain-derived neurotrophic factor, neurotrophins 4/5, glial cell–derived neurotrophic factor) and pro-survival factor progranulin.",
  
  "IGF1", "Microglia", "Microglia", "Growth factor", "M2 anti-inflammatory",
  "Insulin-like growth factor 1", NA, "Validated",
  "The effect of this activation is release of anti-inflammatory cytokines (such as IL-10 and TGFβ), growth factors (insulin-like growth factor I, fibroblast growth factor), colony-stimulating factor 1 (CSF-1), neurotrophic factors (nerve growth factor, brain-derived neurotrophic factor, neurotrophins 4/5, glial cell–derived neurotrophic factor) and pro-survival factor progranulin.",
  
  "NGF", "Microglia", "Microglia", "Growth factor", "M2 anti-inflammatory",
  "Nerve growth factor", NA, "Validated",
  "The effect of this activation is release of anti-inflammatory cytokines (such as IL-10 and TGFβ), growth factors (insulin-like growth factor I, fibroblast growth factor), colony-stimulating factor 1 (CSF-1), neurotrophic factors (nerve growth factor, brain-derived neurotrophic factor, neurotrophins 4/5, glial cell–derived neurotrophic factor) and pro-survival factor progranulin.",
  
  "NTF4", "Microglia", "Microglia", "Growth factor", "M2 anti-inflammatory",
  "Neurotrophin 4/5", NA, "Validated",
  "The effect of this activation is release of anti-inflammatory cytokines (such as IL-10 and TGFβ), growth factors (insulin-like growth factor I, fibroblast growth factor), colony-stimulating factor 1 (CSF-1), neurotrophic factors (nerve growth factor, brain-derived neurotrophic factor, neurotrophins 4/5, glial cell–derived neurotrophic factor) and pro-survival factor progranulin.",
  
  "GRN", "Microglia", "Microglia", "Growth factor", "M2 anti-inflammatory",
  "Progranulin (pro-survival factor)", NA, "Validated",
  "The effect of this activation is release of anti-inflammatory cytokines (such as IL-10 and TGFβ), growth factors (insulin-like growth factor I, fibroblast growth factor), colony-stimulating factor 1 (CSF-1), neurotrophic factors (nerve growth factor, brain-derived neurotrophic factor, neurotrophins 4/5, glial cell–derived neurotrophic factor) and pro-survival factor progranulin."
  
) %>%
  mutate(
    # === AUTO-FILL ANATOMICAL ===
    brain_region = "Brain (pan-CNS)",
    brain_subregion = NA_character_,
    
    # === AUTO-FILL FUNCTIONAL (NA for glia) ===
    neurotransmitter = NA_character_,
    pathway = NA_character_,
    projection_type = NA_character_,
    
    # === AUTO-FILL SOURCE INFORMATION ===
    database_source = "Literature_curated",
    source_type = "review_article",
    source_detail = "comprehensive_review_microglia_markers",
    article_source = "Jurga et al., 2020",
    PMID = "32655581",
    methodology = "Literature review; immunohistochemistry; flow cytometry; transcriptomics; protein validation",
    n_sources = 1L,
    source_organism = "Mouse and Human (species noted where different)",
    
    # === AUTO-FILL METADATA ===
    date_added = as.character(Sys.Date()),
    date_modified = NA_character_,
    curator = "EK",
    is_merged = FALSE,
    source_table_id = paste0("Jurga2020_corrected_", row_number()),
    
    # === EMPTY FIELDS FOR LATER ===
    gene_id_mouse = NA_character_,
    gene_name = NA_character_,
    molecular_function_GO = NA_character_,
    description = NA_character_,
    cell_ontology_id = NA_character_,
    marker_specificity = case_when(
      gene_symbol %in% c("TMEM119", "P2RY12", "HEXB", "FCRLS", "SIGLECH") ~ "Resident microglia-specific",
      gene_symbol %in% c("MRC1", "CD163") & cell_type == "Perivascular macrophage" ~ "Perivascular macrophage-specific",
      gene_symbol %in% c("MRC1", "CD163") & cell_subtype == "M2 anti-inflammatory" ~ "M2 anti-inflammatory activation",
      gene_symbol %in% c("CD44", "SIGLEC1") ~ "Infiltrating macrophage-specific",
      cell_sub_subtype == "Transcription factor" & cell_subtype == "M1 pro-inflammatory" ~ "M1 master regulator",
      cell_sub_subtype == "Transcription factor" & cell_subtype == "M2 anti-inflammatory" ~ "M2 master regulator",
      cell_subtype == "M1 pro-inflammatory" ~ "M1 pro-inflammatory activation",
      cell_subtype == "M2 anti-inflammatory" ~ "M2 anti-inflammatory activation",
      cell_subtype == "Activated (M1/M2 common)" ~ "Pan-activated microglia",
      cell_sub_subtype == "M1 pro-inflammatory" ~ "M1 secreted factor",
      cell_sub_subtype == "M2 anti-inflammatory" ~ "M2 secreted factor",
      TRUE ~ "Pan-microglia"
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
      gene_symbol == "ADGRE1" ~ "Mouse-specific (F4/80), not expressed in human",
      gene_symbol == "SIGLECH" ~ "Mouse-specific marker",
      gene_symbol %in% c("ARG1", "CHI3L3", "RETNLA") ~ "Mouse-specific M2 marker, not confirmed in human",
      gene_symbol == "PTPRC" ~ "CD45low in microglia, CD45high in macrophages - quantitative difference for discrimination",
      gene_symbol == "MRC1" & cell_type == "Perivascular macrophage" ~ "CD206: HIGH in perivascular macrophages, LOW/absent in resting microglia, UPREGULATED in M2 activated microglia",
      gene_symbol == "CD163" & cell_type == "Perivascular macrophage" ~ "CD163: PRESENT in perivascular macrophages, ABSENT in resting microglia, UPREGULATED in M2 activated microglia",
      gene_symbol == "CD14" ~ "CD14high/CD16- = M1 pattern; CD14low/CD16+ = M2 pattern - ratio-based discrimination",
      gene_symbol %in% c("TMEM119", "P2RY12") ~ "MOST SPECIFIC markers for resident microglia vs peripheral macrophages",
      gene_symbol == "CSF1R" ~ "Critical for microglia survival - depletion causes cell death",
      gene_symbol == "NOS2" ~ "Almost undetectable in quiescent microglia, strongly upregulated in M1. Competes with ARG1 for arginine - iNOS/ARG1 ratio used for M1/M2 discrimination",
      gene_symbol == "ARG1" ~ "Competes with iNOS for arginine substrate - ARG1/iNOS ratio used to determine M1/M2 balance",
      gene_symbol == "IL10" ~ "IL-12high/IL-10low = M1; IL-12low/IL-10high = M2 - ratio-based discrimination",
      gene_symbol == "CD68" ~ "Strongly upregulated during inflammation",
      gene_symbol %in% c("STAT6", "STAT3") ~ "Master regulator of M2 polarization via IL-4/IL-13 (STAT6) or IL-10 (STAT3) pathways",
      gene_symbol %in% c("PPARG", "PPARD") ~ "Master regulator of M2 polarization - controls lipid metabolism characteristic of M2 cells",
      gene_symbol %in% c("STAT1", "IRF5", "NFKB1") ~ "Master regulator of M1 polarization",
      TRUE ~ NA_character_
    ),
    merge_conflicts = NA_character_,
    original_row_ids = NA_character_
  ) %>%
  # Reorder columns to match template
  select(all_of(names(create_empty_marker_table())))

# The file stem and source_table_id prefix (Jurga2020_corrected_) are data values that
# markers_to_GSEA_lists.Rmd matches on, so they are kept as they are.
save_marker_table(jurga2020_main, "jurga2020_main_corrected")
