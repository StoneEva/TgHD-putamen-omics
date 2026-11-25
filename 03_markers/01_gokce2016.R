# 01_gokce2016.R
#
# Gokce et al. 2016 (Cell Rep, PMID 27281218), striatal single-cell RNA-seq.
# Four tables, written to data/individual_tables/:
#   gokce2016_main                       markers hand-typed from the main text
#   gokce2016_S6_MSN_subtypes            Table S6 (mmc7.xlsx), MSN subtype clusters, Spearman correlation
#   gokce2016_S7_transcription_factors   Table S7, cell-type specific TFs, one sheet per cell type
#   gokce2016_S2_top50_celltype_markers  Table S2, top 50 markers per cell type
# Raw inputs: data/raw/articles/Gokce2016/mmc7.xlsx, Gokce_2016_S7_TFs.xlsx, Gokce_2016_S2.xlsx.

## Shared configuration. Finds the project root and defines every folder.
.config <- c("config.R", "../config.R", "../../config.R", "scripts_public/config.R")
.config <- .config[file.exists(.config)][1]
if (is.na(.config)) stop("config.R not found. Run from the project root or from scripts_public/.")
source(.config)

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readxl)
  library(purrr)
})

source(file.path(BASE_DIR, "scripts_public", "03_markers", "00_marker_schema.R"))

# ---- 1. Main text markers ----

# Manual entry for Gokce et al., 2016 - Main text markers
gokce2016_main <- tribble(
  ~gene_symbol, ~cell_class, ~cell_type, ~cell_subtype, ~cell_sub_subtype, 
  ~gene_function, ~striatal_compartment, ~marker_confidence, ~citation_text,
  
  # === NEURONS - GENERAL ===
  "TRANK1", "Neuron", "Striatal neuron", NA, NA, 
  "Unknown", NA, "Computational", 
  "Striatal neurons show the highest correlation with Trank1 (also called Lba1), whose genetic variants recently were associated with bipolar disorder",
  
  "ATP1A3", "Neuron", "Striatal neuron", NA, NA,
  "Ion transport", NA, "Computational",
  "The second highest correlating genes for striatal neurons is Atp1a3, which encodes the α3 subunit of Na+/K+-ATPase",
  
  "MYT1L", "Neuron", "Striatal neuron", NA, NA,
  "Transcription factor", NA, "Validated",
  "Interestingly, the most specific neuronal TF, Myt1l, is able to induce neuronal cell identity in vitro",
  
  # === D1-MSNs - CANONICAL ===
  "DRD1", "Neuron", "Medium spiny neuron", "D1-MSN", NA,
  "Dopamine receptor", NA, "Canonical",
  "Tac1, Drd1a and Isl1 are known to be required for D1-MSN differentiation and function",
  
  "TAC1", "Neuron", "Medium spiny neuron", "D1-MSN", NA,
  "Neuropeptide", NA, "Canonical",
  "Tac1, Drd1a and Isl1 are known to be required for D1-MSN differentiation and function",
  
  "ISL1", "Neuron", "Medium spiny neuron", "D1-MSN", NA,
  "Transcription factor", NA, "Canonical",
  "Tac1, Drd1a and Isl1 are known to be required for D1-MSN differentiation and function",
  
  "PDYN", "Neuron", "Medium spiny neuron", "D1-MSN", NA,
  "Neuropeptide", NA, "Validated",
  "The overexpression of Sp9 significantly lowered the expression of Drd1a without significantly altering the expression of D1-MSN markers Tac1, Pdyn",
  
  # === D1-MSN SUBTYPES ===
  "FOXP1", "Neuron", "Medium spiny neuron", "D1-MSN", "Foxp1-high D1",
  "Transcription factor", NA, "Computational",
  "a majority subpopulation expressing high levels of Foxp1 and Camk4",
  
  "CAMK4", "Neuron", "Medium spiny neuron", "D1-MSN", "Foxp1-high D1",
  "Kinase", NA, "Computational",
  "a majority subpopulation expressing high levels of Foxp1 and Camk4",
  
  "PCDH8", "Neuron", "Medium spiny neuron", "D1-MSN", "Pcdh8-D1",
  "Cell adhesion", NA, "Computational",
  "a minor subpopulation defined by expression of genes such as Pcdh8, Tacr1, and Adarb2 (Pcdh8-MSN)",
  
  "TACR1", "Neuron", "Medium spiny neuron", "D1-MSN", "Pcdh8-D1",
  "Neuropeptide receptor", NA, "Computational",
  "a minor subpopulation defined by expression of genes such as Pcdh8, Tacr1, and Adarb2 (Pcdh8-MSN)",
  
  "ADARB2", "Neuron", "Medium spiny neuron", "D1-MSN", "Pcdh8-D1",
  "RNA editing", NA, "Computational",
  "a minor subpopulation defined by expression of genes such as Pcdh8, Tacr1, and Adarb2 (Pcdh8-MSN)",
  
  "TAC2", "Neuron", "Medium spiny neuron", "D1-MSN", "Pcdh8-D1",
  "Neuropeptide", NA, "Computational",
  "Genes enriched in the Pcdh8-MSN subpopulation included tachykinin signaling (Tac2 and Tacr1)",
  
  "NRXN2", "Neuron", "Medium spiny neuron", "D1-MSN", "Pcdh8-D1",
  "Cell adhesion", NA, "Computational",
  "Many of the genes that were enriched in Pcdh8-MSNs are related to neurological disorders (Nrxn2, Sema3e, Sema4a, Sema5a, Sema5b, Sema6d, Pcdh7, Pcdh8, Ptprg, Ptprm, Ptpro and Ptpru)",
  
  "DNER", "Neuron", "Medium spiny neuron", "D1-MSN", "Dner-high D1",
  "Delta/Notch-like protein", NA, "Computational",
  "rPCA on Foxp1-high D1 MSNs revealed a subpopulation expressing high levels of Dner, Cxcl14 and Tnnt1",
  
  "CXCL14", "Neuron", "Medium spiny neuron", "D1-MSN", "Dner-high D1",
  "Chemokine", NA, "Computational",
  "subpopulation expressing high levels of Dner, Cxcl14 and Tnnt1",
  
  "TNNT1", "Neuron", "Medium spiny neuron", "D1-MSN", "Dner-high D1",
  "Troponin", NA, "Computational",
  "subpopulation expressing high levels of Dner, Cxcl14 and Tnnt1",
  
  "MEIS2", "Neuron", "Medium spiny neuron", "D1-MSN", "Meis2-high D1",
  "Transcription factor", NA, "Computational",
  "rPCA on the Meis2+/Dner-subpopulation of D1-MSNs revealed a gradient of transcriptome states",
  
  # === D2-MSNs - CANONICAL ===
  "DRD2", "Neuron", "Medium spiny neuron", "D2-MSN", NA,
  "Dopamine receptor", NA, "Canonical",
  "The D2-specific gene cluster included the known D2-MSN markers Drd2, Adora2a, Penk, Gpr6, and Gpr52",
  
  "ADORA2A", "Neuron", "Medium spiny neuron", "D2-MSN", NA,
  "Adenosine receptor", NA, "Canonical",
  "The D2-specific gene cluster included the known D2-MSN markers Drd2, Adora2a, Penk, Gpr6, and Gpr52",
  
  "PENK", "Neuron", "Medium spiny neuron", "D2-MSN", NA,
  "Neuropeptide", NA, "Canonical",
  "The D2-specific gene cluster included the known D2-MSN markers Drd2, Adora2a, Penk, Gpr6, and Gpr52",
  
  "GPR6", "Neuron", "Medium spiny neuron", "D2-MSN", NA,
  "GPCR", NA, "Canonical",
  "The D2-specific gene cluster included the known D2-MSN markers Drd2, Adora2a, Penk, Gpr6, and Gpr52",
  
  "GPR52", "Neuron", "Medium spiny neuron", "D2-MSN", NA,
  "GPCR", NA, "Canonical",
  "The D2-specific gene cluster included the known D2-MSN markers Drd2, Adora2a, Penk, Gpr6, and Gpr52",
  
  "SP9", "Neuron", "Medium spiny neuron", "D2-MSN", NA,
  "Transcription factor", NA, "Computational",
  "as well as the transcription factor Sp9",
  
  "SYNPR", "Neuron", "Medium spiny neuron", "D2-MSN", "Synpr-high D2",
  "Synaptic protein", NA, "Computational",
  "Synpr-high D2 MSNs",
  
  # === D2-MSN SUBTYPES ===
  "HTR7", "Neuron", "Medium spiny neuron", "D2-MSN", "Htr7-D2",
  "Serotonin receptor", NA, "Computational",
  "a small subpopulation marked by unique expression of many genes, including Htr7 and Agtr1a",
  
  "AGTR1A", "Neuron", "Medium spiny neuron", "D2-MSN", "Htr7-D2",
  "Angiotensin receptor", NA, "Computational",
  "a small subpopulation marked by unique expression of many genes, including Htr7 and Agtr1a",
  
  "PTPRT", "Neuron", "Medium spiny neuron", "D2-MSN", "Htr7-D2",
  "Protein tyrosine phosphatase", NA, "Computational",
  "Genes enriched in the Htr7-MSN subpopulation included receptors Htr7, Ptprt, Ngfr, Grik3, Cacng5 and Tmeff2",
  
  "NGFR", "Neuron", "Medium spiny neuron", "D2-MSN", "Htr7-D2",
  "Nerve growth factor receptor", NA, "Computational",
  "Genes enriched in the Htr7-MSN subpopulation included receptors Htr7, Ptprt, Ngfr, Grik3, Cacng5 and Tmeff2",
  
  "SOX9", "Neuron", "Medium spiny neuron", "D2-MSN", "Htr7-D2",
  "Transcription factor", NA, "Computational",
  "transcription factors Sox9, Sp8, Runx1, Mafb and Litaf",
  
  "SP8", "Neuron", "Medium spiny neuron", "D2-MSN", "Htr7-D2",
  "Transcription factor", NA, "Computational",
  "transcription factors Sox9, Sp8, Runx1, Mafb and Litaf",
  
  "RUNX1", "Neuron", "Medium spiny neuron", "D2-MSN", "Htr7-D2",
  "Transcription factor", NA, "Computational",
  "transcription factors Sox9, Sp8, Runx1, Mafb and Litaf",
  
  "MAFB", "Neuron", "Medium spiny neuron", "D2-MSN", "Htr7-D2",
  "Transcription factor", NA, "Computational",
  "transcription factors Sox9, Sp8, Runx1, Mafb and Litaf",
  
  "CARTPT", "Neuron", "Medium spiny neuron", "D2-MSN", "Cartpt-high D2",
  "Neuropeptide", NA, "Computational",
  "rPCA on Synpr-high D2 MSNs revealed a small population expressing Cartpt and Kcnip1",
  
  "KCNIP1", "Neuron", "Medium spiny neuron", "D2-MSN", "Cartpt-high D2",
  "Calcium channel modulator", NA, "Computational",
  "a small population expressing Cartpt and Kcnip1",
  
  "CALB1", "Neuron", "Medium spiny neuron", "D2-MSN", "Calb1-high D2",
  "Calcium binding protein", NA, "Computational",
  "D2-Cartpt MSNs lacking Calb1; Calb1-high population",
  
  # === MATRIX/STRIOSOME MARKERS ===
  "CNR1", "Neuron", "Medium spiny neuron", NA, NA,
  "Cannabinoid receptor", "Matrix", "Validated",
  "genes are known to be differentially expressed between striatal matrix (e.g. Cnr1)",
  
  "CRYM", "Neuron", "Medium spiny neuron", NA, NA,
  "Crystallin", NA, "Computational",
  "The transcriptional gradients within all the main MSN subtypes shared several genes (e.g. Cnr1, Crym, and Wfs1)",
  
  "WFS1", "Neuron", "Medium spiny neuron", NA, NA,
  "ER transmembrane protein", NA, "Computational",
  "The transcriptional gradients within all the main MSN subtypes shared several genes (e.g. Cnr1, Crym, and Wfs1)",
  
  "NNAT", "Neuron", "Medium spiny neuron", NA, NA,
  "Unknown", "Striosome", "Validated",
  "striosome (e.g. Nnat and Gfra1) microzones",
  
  "GFRA1", "Neuron", "Medium spiny neuron", NA, NA,
  "GDNF receptor", "Striosome", "Validated",
  "striosome (e.g. Nnat and Gfra1) microzones",
  
  # === ASTROCYTES ===
  "GJB6", "Astrocyte", "Protoplasmic astrocyte", NA, NA,
  "Gap junction protein", NA, "Computational",
  "The highest correlating gene for striatal astrocytes is Gjb6, which is required for intercellular trafficking of glucose",
  
  "SOX9", "Astrocyte", "Protoplasmic astrocyte", NA, NA,
  "Transcription factor", NA, "Validated",
  "Among them are Sox9 for astrocytes",
  
  "SLC6A11", "Astrocyte", "Protoplasmic astrocyte", NA, NA,
  "GABA transporter", NA, "Computational",
  "one side related to synaptic communication such as neurotransmitter transporters (Slc6a11, Slc6a1 and Slc6a9)",
  
  "SLC6A1", "Astrocyte", "Protoplasmic astrocyte", NA, NA,
  "GABA transporter", NA, "Computational",
  "neurotransmitter transporters (Slc6a11, Slc6a1 and Slc6a9)",
  
  "SLC6A9", "Astrocyte", "Protoplasmic astrocyte", NA, NA,
  "Glycine transporter", NA, "Computational",
  "neurotransmitter transporters (Slc6a11, Slc6a1 and Slc6a9)",
  
  "GRIA1", "Astrocyte", "Protoplasmic astrocyte", NA, NA,
  "Glutamate receptor", NA, "Computational",
  "glutamate receptors (Gria1 and Gria2)",
  
  "GRIA2", "Astrocyte", "Protoplasmic astrocyte", NA, NA,
  "Glutamate receptor", NA, "Computational",
  "glutamate receptors (Gria1 and Gria2)",
  
  "CDC42", "Astrocyte", "Protoplasmic astrocyte", NA, NA,
  "Cell polarity regulator", NA, "Computational",
  "cell polarity regulators (Cdc42)",
  
  # === OLIGODENDROCYTES ===
  "NFASC", "Oligodendrocyte", "Oligodendrocyte", "Newly formed", NA,
  "Cell adhesion", NA, "Computational",
  "newly forming oligodendrocytes (NFO) expressing Nfasc",
  
  "CKB", "Oligodendrocyte", "Oligodendrocyte", "Newly formed", NA,
  "Kinase", NA, "Computational",
  "newly formed oligodendrocytes (NFO) which express Nfasc and Ckb",
  
  "KLK6", "Oligodendrocyte", "Oligodendrocyte", "Mature", NA,
  "Protease", NA, "Computational",
  "mature oligodendrocytes (MO) expressing Klk6",
  
  "SEC11C", "Oligodendrocyte", "Oligodendrocyte", "Mature", NA,
  "Signal peptidase", NA, "Computational",
  "mature oligodendrocytes (MO) which express Klk6 and Sec11c",
  
  "SOX10", "Oligodendrocyte", "Oligodendrocyte", NA, NA,
  "Transcription factor", NA, "Validated",
  "Sox10 for oligodendrocytes",
  
  "PCBP4", "Oligodendrocyte", "Oligodendrocyte", NA, NA,
  "Splicing factor", NA, "Computational",
  "only one (Pcbp4) that correlated with oligodendrocytes",
  
  # === MICROGLIA ===
  "TMEM119", "Microglia", "Microglia", NA, NA,
  "Membrane protein", NA, "Validated",
  "Microglia are defined by specific expression of Tmem119, a gene that has been proposed to clearly discriminate microglia from perivascular macrophages",
  
  "CX3CR1", "Microglia", "Microglia", NA, NA,
  "Chemokine receptor", NA, "Computational",
  "microglia cells expressing Cx3cr1, Olfml3, and Mlxipl",
  
  "OLFML3", "Microglia", "Microglia", NA, NA,
  "Secreted protein", NA, "Computational",
  "microglia cells expressing Cx3cr1, Olfml3, and Mlxipl",
  
  "MLXIPL", "Microglia", "Microglia", NA, NA,
  "Transcription factor", NA, "Computational",
  "microglia cells expressing Cx3cr1, Olfml3, and Mlxipl",
  
  "SPARC", "Microglia", "Microglia", NA, NA,
  "Secreted protein", NA, "Computational",
  "microglia that express Sparc",
  
  # === MACROPHAGES ===
  "PF4", "Macrophage", "Perivascular macrophage", NA, NA,
  "Chemokine", NA, "Computational",
  "For perivascular macrophages, the highest correlating gene is Pf4 (also known as Cxcl4)",
  
  "MRC1", "Macrophage", "Perivascular macrophage", NA, NA,
  "Mannose receptor", NA, "Computational",
  "macrophages expressing Mrc1 and Dab2",
  
  "DAB2", "Macrophage", "Perivascular macrophage", NA, NA,
  "Adaptor protein", NA, "Computational",
  "macrophages expressing Mrc1 and Dab2",
  
  # === VASCULAR CELLS ===
  "MYL9", "Vascular", "Vascular smooth muscle", NA, NA,
  "Myosin", NA, "Computational",
  "a population of vascular smooth muscle cells (VSMCs, expression of Myl9 and Tagln)",
  
  "TAGLN", "Vascular", "Vascular smooth muscle", NA, NA,
  "Actin-binding protein", NA, "Computational",
  "a population of vascular smooth muscle cells (VSMCs, expression of Myl9 and Tagln)",
  
  "TBX2", "Vascular", "Vascular smooth muscle", NA, NA,
  "Transcription factor", NA, "Validated",
  "Tbx2 for vascular smooth muscle cells (VSMC)",
  
  "PLTP", "Vascular", "Endothelial cell", NA, NA,
  "Lipid transfer protein", NA, "Computational",
  "a population as endothelial cells (expression of Pltp and Ly6c1)",
  
  "LY6C1", "Vascular", "Endothelial cell", NA, NA,
  "GPI-anchored protein", NA, "Computational",
  "a population as endothelial cells (expression of Pltp and Ly6c1)",
  
  "GATA2", "Vascular", "Endothelial cell", NA, NA,
  "Transcription factor", NA, "Validated",
  "Gata2 for endothelial cells",
  
  # === EPENDYMAL - CILIATED ===
  "SPAG17", "Ependymal", "Ciliated ependymal", NA, NA,
  "Ciliary protein", NA, "Computational",
  "ciliated ependymal cells are correlated with Spag17, Armc4, Hydin and Dnali1",
  
  "ARMC4", "Ependymal", "Ciliated ependymal", NA, NA,
  "Ciliary protein", NA, "Computational",
  "ciliated ependymal cells are correlated with Spag17, Armc4, Hydin and Dnali1",
  
  "HYDIN", "Ependymal", "Ciliated ependymal", NA, NA,
  "Ciliary protein", NA, "Computational",
  "ciliated ependymal cells are correlated with Spag17, Armc4, Hydin and Dnali1",
  
  "DNALI1", "Ependymal", "Ciliated ependymal", NA, NA,
  "Dynein protein", NA, "Computational",
  "ciliated ependymal cells are correlated with Spag17, Armc4, Hydin and Dnali1",
  
  "FOXJ1", "Ependymal", "Ciliated ependymal", NA, NA,
  "Transcription factor", NA, "Validated",
  "Foxj1 for ciliated ependymal cells",
  
  # === EPENDYMAL - SECRETORY ===
  "NPR3", "Ependymal", "Secretory ependymal", NA, NA,
  "Peptide receptor", NA, "Computational",
  "The second subtype of secretory ependymal cells correlated with Npr3, Prlr and Slc4a5",
  
  "PRLR", "Ependymal", "Secretory ependymal", NA, NA,
  "Hormone receptor", NA, "Computational",
  "The second subtype of secretory ependymal cells correlated with Npr3, Prlr and Slc4a5",
  
  "SLC4A5", "Ependymal", "Secretory ependymal", NA, NA,
  "Ion transporter", NA, "Computational",
  "The second subtype of secretory ependymal cells correlated with Npr3, Prlr and Slc4a5",
  
  "LMX1A", "Ependymal", "Secretory ependymal", NA, NA,
  "Transcription factor", NA, "Validated",
  "Lmx1a for secretory ependymal cells",
  
  # === STEM CELLS ===
  "A930009A15RIK", "Stem cell", "Oligodendrocyte precursor", NA, NA,
  "Unknown", NA, "Computational",
  "The highest correlating gene with OPC is A930009A15Rik",
  
  "E2F8", "Stem cell", "Neural stem cell", NA, NA,
  "Transcription factor", NA, "Computational",
  "E2f8 for NSC",
  
  # === NEURONAL SPLICE FACTORS ===
  "CELF4", "Neuron", "Striatal neuron", NA, NA,
  "Splicing factor", NA, "Computational",
  "the neuronal-enriched splice factors Celf4 and Rbfox1",
  
  "RBFOX1", "Neuron", "Striatal neuron", NA, NA,
  "Splicing factor", NA, "Computational",
  "the neuronal-enriched splice factors Celf4 and Rbfox1",
  
  "RBFOX2", "Neuron", "Striatal neuron", NA, NA,
  "Splicing factor", NA, "Computational",
  "all three of the RNA-binding Fox family of splicing factors, Rbfox1, Rbfox2, and Rbfox3",
  
  "RBFOX3", "Neuron", "Striatal neuron", NA, NA,
  "Splicing factor", NA, "Computational",
  "all three of the RNA-binding Fox family of splicing factors, Rbfox1, Rbfox2, and Rbfox3",
  
  "KHDRBS2", "Neuron", "Striatal neuron", NA, NA,
  "Splicing factor", NA, "Computational",
  "Khdrbs2 (also called SLM1), which may contribute to alternative splicing of neurexins", 
  
   # === ADDITIONAL NEURONAL SPLICE FACTORS (CELF family) ===
  "CELF1", "Neuron", "Striatal neuron", NA, NA,
  "Splicing factor", NA, "Computational",
  "all six members of the CUG-BP, Elav-like family (Celf), which are associated with autism, epilepsy and Alzheimer's disease",
  
  "CELF2", "Neuron", "Striatal neuron", NA, NA,
  "Splicing factor", NA, "Computational",
  "all six members of the CUG-BP, Elav-like family (Celf), which are associated with autism, epilepsy and Alzheimer's disease",
  
  "CELF3", "Neuron", "Striatal neuron", NA, NA,
  "Splicing factor", NA, "Computational",
  "all six members of the CUG-BP, Elav-like family (Celf), which are associated with autism, epilepsy and Alzheimer's disease",
  
  "CELF5", "Neuron", "Striatal neuron", NA, NA,
  "Splicing factor", NA, "Computational",
  "all six members of the CUG-BP, Elav-like family (Celf), which are associated with autism, epilepsy and Alzheimer's disease",
  
  "CELF6", "Neuron", "Striatal neuron", NA, NA,
  "Splicing factor", NA, "Computational",
  "all six members of the CUG-BP, Elav-like family (Celf), which are associated with autism, epilepsy and Alzheimer's disease",
  
  # === OTHER NEURONAL SPLICE FACTORS ===
  "SNRPN", "Neuron", "Striatal neuron", NA, NA,
  "Splicing factor", NA, "Computational",
  "Many other neuron-enriched splice factors have not yet been well characterized for their neuronal roles (Snrpn, Txnl4a, Psip1, Rbm24, and Rbm3)",
  
  "TXNL4A", "Neuron", "Striatal neuron", NA, NA,
  "Splicing factor", NA, "Computational",
  "Many other neuron-enriched splice factors have not yet been well characterized for their neuronal roles (Snrpn, Txnl4a, Psip1, Rbm24, and Rbm3)",
  
  "PSIP1", "Neuron", "Striatal neuron", NA, NA,
  "Splicing factor", NA, "Computational",
  "Many other neuron-enriched splice factors have not yet been well characterized for their neuronal roles (Snrpn, Txnl4a, Psip1, Rbm24, and Rbm3)",
  
  "RBM24", "Neuron", "Striatal neuron", NA, NA,
  "Splicing factor", NA, "Computational",
  "Many other neuron-enriched splice factors have not yet been well characterized for their neuronal roles (Snrpn, Txnl4a, Psip1, Rbm24, and Rbm3)",
  
  "RBM3", "Neuron", "Striatal neuron", NA, NA,
  "Splicing factor", NA, "Computational",
  "Many other neuron-enriched splice factors have not yet been well characterized for their neuronal roles (Snrpn, Txnl4a, Psip1, Rbm24, and Rbm3)"
) %>%
  mutate(
    # === AUTO-FILL ANATOMICAL ===
    brain_region = "Striatum",
    brain_subregion = NA_character_,
    
    # === AUTO-FILL FUNCTIONAL ===
    neurotransmitter = case_when(
      cell_type == "Medium spiny neuron" ~ "GABA",
      TRUE ~ NA_character_
    ),
    pathway = case_when(
      cell_subtype == "D1-MSN" ~ "Direct",
      cell_subtype == "D2-MSN" ~ "Indirect",
      TRUE ~ NA_character_
    ),
    projection_type = case_when(
      cell_type == "Medium spiny neuron" ~ "Projection neuron",
      TRUE ~ NA_character_
    ),
    
    # === AUTO-FILL SOURCE INFORMATION ===
    database_source = "Literature_curated",
    source_type = "main_text",
    source_detail = "main_paper",
    article_source = "Gokce et al., 2016",
    PMID = "27281218",
    methodology = "scRNA-seq; microfluidic",
    n_sources = 1L,
    source_organism = "Mouse",
    
    # === AUTO-FILL METADATA ===
    date_added = as.character(Sys.Date()),
    date_modified = NA_character_,
    curator = "EK",
    is_merged = FALSE,
    source_table_id = paste0("Gokce2016_main_", row_number()),
    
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

save_marker_table(gokce2016_main, "gokce2016_main")

# ---- 2. Table S6 (mmc7.xlsx), MSN subtype cluster markers ----

s6_file <- file.path(MARKERS_RAW_DIR, "articles", "Gokce2016", "mmc7.xlsx")
s6_raw <- read_required(s6_file, producer = RAW_INPUT_NOTE, reader = read_excel) %>%
  select(-1)  # Remove ...1 column
message("Table S6: ", nrow(s6_raw), " rows, clusters ", paste(unique(s6_raw$gene.cluster), collapse = ", "))

# Map gene.cluster to our cell taxonomy
gokce2016_S6_MSN <- s6_raw %>%
  mutate(
    # Map cluster names to standardized subtypes
    cell_subtype = case_when(
      gene.cluster == "D1-MSN" ~ "D1-MSN",
      gene.cluster == "Tacr1-MSN" ~ "D1-MSN",  # Tacr1 is a D1 subtype (Pcdh8-D1)
      gene.cluster == "D2-MSN" ~ "D2-MSN",
      gene.cluster == "Htr7-MSN" ~ "D2-MSN",   # Htr7 is a D2 subtype
      gene.cluster == "D1-Cxcl14" ~ "D1-MSN",  # Dner/Cxcl14 is a D1 subtype
      TRUE ~ NA_character_
    ),
    cell_sub_subtype = case_when(
      gene.cluster == "Tacr1-MSN" ~ "Pcdh8-D1",
      gene.cluster == "Htr7-MSN" ~ "Htr7-D2",
      gene.cluster == "D1-Cxcl14" ~ "Dner-high D1",
      TRUE ~ NA_character_
    )
  ) %>%
  # Add ranking within each cluster
  group_by(gene.cluster) %>%
  arrange(desc(spearman.corr)) %>%
  mutate(
    rank_in_cluster = row_number(),
    marker_specificity = rank_specificity(rank_in_cluster)
  ) %>%
  ungroup() %>%
  mutate(
    # === GENE INFO ===
    gene_symbol = toupper(gene),  # upper-cased symbol, matched across species by symbol only
    
    # === ANATOMICAL ===
    brain_region = "Striatum",
    brain_subregion = NA_character_,
    striatal_compartment = NA_character_,
    
    # === CELL TAXONOMY ===
    cell_class = "Neuron",
    cell_type = "Medium spiny neuron",
    # cell_subtype and cell_sub_subtype already set above
    
    # === FUNCTIONAL ===
    neurotransmitter = "GABA",
    pathway = case_when(
      cell_subtype == "D1-MSN" ~ "Direct",
      cell_subtype == "D2-MSN" ~ "Indirect",
      TRUE ~ NA_character_
    ),
    projection_type = "Projection neuron",
    
    # === SOURCE INFORMATION ===
    database_source = "Literature_curated",
    source_type = "supplementary_table",
    source_detail = "Suppl_TableS6_MSN_subtypes",
    article_source = "Gokce et al., 2016",
    PMID = "27281218",
    methodology = "scRNA-seq; rPCA; correlation analysis",
    n_sources = 1L,
    source_organism = "Mouse",
    
    # === QUALITY ===
    marker_confidence = case_when(
      spearman.corr >= 0.7 ~ "Validated",
      spearman.corr >= 0.5 ~ "Computational",
      TRUE ~ "Putative"
    ),
    # marker_specificity already set above
    
    # === ABUNDANCE - store correlation ===
    abundance_metric = "spearman_correlation",
    abundance_value = spearman.corr,
    abundance_context = "Gokce2016_scRNAseq_MSN",
    
    # === METADATA ===
    citation_text = paste0("Spearman correlation = ", round(spearman.corr, 3), 
                          " for ", gene.cluster, " cluster; ",
                          "p-value = ", formatC(p.value, format = "e", digits = 2)),
    notes = paste0("From supplementary table S6 (MSN subtypes). ",
                  "Cluster: ", gene.cluster, ". ",
                  "Rank #", rank_in_cluster, " in this cluster."),
    date_added = as.character(Sys.Date()),
    date_modified = NA_character_,
    curator = "EK",
    is_merged = FALSE,
    source_table_id = paste0("Gokce2016_S6_", gene.cluster, "_", row_number()),
    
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
  select(-gene, -spearman.corr, -p.value, -gene.cluster, -rank_in_cluster) %>%
  # Reorder columns to match template
  select(all_of(names(create_empty_marker_table())))

save_marker_table(gokce2016_S6_MSN, "gokce2016_S6_MSN_subtypes")

# ---- 3. Table S7, cell-type specific transcription factors (one sheet per cell type) ----

tf_file <- file.path(MARKERS_RAW_DIR, "articles", "Gokce2016", "Gokce_2016_S7_TFs.xlsx")
if (!file.exists(tf_file)) stop("Required input not found: ", tf_file, "\n  It is written by ", RAW_INPUT_NOTE, ".")
tf_sheets <- excel_sheets(tf_file)
message("Table S7: ", length(tf_sheets), " cell-type sheets")

# Function to read and standardize each sheet WITH correlation values
import_tf_sheet_with_corr <- function(sheet_name, filepath) {
  
  raw_data <- read_excel(filepath, sheet = sheet_name)
  
  # Get gene names (column 1) and correlation values (column 2)
  genes <- raw_data[[1]]
  correlations <- raw_data[[2]]
  
  # Remove rows where gene is NA
  valid_rows <- !is.na(genes)
  genes <- genes[valid_rows]
  correlations <- correlations[valid_rows]
  
  # Sheet name to cell taxonomy
  cell_mapping <- list(
    "Neuron" = list(class = "Neuron", type = "Striatal neuron", subtype = NA),
    "Astro" = list(class = "Astrocyte", type = "Protoplasmic astrocyte", subtype = NA),
    "OligoNFO" = list(class = "Oligodendrocyte", type = "Oligodendrocyte", subtype = "Newly formed"),
    "OligoMO" = list(class = "Oligodendrocyte", type = "Oligodendrocyte", subtype = "Mature"),
    "OligoOPC" = list(class = "Stem cell", type = "Oligodendrocyte precursor", subtype = NA),
    "Endo" = list(class = "Vascular", type = "Endothelial cell", subtype = NA),
    "Sec_Ependy" = list(class = "Ependymal", type = "Secretory ependymal", subtype = NA),
    "EpendyCiliated" = list(class = "Ependymal", type = "Ciliated ependymal", subtype = NA),
    "macrophage" = list(class = "Macrophage", type = "Perivascular macrophage", subtype = NA),
    "microglia" = list(class = "Microglia", type = "Microglia", subtype = NA),
    "VSMC" = list(class = "Vascular", type = "Vascular smooth muscle", subtype = NA),
    "NSC" = list(class = "Stem cell", type = "Neural stem cell", subtype = NA),
    "D1" = list(class = "Neuron", type = "Medium spiny neuron", subtype = "D1-MSN"),
    "D2" = list(class = "Neuron", type = "Medium spiny neuron", subtype = "D2-MSN")
  )
  
  cell_info <- cell_mapping[[sheet_name]]
  
  if (is.null(cell_info)) {
    stop("Unknown sheet in Gokce_2016_S7_TFs.xlsx: ", sheet_name,
         ". Add it to cell_mapping, otherwise a whole cell type is lost.")
  }
  
  # Create dataframe with correlation values
  df <- tibble(
    gene_symbol = toupper(genes),
    spearman_correlation = correlations,
    cell_class = cell_info$class,
    cell_type = cell_info$type,
    cell_subtype = cell_info$subtype,
    original_sheet_name = sheet_name
  )
  
  # Add ranking within this cell type
  df <- df %>%
    arrange(desc(spearman_correlation)) %>%
    mutate(
      rank_in_celltype = row_number(),
      marker_specificity = rank_specificity(rank_in_celltype)
    )
  
  return(df)
}

# Import all sheets and combine
gokce2016_S7_TFs <- map_df(tf_sheets, ~import_tf_sheet_with_corr(.x, tf_file)) %>%
  mutate(
    # === GENE INFO ===
    gene_function = "Transcription factor",
    
    # === ANATOMICAL ===
    brain_region = "Striatum",
    brain_subregion = NA_character_,
    striatal_compartment = NA_character_,
    
    # === FUNCTIONAL ===
    neurotransmitter = case_when(
      cell_type == "Medium spiny neuron" ~ "GABA",
      TRUE ~ NA_character_
    ),
    pathway = case_when(
      cell_subtype == "D1-MSN" ~ "Direct",
      cell_subtype == "D2-MSN" ~ "Indirect",
      TRUE ~ NA_character_
    ),
    projection_type = case_when(
      cell_type == "Medium spiny neuron" ~ "Projection neuron",
      TRUE ~ NA_character_
    ),
    
    # === SOURCE INFORMATION ===
    database_source = "Literature_curated",
    source_type = "supplementary_table",
    source_detail = "Suppl_TableS7_transcription_factors",
    article_source = "Gokce et al., 2016",
    PMID = "27281218",
    methodology = "scRNA-seq; correlation analysis",
    n_sources = 1L,
    source_organism = "Mouse",
    
    # === QUALITY ===
    marker_confidence = case_when(
      spearman_correlation >= 0.7 ~ "Validated",
      spearman_correlation >= 0.5 ~ "Computational",
      TRUE ~ "Putative"
    ),
    # marker_specificity already set above (Top5, Top20, Enriched)
    
    # === ABUNDANCE - store correlation value ===
    abundance_metric = "spearman_correlation",
    abundance_value = spearman_correlation,
    abundance_context = "Gokce2016_scRNAseq",
    
    # === METADATA ===
    citation_text = paste0("Spearman correlation = ", round(spearman_correlation, 3), 
                          "; TFs expressed specifically (correlation >0.5) in single cells"),
    notes = paste0("From supplementary table S7, ", original_sheet_name, " sheet. ",
                  "Rank #", rank_in_celltype, " of ", max(rank_in_celltype), 
                  " TFs in this cell type."),
    date_added = as.character(Sys.Date()),
    date_modified = NA_character_,
    curator = "EK",
    is_merged = FALSE,
    source_table_id = paste0("Gokce2016_S7_TF_", original_sheet_name, "_", row_number()),
    
    # === EMPTY FIELDS FOR LATER ===
    gene_id_mouse = NA_character_,
    gene_name = NA_character_,
    molecular_function_GO = NA_character_,
    description = NA_character_,
    cell_ontology_id = NA_character_,
    cell_sub_subtype = NA_character_,
    pig_ortholog = NA_character_,
    pig_gene_id = NA_character_,
    ortholog_confidence = NA_character_,
    detected_in_pig_rnaseq = NA,
    pig_baseMean = NA_real_,
    pig_tpm = NA_real_,
    merge_conflicts = NA_character_,
    original_row_ids = NA_character_
  ) %>%
  select(-original_sheet_name, -spearman_correlation, -rank_in_celltype) %>%  # Remove helper columns
  # Reorder columns to match template
  select(all_of(names(create_empty_marker_table())))

save_marker_table(gokce2016_S7_TFs, "gokce2016_S7_transcription_factors")

# ---- 4. Table S2, top 50 markers per cell type ----

s2_file <- file.path(MARKERS_RAW_DIR, "articles", "Gokce2016", "Gokce_2016_S2.xlsx")
s2_raw <- read_required(s2_file, producer = RAW_INPUT_NOTE, reader = read_excel) %>%
  select(-1)  # Remove ...1 column
message("Table S2: ", nrow(s2_raw), " rows, ", length(unique(s2_raw$`Cell Type`)), " cell types")

# Map "Cell Type" column to our cell taxonomy
gokce2016_S2_markers <- s2_raw %>%
  mutate(
    # Standardize cell type names
    cell_type_raw = `Cell Type`,
    
    # Map to our taxonomy
    cell_class = case_when(
      cell_type_raw == "Neurons" ~ "Neuron",
      cell_type_raw == "Astrocytes" ~ "Astrocyte",
      cell_type_raw == "Oligo" ~ "Oligodendrocyte",
      cell_type_raw == "Vascular" ~ "Vascular",
      cell_type_raw == "Microglia" ~ "Microglia",
      cell_type_raw == "Macrophage" ~ "Macrophage",
      cell_type_raw == "OPC" ~ "Stem cell",
      cell_type_raw == "NSC" ~ "Stem cell",
      cell_type_raw == "Ependy Sec" ~ "Ependymal",
      cell_type_raw == "Ependy Cilia" ~ "Ependymal",
      TRUE ~ NA_character_
    ),
    
    cell_type = case_when(
      cell_type_raw == "Neurons" ~ "Striatal neuron",
      cell_type_raw == "Astrocytes" ~ "Protoplasmic astrocyte",
      cell_type_raw == "Oligo" ~ "Oligodendrocyte",
      cell_type_raw == "Vascular" ~ "Vascular cell",  # Mixed vascular
      cell_type_raw == "Microglia" ~ "Microglia",
      cell_type_raw == "Macrophage" ~ "Perivascular macrophage",
      cell_type_raw == "OPC" ~ "Oligodendrocyte precursor",
      cell_type_raw == "NSC" ~ "Neural stem cell",
      cell_type_raw == "Ependy Sec" ~ "Secretory ependymal",
      cell_type_raw == "Ependy Cilia" ~ "Ciliated ependymal",
      TRUE ~ NA_character_
    )
  ) %>%
  # Add ranking within each cell type (1-50 per type)
  group_by(cell_type_raw) %>%
  arrange(desc(spearman.corr)) %>%
  mutate(
    rank_in_celltype = row_number(),
    marker_specificity = rank_specificity(rank_in_celltype, rest = "Top50")  # every row is a top-50 marker
  ) %>%
  ungroup() %>%
  mutate(
    # === GENE INFO ===
    gene_symbol = toupper(gene),  # Convert to uppercase
    
    # === ANATOMICAL ===
    brain_region = "Striatum",
    brain_subregion = NA_character_,
    striatal_compartment = NA_character_,
    
    # === CELL TAXONOMY ===
    # cell_class and cell_type already set above
    cell_subtype = NA_character_,
    cell_sub_subtype = NA_character_,
    
    # === FUNCTIONAL ===
    neurotransmitter = case_when(
      cell_type == "Striatal neuron" ~ "GABA",  # Most striatal neurons
      TRUE ~ NA_character_
    ),
    pathway = NA_character_,  # S2 doesn't separate D1/D2
    projection_type = case_when(
      cell_type == "Striatal neuron" ~ "Mixed",  # Mixed MSNs and interneurons
      TRUE ~ NA_character_
    ),
    
    # === SOURCE INFORMATION ===
    database_source = "Literature_curated",
    source_type = "supplementary_table",
    source_detail = "Suppl_TableS2_top50_per_celltype",
    article_source = "Gokce et al., 2016",
    PMID = "27281218",
    methodology = "scRNA-seq; correlation analysis; top 50 selection",
    n_sources = 1L,
    source_organism = "Mouse",
    
    # === QUALITY ===
    marker_confidence = case_when(
      spearman.corr >= 0.8 ~ "Validated",
      spearman.corr >= 0.6 ~ "Computational",
      TRUE ~ "Putative"
    ),
    # marker_specificity already set above (Top5, Top20, Top50)
    
    # === ABUNDANCE - store correlation ===
    abundance_metric = "spearman_correlation",
    abundance_value = spearman.corr,
    abundance_context = "Gokce2016_scRNAseq",
    
    # === METADATA ===
    citation_text = paste0("Top 50 cell type marker. Spearman correlation = ", round(spearman.corr, 3), 
                          " for ", cell_type_raw, "; ",
                          "p-value = ", p.value),
    notes = paste0("From supplementary table S2 (top 50 markers per cell type). ",
                  "Original cell type: ", cell_type_raw, ". ",
                  "Rank #", rank_in_celltype, " of 50 in this cell type."),
    date_added = as.character(Sys.Date()),
    date_modified = NA_character_,
    curator = "EK",
    is_merged = FALSE,
    source_table_id = paste0("Gokce2016_S2_", gsub(" ", "_", cell_type_raw), "_", row_number()),
    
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
  select(-gene, -spearman.corr, -p.value, -`Cell Type`, -cell_type_raw, -rank_in_celltype) %>%
  # Reorder columns to match template
  select(all_of(names(create_empty_marker_table())))

save_marker_table(gokce2016_S2_markers, "gokce2016_S2_top50_celltype_markers")

message("Gokce 2016 total: ", nrow(gokce2016_main) + nrow(gokce2016_S6_MSN) + nrow(gokce2016_S7_TFs) + nrow(gokce2016_S2_markers), " rows in four tables")
