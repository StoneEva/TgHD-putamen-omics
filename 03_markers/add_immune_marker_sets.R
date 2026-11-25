# =============================================================================
# add_immune_marker_sets.R
# Adds curated immune / neuroinflammation marker sets to the striatal marker
# gene-set database (260209_marker_genesets).
#
# WHY a separate file: the immune state and pathway panels are CURATED literature
# lists (DAM, IFN-microglia, MHC-II, complement, TLR/NF-kB, cytokines, chemokines,
# T cells). They are not derived from the snRNA scoring/tiering pipeline, so they
# live here and are injected into the gene-set list verbatim. Keeping them in a
# standalone, idempotent function means a full rebuild of the big creation script
# never loses them.
#
# HOW TO USE
#   (a) Inside the database build (markers_to_GSEA_lists.Rmd), the export chunk
#       sources this file and calls
#           res              <- add_immune_marker_sets(marker_genesets, geneset_metadata)
#           marker_genesets  <- res$genesets
#           geneset_metadata <- res$metadata
#       The Rmd's own save logic then writes the immune sets into every output
#       (.rds, .gmt, _long.csv, _standard.txt, _metadata.rds).
#
#   (b) Standalone, to patch the saved database without re-running the Rmd:
#           Rscript add_immune_marker_sets.R
#       This loads the saved .rds + metadata, applies the base-set corrections,
#       drops retired set names, injects the immune sets, and re-writes the
#       outputs plus immune_marker_sources.csv and immune_set_references.csv.
#       Route (a) does the same three steps when APPLY_BASE_CORRECTIONS is TRUE
#       in the Rmd setup.
#
# DESIGN NOTES
#   - Single tier per set: "standard" (these are fixed curated lists).
#   - Detection filter is BYPASSED on purpose. Canonical members not detected in
#     pig RNA-seq are kept so the heatmaps show the COMPLETE panel (grey = not
#     detected), not just the genes that move. GSEA ignores undetected genes.
#   - Idempotent: any existing set with the same name is replaced, never doubled.
#   - Microglia homeostatic and astrocyte A1/A2/pan-reactive sets are ALREADY in
#     the database (Homeostatic_Microglia, A1_Neurotoxic_Astrocyte, etc.) and are
#     deliberately NOT duplicated here.
#
# SOURCES. The codes below are defined once, machine-readably, in
# .immune_source_refs(). Do not add a new code without adding its row there,
# otherwise it reaches the supplement as a bare string with no reference.
#
# PROVENANCE LEVELS, recorded per gene in immune_marker_sources.csv.
# Ordered from strongest to weakest. Only "primary" and "secondary" are claims
# about a publication, and only "primary" means somebody actually looked.
#   primary     checked against the defining publication, with the locus recorded
#   secondary   named as a signature member in a review citing the defining
#               publication, but the primary table itself was not read
#   attributed  a specific publication is recorded for this gene, but nobody has
#               recorded checking it. An attribution, not a verification.
#   database    came from the project's own marker compilation (code DB), which
#               the 03_markers source scripts build from the cited marker papers and
#               CellMarker 2.0. Not a citation. Trace it through that database if
#               challenged.
#   canonical   canonical pathway membership (code TXT), for example a gene being
#               part of the complement cascade. Not a publication claim at all.
#   unverified  inherits a SET-level source that names a PUBLICATION, with no
#               per-gene record. These are the genes that look cited and are not.
#               A non-zero count here is the thing to act on.
#
# Most genes here are "unverified", and that is deliberately visible rather than
# hidden: a gene without a per-gene record never inherits the set-level
# publication as if it had been checked.
# =============================================================================

## Shared configuration. Finds the project root and defines every folder.
.config <- c("config.R", "../config.R", "../../config.R", "scripts_public/config.R")
.config <- .config[file.exists(.config)][1]
if (is.na(.config)) stop("config.R not found. Run from the project root or from scripts_public/.")
source(.config)

source(file.path(BASE_DIR, "scripts_public", "03_markers", "marker_db_io.R"))

# -----------------------------------------------------------------------------
# 1. Immune set definitions (data)
# -----------------------------------------------------------------------------
# Each set: name, category, description, source (primary), genes,
# and optional gene_src = named vector of per-gene source overrides.

.immune_set_definitions <- function() {

  list(

    # ---- MICROGLIA STATES (replace the sparse M1/M2 split) -------------------

    Microglia_DAM = list(
      category = "Immune_State",
      description = "Disease-associated / MGnD microglia activation signature",
      # The set is the union of two signatures, so BOTH are recorded. A gene
      # that is only in one of them should say which, via gene_src.
      source = c("KerenShaul17", "Krasemann17"),
      genes = c("TREM2","TYROBP","APOE","CST7","LPL","CLEC7A","CD9","SPP1",
                "GPNMB","AXL","CD63","CTSB","CTSD","LGALS3","LGALS3BP","B2M",
                "CCL4","CCL3","CD68","ITGAX","TIMP2"),
      # PRIMARY provenance, read from the two main texts.
      # Keren-Shaul 2017, DAM. Genes named in the running text or in the marker
      # sentences, with where each was found:
      #   Tyrobp, Apoe   p1278 "initial DAM activation ... upregulation of Tyrobp,
      #                  Apoe" and p1285 "strong induction of Tyrobp in DAM"
      #   Cst7, Lpl      p1278 "lipid metabolism and phagocytic genes such as Apoe,
      #                  Lpl and Cystatin F (Cst7)"; p1281 late-stage upregulation
      #   Trem2          p1281 late-stage upregulation, and the Trem2-dependence result
      #   Cd9, Itgax,    p1279 "We identified CD9, Itgax (CD11c), Clec7a, and CD63
      #   Clec7a, Cd63   markers"; Cd9 also in the Fig 2D marker list
      #   B2m, Ctsd      p1283 "upregulation of genes such as B2m, Apoe ... and Ctsd"
      #   Timp2          p1281 "CD11c is co-expressed with TIMP2, a marker for DAM"
      # Krasemann 2017, MGnD. Genes named as disease-associated upregulated:
      #   Spp1, Itgax, Axl   "upregulated inflammatory molecules included Spp1,
      #                      Itgax, Axl, Lilrb4, Clec7a, Ccl2, Csf1, and Apoe"
      #   Clec7a, Gpnmb,     "Clec7a, Gpnmb, and Lgals3" (Figure 4B)
      #   Lgals3
      # Four genes are in BOTH signatures (APOE, TREM2, CLEC7A, ITGAX). They are
      # attributed to Keren-Shaul here because that is the paper the DAM label
      # comes from, not because Krasemann omits them.
      gene_src = c(TYROBP = "KerenShaul17", APOE = "KerenShaul17",
                   CST7 = "KerenShaul17", LPL = "KerenShaul17",
                   TREM2 = "KerenShaul17", CD9 = "KerenShaul17",
                   ITGAX = "KerenShaul17", CLEC7A = "KerenShaul17",
                   CD63 = "KerenShaul17", B2M = "KerenShaul17",
                   CTSD = "KerenShaul17", TIMP2 = "KerenShaul17",
                   SPP1 = "Krasemann17", AXL = "Krasemann17",
                   GPNMB = "Krasemann17", LGALS3 = "Krasemann17"),
      gene_evidence = c(TYROBP = "primary", APOE = "primary", CST7 = "primary",
                        LPL = "primary", TREM2 = "primary", CD9 = "primary",
                        ITGAX = "primary", CLEC7A = "primary", CD63 = "primary",
                        B2M = "primary", CTSD = "primary", TIMP2 = "primary",
                        SPP1 = "primary", AXL = "primary", GPNMB = "primary",
                        LGALS3 = "primary"),
      # UNVERIFIED, 5 of 21. None of these appears in the main text of
      # Keren-Shaul 2017, Krasemann 2017 or Deczkowska 2018.
      #   CTSB      only reachable through Deczkowska 2018, and there it describes
      #             a TDP-43 study reporting a DAM-LIKE profile, not the DAM
      #             definition. Too indirect to count.
      #   LGALS3BP  not found in any of the three
      #   CD68      not found in any of the three
      #   CCL3      not found. Krasemann names CCL2, not CCL3 or CCL4.
      #   CCL4      not found. Same problem as CCL3.
      # They stay labelled unverified in Table S8 because the primary
      # supplementary tables (Keren-Shaul Tables S1 and S3, Krasemann Table S1)
      # have not been checked for them.
      note = "Mouse single-cell signatures (5xFAD; multiple neurodegeneration models) applied to bulk pig data by orthology."
    ),

    Microglia_MHCII = list(
      category = "Immune_State",
      description = "MHC class II antigen-presenting microglia state",
      source = "TXT",
      # Symbols checked against the Sscrofa11.1 Ensembl annotation in use here,
      # which carries a MIXTURE of HLA- and SLA- prefixes.
      #   present in the annotation: HLA-DRA HLA-DOB SLA-DMA SLA-DMB SLA-DOA SLA-DQB1
      #   absent from it           : SLA-DRA SLA-DRB1 HLA-DMA HLA-DMB HLA-DRB1
      # An earlier list had the prefixes backwards in both directions, so 5 of
      # 11 members could never match and the set effectively ran on 6 genes. DQ,
      # a major class II isotype, was missing entirely. Now 11 of 11 map.
      genes = c("HLA-DRA","CD74","CIITA","CD86","CD80","CD40",
                "SLA-DMA","SLA-DMB","SLA-DQB1","SLA-DOA","HLA-DOB"),
      gene_src = c(`HLA-DRA` = "DB", CD86 = "DB", CD40 = "DB")
    ),

    Microglia_IFN = list(
      category = "Immune_State",
      description = "Interferon-responsive microglia state (type I IFN / ISGs)",
      source = "TXT",
      # Two corrections against the pig annotation.
      # 1. Three stale HGNC symbols, all of which failed to match the pig
      #    annotation while their current names match:
      #      DDX58   -> RIGI    (renamed 2021)
      #      MB21D1  -> CGAS    (renamed 2018)
      #      TMEM173 -> STING1  (renamed 2020)
      # 2. IRF5 and IRF8 removed. The other 23 members are interferon-stimulated
      #    genes or the IFN sensing and signalling core, so the set name is
      #    right and these two were the outliers. IRF5 is a TLR-MyD88
      #    pro-inflammatory factor and already sits in the M1_Proinflammatory
      #    sets. IRF8 is a constitutive microglial identity factor, which is
      #    also what Results 3.4.4 calls it, and is re-homed to Microglia_*
      #    by .base_set_corrections() below.
      genes = c("IFITM3","IRF7","STAT1","STAT2","GBP1","GBP2",
                "ISG15","IFIT1","IFIT3","MX1","MX2","OAS1","USP18","SP100",
                "SP110","SP140","BST2","RSAD2","OASL","CCL8","IFI27",
                "RIGI","CGAS","STING1"),
      gene_src = c(IFITM3 = "Li26", CCL8 = "Li26",
                   STAT1 = "DB", GBP2 = "DB", MX1 = "DB",
                   CGAS = "Lee20", STING1 = "Lee20")
    ),

    # ---- INNATE PATHWAY PANELS (complete versions) ---------------------------

    Complement_full = list(
      category = "Immune_Pathway",
      description = "Complete complement cascade: initiation, central, receptors, regulators",
      source = "TXT",
      genes = c("C1QA","C1QB","C1QC","C1R","C1S","C2","C3","C4A","C4B","CFB",
                "CFD","C5","C6","C7","C8A","C9","C3AR1","C5AR1","ITGAM","ITGB2",
                "CR1","VSIG4","CFH","CFI","CD55","CD46","CD59","SERPING1","CLU"),
      gene_src = c(C1QA = "DB", C1QB = "DB", C1QC = "DB", C3 = "DB",
                   C4A = "DB", C3AR1 = "DB", ITGAM = "DB", CLU = "Saba22")
    ),

    TLR_NFkB = list(
      category = "Immune_Pathway",
      description = "Toll-like receptors, adaptors and the NF-kB module",
      source = "TXT",
      genes = c("TLR1","TLR2","TLR3","TLR4","TLR5","TLR6","TLR7","TLR8","TLR9",
                "CD14","LY96","MYD88","TICAM1","IRAK1","IRAK4","TRAF6","TRAF3",
                "TBK1","RIPK1","NFKB1","NFKB2","RELA","RELB","REL","NFKBIA",
                "IKBKB","IKBKG","CHUK"),
      gene_src = c(TLR2 = "DB", TLR4 = "Vuono20", MYD88 = "DB",
                   TRAF6 = "DB", NFKB1 = "DB", RELA = "DB", IKBKB = "DB")
    ),

    Cytokine_full = list(
      category = "Immune_Pathway",
      description = "Cytokine network: TNF, IL-1, IL-6, pro- and anti-inflammatory, interferons",
      source = "TXT",
      genes = c("TNF","TNFRSF1A","TNFRSF1B","LTA","IL1A","IL1B","IL1RN","IL1R1",
                "IL18","IL18BP","IL33","IL6","IL6R","IL6ST","IL12A","IL12B",
                "IL23A","IL17A","IL10","IL10RA","IL10RB","TGFB1","IL4R",
                "IL13RA1","IFNG","IFNGR1","IFNAR1"),
      gene_src = c(TNF = "Saba22", IL6 = "Saba22", IL10 = "Saba22")
    ),

    Chemokine_Fractalkine = list(
      category = "Immune_Pathway",
      description = "Chemokines and the neuron-microglia fractalkine axis (synapse-pruning readout)",
      source = "TXT",
      genes = c("CX3CL1","CX3CR1","CCL2","CCL3","CCL4","CCL5","CCL8","CXCL8",
                "CXCL9","CXCL10","CXCL12","CXCL16","CCR1","CCR2","CCR5",
                "CXCR3","CXCR4"),
      gene_src = c(CX3CL1 = "Saba22", CX3CR1 = "Saba22",
                   CCL8 = "Li26", CCR5 = "Li26")
    ),

    # ---- ADAPTIVE / CYTOTOXIC (tests the Lee/Li T-cell hypothesis) -----------

    # Renamed from Tcell_Cytotoxic. The set carries the full T-helper lineage TF
    # panel (TBX21 Th1, GATA3 Th2, RORC Th17, FOXP3 Treg) alongside the
    # cytotoxic effectors, so "Cytotoxic" described only part of it.
    # PTPRC (CD45) removed: it is pan-leukocyte and in brain tissue the signal is
    # overwhelmingly microglial, so it tracked the microgliosis and inflated an
    # apparent T-cell signal. It already sits in Microglia_extended and
    # Homeostatic_Microglia_extended, so nothing is lost.
    # Note for interpretation: 11 of the remaining 31 have no match in the pig
    # annotation (TRAC, TRBC2, CD3G, CD7, CD28, ICOS, GZMA, GZMK, KLRB1, KLRD1,
    # IL17A), so any T-cell claim from this set is thin in these data.
    Tcell = list(
      category = "Immune_Pathway",
      description = "T-cell lineage and cytotoxic effector markers",
      source = "TXT",
      genes = c("CD2","CD3D","CD3E","CD3G","CD247","CD5","CD7","TRAC","TRBC2",
                "CD4","CD8A","CD8B","IL2RB","IL2RG","CD27","CD28","CD44",
                "ICOS","PRF1","GZMA","GZMB","GZMH","GZMK","NKG7","KLRD1","KLRB1",
                "TBX21","GATA3","RORC","FOXP3","IL17A"),
      gene_src = c(CD8A = "Li26", PRF1 = "Li26", GZMH = "Li26",
                   CD3D = "Lee20")
    )

  )
}

# -----------------------------------------------------------------------------
# 1b. Corrections to the base compilation
# -----------------------------------------------------------------------------
# These are misassignments in the ORIGINAL cell-type compilation, not in the
# immune sets above. They are applied as an explicit, idempotent patch rather
# than hand-edited into the saved .rds, so the reason for each stays attached to
# the change and a rebuild cannot quietly undo it.
#
# REMOVALS
#   RORB out of all six astrocyte sets. RORB is predominantly a cortical
#     projection-neuron marker. In a bulk sample a neuronal gene inside a glial
#     set makes the set partly track neurons, which matters here because the
#     central finding of the paper is neuronal marker loss.
#   CD14 out of the astrocyte and A2 sets. CD14 is the myeloid LPS co-receptor.
#     In brain tissue the signal is microglial, so it made the A2 "protective
#     astrocyte" set partly a microglial readout. It stays in TLR_NFkB, where it
#     belongs as part of the TLR4 complex.
#
# ADDITIONS
#   IRF8 into Microglia_standard and _extended. Removed from Microglia_IFN above
#     because it is a constitutive microglial identity factor rather than an
#     interferon-response gene. It lived in that one set only, so without this
#     it would leave the database entirely.
#   CD14 into the M1_Proinflammatory_Microglia sets. CD14 marks activated
#     microglia after injury, which is what M1_Proinflammatory describes.
#     Reversible, it is a judgement call not a correction.
#
# Tiers are nested (core within standard within extended), so every edit is
# applied across all tiers of a set to keep that nesting true. The metadata
# n_genes of a corrected set is not updated by this patch, in either build route.
.base_set_corrections <- function() {
  list(
    remove = list(
      RORB = c("Astrocyte_core", "Astrocyte_standard", "Astrocyte_extended",
               "Homeostatic_Astrocyte_core", "Homeostatic_Astrocyte_standard",
               "Homeostatic_Astrocyte_extended"),
      CD14 = c("Astrocyte_standard", "Astrocyte_extended",
               "A2_Neuroprotective_Astrocyte_core",
               "A2_Neuroprotective_Astrocyte_standard",
               "A2_Neuroprotective_Astrocyte_extended")
    ),
    add = list(
      IRF8 = c("Microglia_standard", "Microglia_extended"),
      CD14 = c("M1_Proinflammatory_Microglia_core",
               "M1_Proinflammatory_Microglia_standard",
               "M1_Proinflammatory_Microglia_extended")
    )
  )
}

# Apply the patch. Idempotent, so re-running is safe. A set named here that does
# not exist in the database is a hard error rather than a silent skip, because a
# typo in a set name would otherwise look like a successful correction.
apply_base_set_corrections <- function(genesets, verbose = TRUE) {
  corr <- .base_set_corrections()
  n_rm <- 0L
  n_add <- 0L

  for (g in names(corr$remove)) {
    for (s in corr$remove[[g]]) {
      if (is.null(genesets[[s]])) stop("base correction: unknown set ", s)
      if (g %in% genesets[[s]]) {
        genesets[[s]] <- base::setdiff(genesets[[s]], g)
        n_rm <- n_rm + 1L
        if (verbose) cat("   -", g, "removed from", s, "\n")
      }
    }
  }
  for (g in names(corr$add)) {
    for (s in corr$add[[g]]) {
      if (is.null(genesets[[s]])) stop("base correction: unknown set ", s)
      if (!(g %in% genesets[[s]])) {
        genesets[[s]] <- c(genesets[[s]], g)
        n_add <- n_add + 1L
        if (verbose) cat("   +", g, "added to", s, "\n")
      }
    }
  }
  if (verbose) cat("apply_base_set_corrections():", n_rm, "removals,", n_add, "additions\n")
  genesets
}

# -----------------------------------------------------------------------------
# 1c. Retired set names
# -----------------------------------------------------------------------------
# Found in the run after the Tcell_Cytotoxic to Tcell rename.
#
# rebuild_marker_database_with_immune() READS the saved .rds and layers on top of
# it, it does not rebuild from scratch. So renaming a set in this file creates the
# new name but leaves the OLD name sitting in the database forever, and because
# the .rds is then written back in place, every future rebuild carries it forward.
# rerun_marker_gsea.R reported "immune sets found: 9" against the 8 that were
# added, which is how it surfaced.
#
# A stale duplicate is not cosmetic. GSEA tests it like any other set, so it adds
# a test to the BH family and shifts the adjusted p value of every set in the
# marker GSEA. It also wastes a row if any downstream code ever selects sets by
# pattern instead of by explicit name.
#
# Retire a name here whenever a set is renamed. Keep the entry after the cleanup
# run, it is idempotent and it documents the rename.
.retired_sets <- function() {
  c(
    # renamed to Tcell_* (the set is lineage markers, not only cytotoxic
    # effectors, and PTPRC was dropped from it at the same time)
    "Tcell_Cytotoxic_core", "Tcell_Cytotoxic_standard", "Tcell_Cytotoxic_extended"
  )
}

# Drop retired names from both the gene-set list and the metadata. Idempotent.
# Silent when there is nothing to drop, so it does not shout on every later run.
drop_retired_sets <- function(genesets, metadata = NULL, verbose = TRUE) {
  retired <- .retired_sets()
  hit <- base::intersect(retired, names(genesets))
  if (length(hit)) {
    for (s in hit)
      if (verbose) cat("   x", s, "retired (", length(genesets[[s]]), "genes )\n")
    genesets <- genesets[base::setdiff(names(genesets), hit)]
  }
  if (!is.null(metadata)) {
    metadata <- as.data.frame(metadata, stringsAsFactors = FALSE)
    metadata <- metadata[!(metadata$set_name %in% retired), , drop = FALSE]
  }
  if (verbose)
    cat("drop_retired_sets():", length(hit), "retired set(s) removed,",
        length(genesets), "sets remain\n")
  list(genesets = genesets, metadata = metadata)
}

# -----------------------------------------------------------------------------
# 2. Core function: add immune sets to a gene-set list (+ metadata)
# -----------------------------------------------------------------------------
# The injection itself is add_curated_marker_sets() in marker_db_io.R, shared
# with add_compartment_marker_sets.R.
add_immune_marker_sets <- function(genesets, metadata = NULL,
                                   tier = "standard", verbose = TRUE) {
  add_curated_marker_sets(genesets, metadata, defs = .immune_set_definitions(),
                          tier = tier, verbose = verbose,
                          label = "add_immune_marker_sets():")
}

# -----------------------------------------------------------------------------
# 3. Provenance table (set_name, gene_symbol, source)
# -----------------------------------------------------------------------------
# Reference table. One row per source code, so every code that reaches the
# supplement carries a citation a reader can look up. Adding a code without a
# row here is caught by immune_marker_source_table() and
# immune_set_reference_table(), which stop.
#
# "DB" is the project's own marker compilation, hand-curated by the authors from
# the cited marker papers and CellMarker 2.0 (the 03_markers source scripts). It is
# not a citation, and its kind "internal database" is what maps it to the
# provenance level "database" below.
#
# PMID_TO_CONFIRM: Saba22, Vuono20, Li26, Lee20 and Wilton23 carry no PMID yet.
# DB and TXT have none by design, they are not publications.
.immune_source_refs <- function() {
  data.frame(
    source_code = c(
      "DB", "TXT", "KerenShaul17", "Krasemann17", "Deczkowska18",
      "Saba22", "Vuono20", "Li26", "Lee20", "Wilton23"),
    reference = c(
      "Project marker database, hand-curated by the authors from Malaiya et al. 2021, Gokce et al. 2016, Matsushima et al. 2023, Saunders et al. 2018, Jurga et al. 2020 and CellMarker 2.0",
      "Canonical pathway membership, not a single publication (KEGG, Reactome, Interferome and standard immunology texts)",
      "Keren-Shaul H, et al. A unique microglia type associated with restricting development of Alzheimer's disease. Cell. 2017;169(7):1276-1290",
      "Krasemann S, et al. The TREM2-APOE pathway drives the transcriptional phenotype of dysfunctional microglia in neurodegenerative diseases. Immunity. 2017;47(3):566-581",
      "Deczkowska A, et al. Disease-associated microglia, a universal immune sensor of neurodegeneration. Cell. 2018;173(5):1073-1081",
      "Saba J, et al. Neuroinflammation in Huntington's disease, a starring role for astrocyte and microglia. J Neuroimmune Pharmacol. 2022",
      "Vuono R, et al. The role of TLR4 and TREM2 variants in Huntington's disease progression. 2020",
      "Li X, et al. Single-nucleus transcriptomics of an engineered pig model reveals microglia-T cell interactions. 2026",
      "Lee H, et al. Cell type-specific transcriptomics reveals that mutant huntingtin leads to mitochondrial RNA release and neuronal innate immune activation. 2020",
      "Wilton DK, et al. Microglia and complement mediate early corticostriatal synapse loss in Huntington's disease. 2023"),
    pmid = c(
      NA_character_, NA_character_, "28602351", "28930663", "29775591",
      NA_character_, NA_character_, NA_character_, NA_character_, NA_character_),
    kind = c(
      "internal database", "canonical membership", "primary", "primary", "review",
      "review", "primary", "primary", "primary", "primary"),
    stringsAsFactors = FALSE)
}

# Per-gene provenance. Every gene gets a row, and every row states how well the
# assignment is supported. A gene with no gene_src entry inherits the SET-level
# source and is labelled "unverified", so a placeholder can never look like a
# citation.
immune_marker_source_table <- function(tier = "standard") {
  defs <- .immune_set_definitions()
  refs <- .immune_source_refs()
  rows <- list()
  for (nm in names(defs)) {
    d <- defs[[nm]]
    for (g in unique(d$genes)) {
      has_gene_src <- !is.null(d$gene_src) && g %in% names(d$gene_src)
      src <- if (has_gene_src) d$gene_src[[g]] else paste(d$source, collapse = " + ")
      # Provenance level. A gene that has a gene_src but no explicit
      # gene_evidence is not defaulted to "secondary", which would be too
      # generous. "DB" means the gene came from the project marker compilation,
      # and "TXT" means canonical pathway membership. Neither is a citation, so
      # neither is reported as one. The level is derived from the source code's
      # `kind` in .immune_source_refs().
      ev <- if (!has_gene_src) {
        # No per-gene record, so the SET-level source is all there is. That is
        # two very different situations and they must not share a label.
        #   TXT set    the set-level claim IS canonical pathway membership, for
        #              example a gene being part of the complement cascade.
        #              Nothing is missing. This is the provenance.
        #   paper set  the gene silently inherits a PUBLICATION claim that
        #              nobody has checked it against. This is the dangerous
        #              case, and the reason the level exists.
        set_kind <- refs$kind[match(d$source[1], refs$source_code)]
        if (identical(set_kind, "canonical membership")) "canonical" else "unverified"
      } else if (!is.null(d$gene_evidence) && g %in% names(d$gene_evidence)) {
        d$gene_evidence[[g]]
      } else {
        k <- refs$kind[match(src, refs$source_code)]
        if (identical(k, "internal database")) {
          "database"
        } else if (identical(k, "canonical membership")) {
          "canonical"
        } else {
          "attributed"
        }
      }
      rows[[length(rows) + 1]] <- data.frame(
        set_name          = paste0(nm, "_", tier),
        category          = d$category,
        gene_symbol       = g,
        source_code       = src,
        provenance        = ev,
        set_level_source  = paste(d$source, collapse = " + "),
        set_note          = if (is.null(d$note)) NA_character_ else d$note,
        stringsAsFactors  = FALSE)
    }
  }
  out <- do.call(rbind, rows)

  # every code used must be defined, otherwise it reaches the supplement bare
  used    <- unique(unlist(strsplit(c(out$source_code, out$set_level_source), " \\+ ")))
  unknown <- base::setdiff(trimws(used), refs$source_code)
  if (length(unknown) > 0) {
    stop("Undefined source code(s), add a row to .immune_source_refs(): ",
         paste(unknown, collapse = ", "))
  }

  lv <- c("primary", "secondary", "attributed", "database", "canonical", "unverified")
  tab <- table(factor(out$provenance, levels = lv))
  message("immune_marker_source_table(): ", nrow(out), " genes, ",
          paste(sprintf("%s %d", lv, as.integer(tab[lv])), collapse = ", "))
  if (tab[["unverified"]] > 0) {
    unv <- out[out$provenance == "unverified", ]
    warning(sprintf(paste0("%d gene(s) inherit a publication-level source with no ",
                           "per-gene record, so they look cited and are not: %s"),
                    nrow(unv), paste(unique(unv$gene_symbol), collapse = ", ")))
  }
  out
}

# Long-form reference sheet for the supplement, set against its citation.
immune_set_reference_table <- function(tier = "standard") {
  defs <- .immune_set_definitions()
  refs <- .immune_source_refs()
  rows <- list()
  for (nm in names(defs)) {
    d <- defs[[nm]]
    for (code in d$source) {
      r <- refs[refs$source_code == code, , drop = FALSE]
      if (nrow(r) == 0) {
        stop("Undefined source code '", code, "' on set ", nm,
             ", add a row to .immune_source_refs()")
      }
      rows[[length(rows) + 1]] <- data.frame(
        set_name    = paste0(nm, "_", tier),
        description = d$description,
        n_genes     = length(unique(d$genes)),
        source_code = code,
        reference   = r$reference[1],
        pmid        = r$pmid[1],
        kind        = r$kind[1],
        note        = if (is.null(d$note)) NA_character_ else d$note,
        stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, rows)
}

# -----------------------------------------------------------------------------
# 4. Standalone wrapper: load saved DB, augment, re-write outputs
# -----------------------------------------------------------------------------
# Must run after markers_to_GSEA_lists.Rmd and before the marker GSEA. The
# reader and the writer are in marker_db_io.R.
rebuild_marker_database_with_immune <- function(
    final_dir = file.path(MARKERS_DIR, "data", "final"),
    write = TRUE, verbose = TRUE) {

  db <- read_marker_database(final_dir)
  marker_genesets  <- db$genesets
  geneset_metadata <- db$metadata

  # Patch the base compilation first, then layer the immune sets on top.
  marker_genesets <- apply_base_set_corrections(marker_genesets, verbose = verbose)

  # Drop names left behind by earlier renames. Must run BEFORE the immune sets are
  # layered on, so a retired name cannot be resurrected by a stale metadata row.
  ret <- drop_retired_sets(marker_genesets, geneset_metadata, verbose = verbose)
  marker_genesets  <- ret$genesets
  geneset_metadata <- ret$metadata

  res <- add_immune_marker_sets(marker_genesets, geneset_metadata, verbose = verbose)
  marker_genesets  <- res$genesets
  geneset_metadata <- res$metadata

  if (!write) return(invisible(res))

  write_marker_database(marker_genesets, geneset_metadata, final_dir, verbose = verbose)

  # provenance, per gene and per set
  write.csv(immune_marker_source_table(),
            file.path(final_dir, "immune_marker_sources.csv"),
            row.names = FALSE)
  write.csv(immune_set_reference_table(),
            file.path(final_dir, "immune_set_references.csv"),
            row.names = FALSE)

  if (verbose) cat("Wrote immune_marker_sources.csv and immune_set_references.csv in", final_dir, "\n")
  invisible(res)
}

# -----------------------------------------------------------------------------
# 5. Standalone entry point (runs only via `Rscript`, not when source()d)
# -----------------------------------------------------------------------------
if (sys.nframe() == 0L) {
  rebuild_marker_database_with_immune()
}
