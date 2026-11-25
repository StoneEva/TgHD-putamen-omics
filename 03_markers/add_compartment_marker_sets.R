# =============================================================================
# add_compartment_marker_sets.R
# Adds the striatal striosome and matrix compartment marker sets to the master
# marker gene-set database (260209_marker_genesets).
#
# Same pattern as add_immune_marker_sets.R: a curated, idempotent add-on that can
# be run on its own (Rscript) to patch the saved database, or source()d inside the
# database build (markers_to_GSEA_lists.Rmd) so a full rebuild keeps it.
#
# SOURCE: striosome and matrix markers from Matsushima et al. 2023 (snRNA-seq
# striatal compartments) plus canonical compartment markers. The core and
# extended tiers of that curation are pooled here into one standard set each,
# 61 striosome and 37 matrix genes, listed below.
#
# NOTE on interpretation: bulk RNA-seq cannot resolve a spatial compartment, so
# these sets test whether the striosome and matrix marker pools move together or
# apart, nothing more.
#
# HOW TO USE
#   (a) Standalone:  Rscript add_compartment_marker_sets.R
#   (b) In the build Rmd, the export chunk sources this file and calls
#         res <- add_compartment_marker_sets(marker_genesets, geneset_metadata)
#         marker_genesets  <- res$genesets
#         geneset_metadata <- res$metadata
#
# Single "standard" tier per set. Idempotent (same-named sets are replaced).
# Detection filter bypassed on purpose (full curated list kept).
# =============================================================================

## Shared configuration. Finds the project root and defines every folder.
.config <- c("config.R", "../config.R", "../../config.R", "scripts_public/config.R")
.config <- .config[file.exists(.config)][1]
if (is.na(.config)) stop("config.R not found. Run from the project root or from scripts_public/.")
source(.config)

source(file.path(BASE_DIR, "scripts_public", "03_markers", "marker_db_io.R"))

# -----------------------------------------------------------------------------
# 1. Compartment set definitions
# -----------------------------------------------------------------------------
.compartment_set_definitions <- function() {
  list(
    Striosome = list(
      category    = "MSN_Compartment",
      description = "Striatal striosome (patch) compartment markers (Matsushima 2023 + canonical)",
      source      = "Matsushima2023",
      genes = c("OPRM1","HTR2A","EPHA5","RXRG","NNAT","LYPD1","TAC1","CDH10","BACH2",
                "GAD1","KHDRBS3","LGI1","CACNA1C","CDH11","CDH18","COL25A1","CPE",
                "CTNNA1","DPP6","FNIP2","GABRA5","GALNTL6","GDPD5","GHR","GPC6","GPHN",
                "GPM6A","GPR149","GRAMD1B","IVNS1ABP","JARID2","KCNH1","LIN28B","LSAMP",
                "MAGI2","MAML3","MYO3B","NETO1","OXR1","PBX3","PDE4A","PHACTR1","PLCL2",
                "PRKCE","RAB3C","RIMBP2","RIPOR2","RNF150","RUNX1T1","SEMA6D","SLC35F1",
                "SORBS2","SORCS1","SPOCK3","SPON1","TENM3","TMEM178B","TRPC7","TRPS1",
                "TSHZ1","XYLT1")
    ),
    Matrix = list(
      category    = "MSN_Compartment",
      description = "Striatal matrix compartment markers (Matsushima 2023 + canonical)",
      source      = "Matsushima2023",
      genes = c("EPHA4","ID4","ZFHX3","CNTNAP2","GRM1","GRM8","CDH2","CDH4","CTNND2",
                "NLGN1","GPR155","KCNA4","CDH12","DOCK10","EDIL3","GULP1","KIRREL3",
                "LIMCH1","LRRN2","PCDH7","PCDH9","PDZD2","PRR16","RFX3","RPS6KA5",
                "SAMD5","SASH1","SDC2","SFXN5","SGK3","SLC7A14","SMARCA2","SRGAP3",
                "SYT2","TBC1D4","THSD7A","TMTC1")
    )
  )
}

# -----------------------------------------------------------------------------
# 2. Core function: add compartment sets to a gene-set list (+ metadata)
# -----------------------------------------------------------------------------
# The injection itself is add_curated_marker_sets() in marker_db_io.R, shared
# with add_immune_marker_sets.R.
add_compartment_marker_sets <- function(genesets, metadata = NULL,
                                        tier = "standard", verbose = TRUE) {
  add_curated_marker_sets(genesets, metadata, defs = .compartment_set_definitions(),
                          tier = tier, verbose = verbose,
                          label = "add_compartment_marker_sets():")
}

# -----------------------------------------------------------------------------
# 3. Provenance table
# -----------------------------------------------------------------------------
# One row per gene with its set and source code. Written to
# compartment_marker_sources.csv by the standalone route. Whether it becomes a
# Table S8 sheet is still to be decided.
compartment_marker_source_table <- function(tier = "standard") {
  defs <- .compartment_set_definitions()
  rows <- list()
  for (nm in names(defs)) {
    d <- defs[[nm]]
    for (g in unique(d$genes)) {
      rows[[length(rows) + 1]] <- data.frame(
        set_name = paste0(nm, "_", tier), category = d$category,
        gene_symbol = g, source = d$source, stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, rows)
}

# -----------------------------------------------------------------------------
# 4. Standalone wrapper: load saved DB, augment, re-write outputs
# -----------------------------------------------------------------------------
# Must run after markers_to_GSEA_lists.Rmd and before the marker GSEA. The
# reader and the writer are in marker_db_io.R.
rebuild_marker_database_with_compartment <- function(
    final_dir = file.path(MARKERS_DIR, "data", "final"),
    write = TRUE, verbose = TRUE) {

  db <- read_marker_database(final_dir)
  marker_genesets  <- db$genesets
  geneset_metadata <- db$metadata

  res <- add_compartment_marker_sets(marker_genesets, geneset_metadata, verbose = verbose)
  marker_genesets  <- res$genesets
  geneset_metadata <- res$metadata

  if (!write) return(invisible(res))

  write_marker_database(marker_genesets, geneset_metadata, final_dir, verbose = verbose)

  write.csv(compartment_marker_source_table(),
            file.path(final_dir, "compartment_marker_sources.csv"), row.names = FALSE)

  if (verbose) cat("Wrote compartment_marker_sources.csv in", final_dir, "\n")
  invisible(res)
}

# -----------------------------------------------------------------------------
# 5. Standalone entry point (runs only via Rscript, not when source()d)
# -----------------------------------------------------------------------------
if (sys.nframe() == 0L) {
  rebuild_marker_database_with_compartment()
}
