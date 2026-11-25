# config.R
#
# Shared configuration for every script in scripts_public/. Source this file first.
# It defines the project root, the folders every script reads and writes, and the
# function masking that keeps dplyr and base set operations unambiguous.
#
# The project root is the folder that holds saved_objects/, prot_RNA_multiomics_final/,
# markers_sources/, manuscript_figures/ and sources/. It is found in this order.
#   1. the environment variable TGHD_ROOT, if set,
#   2. here::here(), which walks up from the working directory to the nearest .here
#      or .Rproj marker,
#   3. the parent of that folder (the case when scripts_public/ sits inside the
#      project and the working directory is scripts_public/ itself).
# If saved_objects/ is not found under any of these the script stops, because every
# downstream object lives there.

suppressPackageStartupMessages(library(here))

.find_root <- function() {
  env_root <- Sys.getenv("TGHD_ROOT", unset = "")
  if (nzchar(env_root)) {
    if (!dir.exists(env_root)) stop("TGHD_ROOT is set to a folder that does not exist: ", env_root, call. = FALSE)
    return(normalizePath(env_root, winslash = "/"))
  }
  candidates <- c(here::here(), dirname(here::here()))
  for (d in candidates) {
    if (dir.exists(file.path(d, "saved_objects"))) return(normalizePath(d, winslash = "/"))
  }
  # A fresh checkout has no saved_objects/ yet (01_rnaseq_DE/rnaseq_DE.Rmd creates it).
  # The nearest marker folder is then the root.
  message("No saved_objects/ found under ", candidates[1], " or its parent. Using ",
          candidates[1], " as the project root. Set TGHD_ROOT to override.")
  normalizePath(candidates[1], winslash = "/")
}

BASE_DIR <- .find_root()

# Folders. Every path below is relative to BASE_DIR, so the on-disk layout of the
# project is unchanged by the cleanup.
SAVED_OBJECTS   <- file.path(BASE_DIR, "saved_objects")
MULTIOMICS_DIR  <- file.path(BASE_DIR, "prot_RNA_multiomics_final")
GSEA_DIR        <- file.path(MULTIOMICS_DIR, "saved_objects", "gsea_results")
PATHWAY_META_DIR <- file.path(MULTIOMICS_DIR, "pathway_metadata")
MARKERS_DIR     <- file.path(BASE_DIR, "markers_sources")
# The marker gene sets the manuscript used, shipped with the scripts (README section
# 4.5). 03_markers/ rebuilds them into markers_sources/data/final/, and a rebuild
# against a newer Ensembl release moves a handful of genes, so GSEA, the figures and
# the tables read this fixed copy.
MARKER_SETS_DIR <- file.path(BASE_DIR, "scripts_public", "data", "marker_genesets")
MARKER_SETS_RDS <- file.path(MARKER_SETS_DIR, "260209_marker_genesets.rds")
MARKER_META_RDS <- file.path(MARKER_SETS_DIR, "260209_marker_genesets_metadata.rds")
SOURCES_DIR     <- file.path(BASE_DIR, "sources")
FIG_DIR         <- file.path(BASE_DIR, "manuscript_figures")
FIG_MANU_MAIN   <- file.path(FIG_DIR, "final_figures", "figures_main_v1")
FIG_MANU_SUPP   <- file.path(FIG_DIR, "final_figures", "figures_supp_v1")
SUPP_TABLES_DIR <- file.path(FIG_DIR, "supp_tables")

# External inputs that no script in the pipeline produces (rMATS outputs, literature
# supplements, web-tool exports). On the original machine the rMATS files live in a
# folder outside the project. Point TGHD_EXTERNAL_DIR at that folder, or copy the
# files into data/external/ next to this file. The README lists every file.
EXTERNAL_DIR <- Sys.getenv("TGHD_EXTERNAL_DIR", unset = "")
if (!nzchar(EXTERNAL_DIR)) {
  .ext_candidates <- c(file.path(BASE_DIR, "scripts_public", "data", "external"),
                       file.path(BASE_DIR, "data", "external"))
  EXTERNAL_DIR <- .ext_candidates[dir.exists(.ext_candidates)][1]
  if (is.na(EXTERNAL_DIR)) EXTERNAL_DIR <- .ext_candidates[1]
}

# Gene-set tables that come from a live query (KEGG REST, msigdbr), shipped with the
# scripts as they were used for the manuscript (README section 5). get_or_download()
# below reads them from here first.
GENESETS_DIR <- file.path(BASE_DIR, "scripts_public", "data", "genesets")

# Dated pipeline objects. The dates are part of the file names that six or seven
# scripts share, so they are kept as they are. The date is the day the object was first
# built, not a version to be updated.
# Extended GSEA (Hallmark, MitoCarta, WikiPathways). The run the manuscript used is
# shipped with the scripts (README section 4.6), as the nested object and the flat
# table, and that is what the figures, the tables and the pathway metadata read.
# 04_gsea/gsea_extended.Rmd writes a new run to the _BUILD path in saved_objects/ and
# 04_gsea/rebuild_extended_gsea_master_v21.R flattens it there. fgsea's permutation
# statistics are Monte Carlo estimates, so a new run differs from the shipped one at
# the margin even on identical inputs. Point the two names below at the _BUILD files
# to carry a new run through the pipeline.
EXTENDED_GSEA_DIR          <- file.path(BASE_DIR, "scripts_public", "data", "gsea_extended")
EXTENDED_GSEA_NESTED       <- file.path(EXTENDED_GSEA_DIR, "260210_GSEA_new3_all_gsea_results.rds")
EXTENDED_GSEA_FLAT         <- file.path(EXTENDED_GSEA_DIR, "260210_GSEA_new3_all_results_master_v21.rds")
EXTENDED_GSEA_NESTED_BUILD <- file.path(SAVED_OBJECTS, "260210_GSEA_new3_all_gsea_results.rds")
EXTENDED_GSEA_FLAT_BUILD   <- file.path(SAVED_OBJECTS, "260210_GSEA_new3_all_results_master_v21.rds")

# Pathway names and classes fetched by 05_pathway_metadata/pathway_metadata.Rmd
# (KEGG REST, GO.db, reactome.db). The five cache files the manuscript metadata was
# built from (February 2026) are shipped here and read first, README section 4.7.
PATHWAY_META_CACHE_DIR <- file.path(BASE_DIR, "scripts_public", "data", "pathway_metadata_cache")
PATHWAY_META_RDS     <- file.path(PATHWAY_META_DIR, "master_pathway_metadata_260211_pathway_metadata_unified.rds")

# Function masking. dplyr verbs win over every other package, and the three base set
# operations are pinned to base so that a session with conflicted and Biostrings loaded
# cannot stop on "setdiff found in 3 packages".
if (requireNamespace("dplyr", quietly = TRUE)) {
  select    <- dplyr::select
  filter    <- dplyr::filter
  mutate    <- dplyr::mutate
  rename    <- dplyr::rename
  arrange   <- dplyr::arrange
  summarise <- dplyr::summarise
}
intersect <- base::intersect
setdiff   <- base::setdiff
union     <- base::union

# One loud reader for required inputs. Every script uses it instead of
# if (file.exists(p)) readRDS(p) else NULL.
read_required <- function(path, producer = NULL, reader = readRDS, ...) {
  if (!file.exists(path)) {
    stop("Required input not found: ", path,
         if (!is.null(producer)) paste0("\n  It is written by ", producer, ". Run that first.") else "",
         call. = FALSE)
  }
  reader(path, ...)
}

# Gene-set tables from a live query (KEGG REST, msigdbr). The table named <name> is
# read from genesets_<name>_<date>.rds, the newest date wins, looked for in
# GENESETS_DIR (the shipped copies) and SAVED_OBJECTS (downloads made on this
# machine). Only when neither folder has one is fetch_fn() called, and the result is
# saved in SAVED_OBJECTS with the fetch date in its name and in the attribute
# download_date. To force a fresh fetch, remove or rename every file of that name.
get_or_download <- function(name, fetch_fn) {
  pattern  <- paste0("^genesets_", name, "_\\d{4}-\\d{2}-\\d{2}\\.rds$")
  existing <- c(list.files(GENESETS_DIR, pattern = pattern, full.names = TRUE),
                list.files(SAVED_OBJECTS, pattern = pattern, full.names = TRUE))
  if (length(existing) > 0) {
    path <- existing[order(basename(existing))][length(existing)]
    obj  <- readRDS(path)
    message("Gene sets ", name, " read from ", path,
            " (downloaded ", attr(obj, "download_date"), ")")
    return(obj)
  }
  obj <- fetch_fn()
  attr(obj, "download_date") <- format(Sys.Date(), "%Y-%m-%d")
  dir.create(SAVED_OBJECTS, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(SAVED_OBJECTS, paste0("genesets_", name, "_", attr(obj, "download_date"), ".rds"))
  saveRDS(obj, path)
  message("Gene sets ", name, " downloaded and saved to ", path)
  obj
}

# Write a plot once per destination folder, PDF and PNG, creating the folders. The PDF
# device is ggsave's default (grDevices::pdf), the same the original scripts used, so
# the files stay comparable. Extra arguments go to both ggsave calls.
save_panel <- function(plot, stem, dirs, width, height, dpi = 300, ...) {
  for (d in dirs) {
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
    ggplot2::ggsave(file.path(d, paste0(stem, ".pdf")), plot, width = width, height = height, ...)
    ggplot2::ggsave(file.path(d, paste0(stem, ".png")), plot, width = width, height = height,
                    dpi = dpi, ...)
  }
  message("Wrote ", stem, " to ", paste(dirs, collapse = ", "))
  invisible(file.path(dirs, paste0(stem, ".pdf")))
}
