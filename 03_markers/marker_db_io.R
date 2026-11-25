# marker_db_io.R
#
# Shared helpers for the two curated add-on scripts, add_immune_marker_sets.R and
# add_compartment_marker_sets.R. Both inject fixed, hand-curated gene sets into the
# marker gene-set database (260209_marker_genesets) and, when run standalone, read
# the saved database and write it back. The injection, the reader and the writer
# were identical in the two scripts and live here once.
#
# This file does not source config.R. The add-on scripts source config.R first,
# then this file.

if (!exists("BASE_DIR")) stop("Source config.R before this helper.")

# -----------------------------------------------------------------------------
# 1. Inject curated sets into a gene-set list and its metadata
# -----------------------------------------------------------------------------
# `defs` is a named list, one element per set, each with category, description
# and genes. Every set is written at one tier (standard). Idempotent, an existing
# set of the same name is replaced, never doubled. Note that a replaced set moves
# to the end of the list, and the GMT and the long CSV follow the list order.
add_curated_marker_sets <- function(genesets, metadata = NULL, defs,
                                    tier = "standard", verbose = TRUE,
                                    label = "add_curated_marker_sets()") {

  stopifnot(is.list(genesets), is.list(defs), length(defs) > 0)

  if (!is.null(metadata)) metadata <- as.data.frame(metadata, stringsAsFactors = FALSE)

  added <- character(0)

  for (nm in names(defs)) {
    d        <- defs[[nm]]
    set_name <- paste0(nm, "_", tier)
    genes    <- unique(d$genes)

    # idempotent replace
    genesets[[set_name]] <- NULL
    genesets[[set_name]] <- genes

    if (!is.null(metadata)) {
      metadata <- metadata[metadata$set_name != set_name, , drop = FALSE]
      new_row  <- stats::setNames(
        as.list(rep(NA, ncol(metadata))), names(metadata))
      if ("set_name"    %in% names(new_row)) new_row$set_name    <- set_name
      if ("category"    %in% names(new_row)) new_row$category    <- d$category
      if ("tier"        %in% names(new_row)) new_row$tier        <- tier
      if ("n_genes"     %in% names(new_row)) new_row$n_genes     <- length(genes)
      if ("n_available" %in% names(new_row)) new_row$n_available <- length(genes)
      if ("capped"      %in% names(new_row)) new_row$capped      <- FALSE
      if ("description" %in% names(new_row)) new_row$description <- d$description
      metadata <- rbind(metadata, as.data.frame(new_row, stringsAsFactors = FALSE))
    }
    added <- c(added, set_name)
  }

  if (verbose) {
    cat(label, "added/refreshed", length(added), "sets (tier =", tier, ")\n")
    for (s in added) cat("   ", s, "(", length(genesets[[s]]), "genes )\n")
  }

  list(genesets = genesets, metadata = metadata, sets_added = added)
}

# -----------------------------------------------------------------------------
# 2. Read the saved database
# -----------------------------------------------------------------------------
# The two files are written by markers_to_GSEA_lists.Rmd (the full build) and
# rewritten in place by the standalone route of the add-on scripts.
read_marker_database <- function(final_dir) {
  rds_file  <- file.path(final_dir, "260209_marker_genesets.rds")
  meta_file <- file.path(final_dir, "260209_marker_genesets_metadata.rds")
  list(
    genesets = read_required(rds_file,  producer = "markers_to_GSEA_lists.Rmd"),
    metadata = read_required(meta_file, producer = "markers_to_GSEA_lists.Rmd")
  )
}

# -----------------------------------------------------------------------------
# 3. Write the database back
# -----------------------------------------------------------------------------
# Writes the gene-set list, its metadata, the long CSV (set_name, category, tier,
# gene_symbol), the GMT and the standard-tier TXT. This is the standalone route
# of the add-on scripts. The full build in markers_to_GSEA_lists.Rmd has its own
# writer, which also writes the core and extended TXT files and the summary CSV,
# and whose TXT lines differ from these in trailing whitespace.
write_marker_database <- function(genesets, metadata, final_dir, verbose = TRUE) {

  rds_file  <- file.path(final_dir, "260209_marker_genesets.rds")
  meta_file <- file.path(final_dir, "260209_marker_genesets_metadata.rds")

  # 3a. RDS
  saveRDS(genesets, rds_file)
  saveRDS(metadata, meta_file)

  # 3b. long CSV (set_name, category, tier, gene_symbol)
  meta_df <- as.data.frame(metadata, stringsAsFactors = FALSE)
  long_rows <- list()
  for (s in names(genesets)) {
    m <- meta_df[meta_df$set_name == s, , drop = FALSE]
    long_rows[[length(long_rows) + 1]] <- data.frame(
      set_name    = s,
      category    = if (nrow(m)) m$category[1] else NA_character_,
      tier        = if (nrow(m)) m$tier[1]     else NA_character_,
      gene_symbol = genesets[[s]],
      stringsAsFactors = FALSE)
  }
  long_file <- file.path(final_dir, "260209_marker_genesets_long.csv")
  write.csv(do.call(rbind, long_rows), long_file, row.names = FALSE)

  # 3c. GMT (set_name \t description \t genes)
  gmt_lines <- vapply(names(genesets), function(s) {
    m    <- meta_df[meta_df$set_name == s, , drop = FALSE]
    desc <- if (nrow(m)) m$description[1] else s
    paste(c(s, desc, genesets[[s]]), collapse = "\t")
  }, character(1))
  gmt_file <- file.path(final_dir, "260209_marker_genesets.gmt")
  writeLines(gmt_lines, gmt_file)

  # 3d. standard-tier human-readable TXT (the only tier the add-ons change)
  txt_file <- file.path(final_dir, "260209_marker_genesets_standard.txt")
  con <- file(txt_file, "w")
  writeLines(c("MARKER GENE SETS - STANDARD TIER",
               paste("Generated:", Sys.Date()),
               strrep("=", 60), ""), con)
  for (s in grep("_standard$", names(genesets), value = TRUE)) {
    m    <- meta_df[meta_df$set_name == s, , drop = FALSE]
    desc <- if (nrow(m)) m$description[1] else ""
    writeLines(c(s,
                 paste("Description:", desc),
                 paste("N genes:", length(genesets[[s]])),
                 paste("Genes:", paste(genesets[[s]], collapse = ", ")),
                 strrep("-", 40), ""), con)
  }
  close(con)

  if (verbose) cat("Re-wrote: .rds, _metadata.rds, _long.csv, .gmt, _standard.txt in", final_dir, "\n")
  invisible(c(rds_file, meta_file, long_file, gmt_file, txt_file))
}
