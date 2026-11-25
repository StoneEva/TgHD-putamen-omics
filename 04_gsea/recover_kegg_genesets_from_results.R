# recover_kegg_genesets_from_results.R
#
# Rebuilds the KEGG gene-set tables that a saved GSEA run used, from the run itself,
# and saves them in the form get_or_download() in gsea_main.Rmd reads.
#
# Why. KEGG is a live database and the pathway membership the manuscript GSEA used
# (July 2026) was fetched on the fly and never saved. A fresh fetch has one more
# pathway and updated memberships, so a re-run cannot match. Every gseaResult object
# keeps the gene sets it was tested against in its @geneSets slot (pathway ID to Entrez
# IDs) and the pathway names of every tested set in @result, so the tables can be
# taken back out of the saved objects, exactly as they were.
#
# Usage, from the project root or from scripts_public/:
#
#   Rscript scripts_public/04_gsea/recover_kegg_genesets_from_results.R <baseline_dir> [YYYY-MM-DD|NA] [kegg|msigdbr]
#
# Mode kegg (default). <baseline_dir> is the folder that holds gsea_KEGG_human_all_ALL.rds
# and gsea_KEGG_pig_all_ALL.rds as they were saved for the manuscript (a snapshot taken
# by tools/compare_outputs.R, or the folder itself before any re-run).
# Mode msigdbr. <baseline_dir> is the folder that holds
# 260210_GSEA_new3_all_gsea_results.rds (the saved_objects/ folder of the snapshot). The
# Hallmark and WikiPathways tables that 04_gsea/gsea_extended.Rmd ran on are rebuilt
# from the @geneSets slot of that object, as two-column tables (gs_name, gene_symbol),
# the two columns the scripts use.
# The date, default the modification date of the baseline object (pass NA to keep that
# default when giving the mode), becomes the download_date and the file-name date of
# the recovered tables. Any genesets_<name>_<later date>.rds in SAVED_OBJECTS is renamed
# with the suffix .superseded so that get_or_download() picks the recovered tables,
# which it does by the newest date in the file name.
#
# The pathway name of a set that was never tested (fewer than 10 or more than 500 genes
# in every ranked list) is not in @result. Those names are taken from a fresh
# genesets_KEGG_<org>_*.rds if one is present, otherwise the ID stands in. They do not
# affect any result, because such a set is never tested.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: recover_kegg_genesets_from_results.R <baseline_gsea_results_dir> [YYYY-MM-DD]", call. = FALSE)
}
baseline_dir <- normalizePath(args[1], winslash = "/", mustWork = TRUE)
date_arg <- if (length(args) >= 2 && args[2] != "NA") args[2] else NA_character_

.config <- c("config.R", "../config.R", "../../config.R", "scripts_public/config.R")
.config <- .config[file.exists(.config)][1]
if (is.na(.config)) stop("config.R not found. Run from the project root or from scripts_public/.", call. = FALSE)
source(.config)
suppressPackageStartupMessages(library(DOSE))

recover_one <- function(org, object_file) {
  path <- file.path(baseline_dir, object_file)
  if (!file.exists(path)) stop("Baseline object not found: ", path, call. = FALSE)
  nested <- readRDS(path)

  # every gseaResult in the nested list, in order
  results <- list()
  for (dataset in names(nested)) {
    for (comparison in names(nested[[dataset]])) {
      results[[paste(dataset, comparison)]] <- nested[[dataset]][[comparison]]
    }
  }
  if (length(results) == 0) stop(object_file, " holds no gseaResult", call. = FALSE)
  if (!all(vapply(results, inherits, logical(1), "gseaResult"))) {
    stop(object_file, " holds an element that is not a gseaResult", call. = FALSE)
  }

  # the gene sets must be the same in every run of the object. If the runs were made
  # against different downloads (an RNA cache from one month, proteomics from another),
  # the groups are listed and the script stops, because one table cannot reproduce both.
  reps <- list(); group_of <- character(length(results))
  for (k in seq_along(results)) {
    g <- NA_integer_
    for (j in seq_along(reps)) if (identical(results[[k]]@geneSets, reps[[j]])) { g <- j; break }
    if (is.na(g)) { reps[[length(reps) + 1]] <- results[[k]]@geneSets; g <- length(reps) }
    group_of[k] <- as.character(g)
  }
  if (length(reps) > 1) {
    for (j in seq_along(reps)) {
      message(object_file, ": gene-set version ", j, " (", length(reps[[j]]), " pathways) used by: ",
              paste(names(results)[group_of == as.character(j)], collapse = ", "))
    }
    stop(object_file, ": the runs were made against ", length(reps), " different KEGG downloads, see above.",
         call. = FALSE)
  }
  sets <- reps[[1]]
  if (is.null(names(sets)) || any(!nzchar(names(sets)))) stop(object_file, ": unnamed gene sets", call. = FALSE)

  term2gene <- data.frame(
    from = rep(names(sets), lengths(sets)),
    to   = unlist(sets, use.names = FALSE),
    stringsAsFactors = FALSE
  )

  # names of the tested sets, pooled over every run
  named <- do.call(rbind, lapply(results, function(r) {
    data.frame(from = as.character(r@result$ID), to = as.character(r@result$Description),
               stringsAsFactors = FALSE)
  }))
  named <- unique(named)
  if (any(duplicated(named$from))) {
    dup <- named$from[duplicated(named$from)]
    stop(object_file, ": a pathway carries two names across runs: ", paste(unique(dup), collapse = ", "), call. = FALSE)
  }
  unnamed <- setdiff(names(sets), named$from)
  fresh_names <- NULL
  if (length(unnamed) > 0) {
    fresh <- sort(list.files(SAVED_OBJECTS, pattern = paste0("^genesets_KEGG_", org, "_\\d{4}-\\d{2}-\\d{2}\\.rds$"),
                             full.names = TRUE))
    if (length(fresh) > 0) {
      f <- readRDS(fresh[length(fresh)])
      fresh_names <- f$KEGGPATHID2NAME
      fresh_names <- fresh_names[fresh_names$from %in% unnamed, c("from", "to")]
    }
    still <- setdiff(unnamed, if (is.null(fresh_names)) character(0) else fresh_names$from)
    named <- rbind(named, fresh_names,
                   data.frame(from = still, to = still, stringsAsFactors = FALSE))
    message(org, ": ", length(unnamed), " set(s) were never tested and have no name in the results, ",
            if (is.null(fresh_names)) 0 else nrow(fresh_names), " name(s) taken from the fresh download, ",
            length(still), " left as the ID")
  }
  term2name <- named[match(names(sets), named$from), ]
  rownames(term2name) <- NULL

  obj <- list(KEGGPATHID2EXTID = term2gene, KEGGPATHID2NAME = term2name)

  date_use <- if (!is.na(date_arg)) date_arg else format(as.Date(file.info(path)$mtime), "%Y-%m-%d")
  attr(obj, "download_date") <- date_use
  attr(obj, "recovered_from") <- paste0(object_file, " (", length(results), " runs, saved ",
                                        format(file.info(path)$mtime, "%Y-%m-%d %H:%M"), ")")

  # move a later fresh download out of the way, so the recovered table is the newest
  pattern <- paste0("^genesets_KEGG_", org, "_(\\d{4}-\\d{2}-\\d{2})\\.rds$")
  existing <- list.files(SAVED_OBJECTS, pattern = pattern)
  for (e in existing) {
    d <- sub(pattern, "\\1", e)
    if (d > date_use) {
      from <- file.path(SAVED_OBJECTS, e)
      to   <- paste0(from, ".superseded")
      if (!file.rename(from, to)) stop("Could not rename ", from, call. = FALSE)
      message(org, ": ", e, " renamed to ", basename(to), " (fetched after the manuscript run)")
    }
  }

  out <- file.path(SAVED_OBJECTS, paste0("genesets_KEGG_", org, "_", date_use, ".rds"))
  saveRDS(obj, out)
  message(org, ": ", length(sets), " pathways, ", nrow(term2gene), " pathway-gene rows, ",
          sum(term2name$from %in% named$from), " names, written to ", basename(out))
  invisible(out)
}

# ---- msigdbr (Hallmark, WikiPathways) from the extended nested object ----
# 04_gsea/gsea_extended.Rmd stores its runs in 260210_GSEA_new3_all_gsea_results.rds,
# one gseaResult per database and dataset, tested against the msigdbr tables of the
# day. The scripts use two columns of those tables, gs_name and gene_symbol, and both
# are in @geneSets, so the table is rebuilt in that two-column form.
recover_msigdbr <- function(slot, name, nested_file) {
  path <- file.path(baseline_dir, nested_file)
  if (!file.exists(path)) stop("Baseline object not found: ", path, call. = FALSE)
  nested <- readRDS(path)
  runs <- nested[[slot]]
  if (is.null(runs) || length(runs) == 0) stop(nested_file, " has no $", slot, " slot", call. = FALSE)
  if (!all(vapply(runs, inherits, logical(1), "gseaResult"))) {
    stop(nested_file, " $", slot, " holds an element that is not a gseaResult", call. = FALSE)
  }
  reps <- list(); group_of <- character(length(runs))
  for (k in seq_along(runs)) {
    g <- NA_integer_
    for (j in seq_along(reps)) if (identical(runs[[k]]@geneSets, reps[[j]])) { g <- j; break }
    if (is.na(g)) { reps[[length(reps) + 1]] <- runs[[k]]@geneSets; g <- length(reps) }
    group_of[k] <- as.character(g)
  }
  if (length(reps) > 1) {
    for (j in seq_along(reps)) {
      message(slot, ": gene-set version ", j, " (", length(reps[[j]]), " sets) used by: ",
              paste(names(runs)[group_of == as.character(j)], collapse = ", "))
    }
    stop(nested_file, " $", slot, ": the runs were made against ", length(reps),
         " different tables, see above.", call. = FALSE)
  }
  sets <- reps[[1]]
  obj <- data.frame(gs_name = rep(names(sets), lengths(sets)),
                    gene_symbol = unlist(sets, use.names = FALSE),
                    stringsAsFactors = FALSE)

  date_use <- if (!is.na(date_arg)) date_arg else format(as.Date(file.info(path)$mtime), "%Y-%m-%d")
  attr(obj, "download_date") <- date_use
  attr(obj, "recovered_from") <- paste0(nested_file, " $", slot, " (", length(runs), " runs, saved ",
                                        format(file.info(path)$mtime, "%Y-%m-%d %H:%M"), ")")

  # how the recovered table differs from a later fetch, for the log
  pattern <- paste0("^genesets_", name, "_(\\d{4}-\\d{2}-\\d{2})\\.rds$")
  existing <- list.files(SAVED_OBJECTS, pattern = pattern)
  for (e in existing) {
    d <- sub(pattern, "\\1", e)
    if (d > date_use) {
      later <- readRDS(file.path(SAVED_OBJECTS, e))
      later_sets <- split(as.character(later$gene_symbol), as.character(later$gs_name))
      only_old <- setdiff(names(sets), names(later_sets)); only_new <- setdiff(names(later_sets), names(sets))
      changed <- sum(vapply(intersect(names(sets), names(later_sets)),
                            function(n) !setequal(sets[[n]], later_sets[[n]]), logical(1)))
      message(name, " against ", e, ": ", length(only_old), " set(s) only in the recovered table, ",
              length(only_new), " only in the later fetch, ", changed, " shared set(s) with a different membership")
      from <- file.path(SAVED_OBJECTS, e); to <- paste0(from, ".superseded")
      if (!file.rename(from, to)) stop("Could not rename ", from, call. = FALSE)
      message(name, ": ", e, " renamed to ", basename(to), " (fetched after the manuscript run)")
    }
  }
  out <- file.path(SAVED_OBJECTS, paste0("genesets_", name, "_", date_use, ".rds"))
  saveRDS(obj, out)
  message(name, ": ", length(sets), " sets, ", nrow(obj), " set-gene rows, written to ", basename(out))
  invisible(out)
}

mode <- if (length(args) >= 3) args[3] else "kegg"
if (mode == "kegg") {
  recover_one("hsa", "gsea_KEGG_human_all_ALL.rds")
  recover_one("ssc", "gsea_KEGG_pig_all_ALL.rds")
  message("Done. gsea_main.Rmd now reads these tables through get_or_download(). Re-knit it.")
} else if (mode == "msigdbr") {
  recover_msigdbr("hallmark", "msigdbr_hallmark", "260210_GSEA_new3_all_gsea_results.rds")
  recover_msigdbr("wikipathways", "msigdbr_wikipathways", "260210_GSEA_new3_all_gsea_results.rds")
  message("Done. gsea_extended.Rmd and gsea_main.Rmd now read these tables through get_or_download(). Re-knit gsea_extended.Rmd.")
} else {
  stop("Third argument must be kegg (default) or msigdbr", call. = FALSE)
}
