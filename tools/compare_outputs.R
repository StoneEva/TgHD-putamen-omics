# compare_outputs.R
#
# Checks that the cleaned scripts in scripts_public/ reproduce the outputs of the
# original scripts. Two modes.
#
#   snapshot   copies every output folder of the pipeline into one baseline folder,
#              with the relative paths kept. Run it ONCE, before the first re-knit
#              from scripts_public/, so the files the original scripts wrote are
#              preserved for comparison.
#
#       Rscript scripts_public/tools/compare_outputs.R snapshot <baseline_dir>
#
#   compare    walks the baseline folder, finds the same relative path under the
#              project root (or under a second folder), compares each pair by file
#              type and writes a report. Run it after the re-knits.
#
#       Rscript scripts_public/tools/compare_outputs.R compare <baseline_dir> [current_dir] [--only <regex>] [--report <file.tsv>]
#
#              current_dir defaults to the project root. --only restricts the
#              comparison to relative paths matching the regex (for one script's
#              outputs, see the table at the end of this header). --report names the
#              TSV, default compare_report_<date>.tsv in the working directory.
#
# How files are compared (audit section 5.5).
#   png                   pixel for pixel (the decoded raster, package png). Without
#                         the png package, by checksum, which also catches a changed
#                         compression date.
#   csv tsv gmt txt       byte for byte (checksum). Lines matching IGNORE_LINE_PATTERNS
#                         (a "Generated:" stamp) are dropped first.
#   xlsx                  every sheet read back with readxl and compared with
#                         all.equal(), because openxlsx embeds a timestamp. Sheets only
#                         in one file are listed.
#   pdf                   rendered page by page with pdftools and compared as rasters
#                         (ggsave, Pillow and Ghostscript all stamp a creation date,
#                         so the bytes never match). Without pdftools the text layer is
#                         not available either and the file is reported as not compared.
#   rds                   identical() first. If that fails, the objects are compared
#                         recursively. Data frames drop the columns in IGNORE_COLUMNS
#                         (Sys.Date() stamps) and are compared with all.equal(). Lists
#                         are compared element by element by name. gseaResult objects
#                         are compared on their @result data frame. Everything else
#                         falls back to all.equal(check.attributes = FALSE).
#   anything else         checksum.
#
# Every file in the baseline that is missing in the current tree is listed as
# MISSING. The cleaned scripts write fewer files than the originals (the cleanup log
# lists which), so MISSING is expected for those and must be checked against that
# list, not treated as a failure. Files only in the current tree are listed as NEW.
#
# Exit status 1 when any DIFFERENT or ERROR row exists, so it can gate a release.
#
# Which script writes where (relative to the project root). Use with --only.
#   01_rnaseq_DE          saved_objects/(results_.*_annotated|gene_annotations|gene_lookup|sample_metadata|dds_.*|count_data_filtered)\.rds
#   02_proteomics_DE      saved_objects/prot_.*\.rds, saved_objects/metadata_proteomics_complete.rds, outputs/csv, outputs/qc
#   03_markers            markers_sources/data/(individual_tables|merged|final)
#   04_gsea               prot_RNA_multiomics_final/saved_objects, saved_objects/260210_GSEA_new3.*
#   05_pathway_metadata   prot_RNA_multiomics_final/pathway_metadata
#   06_validation         saved_objects/(qpcr|rna_prot).*\.rds, results/supp_table_.*\.csv
#   07_rna_map            splicing/rna_map_out, sources/rna_map_rbp.rds, manuscript_figures/fig5_splicing_DNArepair/fig7_rna_map.*
#   08_figures            manuscript_figures/fig[1-5]_.*, manuscript_figures/final_figures/figures_main_v1
#   09_supp_tables        manuscript_figures/supp_tables/output
#   10_compile            manuscript_figures/final_figures/(main_figures_compilated_v2_draft|supp_figures_compilated_v1_draft|main_figures_NBD|supp_figures_NBD|main_figures_NBD_knit)
#
# Base R plus, where installed, png, readxl and pdftools. Nothing is installed by
# this script. config.R is sourced only in snapshot mode, to find the project root.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1 || !args[1] %in% c("snapshot", "compare")) {
  stop("Usage.\n  compare_outputs.R snapshot <baseline_dir>\n",
       "  compare_outputs.R compare <baseline_dir> [current_dir] [--only <regex>] [--report <file.tsv>]",
       call. = FALSE)
}
mode <- args[1]

# ---- settings ----------------------------------------------------------------------

# Output folders of the pipeline, relative to the project root. Folders that do not
# exist are skipped with a message. Single files are allowed.
SNAPSHOT_PATHS <- c(
  "saved_objects",
  "prot_RNA_multiomics_final/saved_objects",
  "prot_RNA_multiomics_final/pathway_metadata",
  "markers_sources/data/individual_tables",
  "markers_sources/data/merged",
  "markers_sources/data/final",
  "results",
  "outputs/csv",
  "outputs/qc",
  "splicing/rna_map_out",
  "sources/rna_map_rbp.rds",
  "manuscript_figures/fig1_model",
  "manuscript_figures/fig2_MSN_synaptic",
  "manuscript_figures/fig3_mitochondrial",
  "manuscript_figures/fig4_neuroinflammation",
  "manuscript_figures/fig5_splicing_DNArepair",
  "manuscript_figures/final_figures",
  "manuscript_figures/supp_tables/output"
)

# Columns dropped from data frames before comparison. Sys.Date() and Sys.time() stamps
# the scripts write by design.
IGNORE_COLUMNS <- c("date_added", "date_modified", "merge_date", "merged_by",
                    "run_date", "built_on", "note", "download_date", "Generated")

# Text lines dropped before a byte comparison.
IGNORE_LINE_PATTERNS <- c("^Generated:", "^# Generated", "^Date:")

# Files larger than this (bytes) are compared by checksum only, whatever their type.
MAX_RENDER_BYTES <- 400 * 1024^2

has_png      <- requireNamespace("png", quietly = TRUE)
has_readxl   <- requireNamespace("readxl", quietly = TRUE)
has_pdftools <- requireNamespace("pdftools", quietly = TRUE)

# ---- snapshot ----------------------------------------------------------------------

if (mode == "snapshot") {
  if (length(args) < 2) stop("snapshot needs <baseline_dir>", call. = FALSE)
  dest <- args[2]

  .config <- c("config.R", "../config.R", "../../config.R", "scripts_public/config.R",
               file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE)[1])), "..", "config.R"))
  .config <- .config[file.exists(.config)][1]
  if (is.na(.config)) stop("config.R not found. Run from the project root or from scripts_public/.", call. = FALSE)
  source(.config)

  dest <- normalizePath(dest, winslash = "/", mustWork = FALSE)
  if (startsWith(dest, normalizePath(BASE_DIR, winslash = "/")) &&
      !grepl("_baseline", dest)) {
    stop("The baseline folder sits inside the project. Name it with '_baseline' in the path, ",
         "or put it outside the project, so it is never mistaken for a pipeline folder.", call. = FALSE)
  }
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)

  n_files <- 0L
  for (rel in SNAPSHOT_PATHS) {
    src <- file.path(BASE_DIR, rel)
    if (!file.exists(src)) {
      message("skipped, not present: ", rel)
      next
    }
    files <- if (dir.exists(src)) {
      list.files(src, recursive = TRUE, full.names = FALSE, all.files = FALSE)
    } else basename(src)
    base_rel <- if (dir.exists(src)) rel else dirname(rel)
    for (f in files) {
      from <- if (dir.exists(src)) file.path(src, f) else src
      to   <- file.path(dest, base_rel, f)
      dir.create(dirname(to), recursive = TRUE, showWarnings = FALSE)
      ok <- file.copy(from, to, overwrite = TRUE, copy.date = TRUE)
      if (!ok) stop("Could not copy ", from, " to ", to, call. = FALSE)
      n_files <- n_files + 1L
    }
    message(sprintf("%-50s %6d files", rel, length(files)))
  }
  writeLines(c(paste("baseline of", BASE_DIR), paste("taken", format(Sys.time())),
               paste("R", R.version.string)),
             file.path(dest, "BASELINE_INFO.txt"))
  message("Snapshot of ", n_files, " files in ", dest)
  quit(status = 0)
}

# ---- compare -----------------------------------------------------------------------

if (length(args) < 2) stop("compare needs <baseline_dir>", call. = FALSE)
baseline <- normalizePath(args[2], winslash = "/", mustWork = TRUE)
rest <- args[-(1:2)]
only_regex <- NULL
report_path <- paste0("compare_report_", format(Sys.Date(), "%Y%m%d"), ".tsv")
current <- NULL
i <- 1L
while (i <= length(rest)) {
  if (rest[i] == "--only") { only_regex <- rest[i + 1L]; i <- i + 2L; next }
  if (rest[i] == "--report") { report_path <- rest[i + 1L]; i <- i + 2L; next }
  if (is.null(current)) { current <- rest[i]; i <- i + 1L; next }
  stop("Unknown argument: ", rest[i], call. = FALSE)
}
if (is.null(current)) {
  # the project root, found as config.R finds it, without sourcing the whole config
  cand <- c(".", "..", Sys.getenv("TGHD_ROOT", unset = ""))
  cand <- cand[nzchar(cand)]
  cand <- cand[dir.exists(file.path(cand, "saved_objects"))]
  if (!length(cand)) stop("current_dir not given and the project root was not found from the working directory. ",
                          "Pass it as the third argument.", call. = FALSE)
  current <- cand[1]
}
current <- normalizePath(current, winslash = "/", mustWork = TRUE)
message("baseline  ", baseline)
message("current   ", current)

# ---- comparison helpers ------------------------------------------------------------

checksum <- function(path) unname(tools::md5sum(path))

ext_of <- function(path) tolower(sub(".*\\.", "", basename(path)))

result_row <- function(rel, type, status, detail = "") {
  data.frame(path = rel, type = type, status = status, detail = detail, stringsAsFactors = FALSE)
}

compare_text <- function(a, b) {
  la <- readLines(a, warn = FALSE); lb <- readLines(b, warn = FALSE)
  for (p in IGNORE_LINE_PATTERNS) { la <- la[!grepl(p, la)]; lb <- lb[!grepl(p, lb)] }
  if (identical(la, lb)) return(list("IDENTICAL", ""))
  n_diff <- sum(la != lb[seq_along(la)], na.rm = TRUE) + abs(length(la) - length(lb))
  first <- which(la != lb[seq_along(la)])[1]
  list("DIFFERENT", sprintf("%d lines differ, baseline %d lines, current %d lines, first at line %s",
                            n_diff, length(la), length(lb), ifelse(is.na(first), "end", first)))
}

compare_png <- function(a, b) {
  if (!has_png) {
    return(if (checksum(a) == checksum(b)) list("IDENTICAL", "checksum, png package not installed")
           else list("DIFFERENT", "checksum, png package not installed, pixels not compared"))
  }
  ra <- png::readPNG(a); rb <- png::readPNG(b)
  if (!identical(dim(ra), dim(rb))) {
    return(list("DIFFERENT", sprintf("size %s vs %s", paste(dim(ra), collapse = "x"), paste(dim(rb), collapse = "x"))))
  }
  if (identical(ra, rb)) return(list("IDENTICAL", "pixels"))
  d <- abs(ra - rb)
  list("DIFFERENT", sprintf("%.3f%% of values differ, max difference %.3f", 100 * mean(d > 0), max(d)))
}

compare_pdf <- function(a, b) {
  if (!has_pdftools) return(list("NOT_COMPARED", "pdftools not installed, PDFs carry a creation date so bytes never match"))
  na <- pdftools::pdf_info(a)$pages; nb <- pdftools::pdf_info(b)$pages
  if (na != nb) return(list("DIFFERENT", sprintf("%d vs %d pages", na, nb)))
  worst <- 0; worst_page <- 0L
  for (p in seq_len(na)) {
    ra <- pdftools::pdf_render_page(a, page = p, dpi = 150)
    rb <- pdftools::pdf_render_page(b, page = p, dpi = 150)
    if (!identical(dim(ra), dim(rb))) return(list("DIFFERENT", sprintf("page %d size differs", p)))
    frac <- mean(ra != rb)
    if (frac > worst) { worst <- frac; worst_page <- p }
  }
  if (worst == 0) return(list("IDENTICAL", sprintf("rendered at 150 dpi, %d page(s)", na)))
  list("DIFFERENT", sprintf("rendered at 150 dpi, %.3f%% of pixels differ on page %d", 100 * worst, worst_page))
}

compare_xlsx <- function(a, b) {
  if (!has_readxl) return(list("NOT_COMPARED", "readxl not installed"))
  sa <- readxl::excel_sheets(a); sb <- readxl::excel_sheets(b)
  notes <- character(0)
  if (length(setdiff(sa, sb))) notes <- c(notes, paste("only in baseline:", paste(setdiff(sa, sb), collapse = ", ")))
  if (length(setdiff(sb, sa))) notes <- c(notes, paste("only in current:", paste(setdiff(sb, sa), collapse = ", ")))
  diff_sheets <- character(0)
  for (s in intersect(sa, sb)) {
    da <- as.data.frame(readxl::read_excel(a, sheet = s, col_types = "text", .name_repair = "minimal"))
    db <- as.data.frame(readxl::read_excel(b, sheet = s, col_types = "text", .name_repair = "minimal"))
    eq <- all.equal(da, db, check.attributes = FALSE)
    if (!isTRUE(eq)) diff_sheets <- c(diff_sheets, sprintf("%s (%s)", s, eq[1]))
  }
  if (length(diff_sheets)) notes <- c(notes, paste("sheets differ:", paste(diff_sheets, collapse = "; ")))
  if (!length(notes)) return(list("IDENTICAL", sprintf("%d sheets, cell values", length(sa))))
  list("DIFFERENT", paste(notes, collapse = " | "))
}

drop_ignored <- function(df) {
  keep <- setdiff(names(df), IGNORE_COLUMNS)
  df[, keep, drop = FALSE]
}

compare_objects <- function(x, y, where = "") {
  # returns character(0) when equal, else one line per difference
  if (identical(x, y)) return(character(0))
  if (isS4(x) && isS4(y) && inherits(x, "gseaResult") && inherits(y, "gseaResult")) {
    return(compare_objects(as.data.frame(x@result), as.data.frame(y@result), paste0(where, "@result")))
  }
  if (is.data.frame(x) && is.data.frame(y)) {
    x <- drop_ignored(x); y <- drop_ignored(y)
    eq <- all.equal(x, y, check.attributes = FALSE)
    if (isTRUE(eq)) return(character(0))
    return(paste0(where, ": ", paste(head(eq, 3), collapse = "; ")))
  }
  if (is.list(x) && is.list(y) && !is.data.frame(x) && !is.data.frame(y)) {
    out <- character(0)
    nx <- names(x); ny <- names(y)
    if (!is.null(nx) && !is.null(ny)) {
      if (length(setdiff(nx, ny))) out <- c(out, paste0(where, ": only in baseline: ", paste(setdiff(nx, ny), collapse = ", ")))
      if (length(setdiff(ny, nx))) out <- c(out, paste0(where, ": only in current: ", paste(setdiff(ny, nx), collapse = ", ")))
      for (n in intersect(nx, ny)) out <- c(out, compare_objects(x[[n]], y[[n]], paste0(where, "$", n)))
    } else {
      if (length(x) != length(y)) return(paste0(where, ": length ", length(x), " vs ", length(y)))
      for (k in seq_along(x)) out <- c(out, compare_objects(x[[k]], y[[k]], paste0(where, "[[", k, "]]")))
    }
    return(out)
  }
  eq <- all.equal(x, y, check.attributes = FALSE)
  if (isTRUE(eq)) return(character(0))
  paste0(where, ": ", paste(head(eq, 3), collapse = "; "))
}

compare_rds <- function(a, b) {
  x <- readRDS(a); y <- readRDS(b)
  if (identical(x, y)) return(list("IDENTICAL", "identical()"))
  diffs <- compare_objects(x, y, "")
  if (!length(diffs)) return(list("IDENTICAL", "all.equal after dropping stamp columns and attributes"))
  list("DIFFERENT", paste(head(diffs, 5), collapse = " | "))
}

compare_pair <- function(rel, a, b) {
  type <- ext_of(a)
  if (file.size(a) > MAX_RENDER_BYTES || file.size(b) > MAX_RENDER_BYTES) {
    same <- checksum(a) == checksum(b)
    return(result_row(rel, type, if (same) "IDENTICAL" else "DIFFERENT", "checksum only, large file"))
  }
  res <- tryCatch({
    switch(type,
      png  = compare_png(a, b),
      pdf  = compare_pdf(a, b),
      xlsx = compare_xlsx(a, b),
      rds  = compare_rds(a, b),
      csv  = , tsv = , gmt = , txt = , md = , json = , tex = compare_text(a, b),
      if (checksum(a) == checksum(b)) list("IDENTICAL", "checksum") else list("DIFFERENT", "checksum")
    )
  }, error = function(e) list("ERROR", conditionMessage(e)))
  result_row(rel, type, res[[1]], res[[2]])
}

# ---- walk ---------------------------------------------------------------------------

base_files <- list.files(baseline, recursive = TRUE, full.names = FALSE)
base_files <- base_files[base_files != "BASELINE_INFO.txt"]
if (!is.null(only_regex)) base_files <- base_files[grepl(only_regex, base_files)]
if (!length(base_files)) stop("No baseline files to compare", call. = FALSE)

rows <- vector("list", length(base_files))
for (k in seq_along(base_files)) {
  rel <- base_files[k]
  a <- file.path(baseline, rel); b <- file.path(current, rel)
  if (!file.exists(b)) {
    rows[[k]] <- result_row(rel, ext_of(a), "MISSING", "not written by the current run")
  } else {
    rows[[k]] <- compare_pair(rel, a, b)
  }
  if (k %% 50 == 0) message(k, " of ", length(base_files), " compared")
}
report <- do.call(rbind, rows)

# files only in the current tree, within the snapshot folders that exist in the baseline
base_dirs <- unique(dirname(base_files))
new_files <- character(0)
for (d in base_dirs) {
  cur_dir <- file.path(current, d)
  if (!dir.exists(cur_dir)) next
  cur <- list.files(cur_dir, full.names = FALSE)
  cur <- cur[!dir.exists(file.path(cur_dir, cur))]
  cur_rel <- if (d == ".") cur else file.path(d, cur)
  new_files <- c(new_files, setdiff(cur_rel, base_files))
}
if (!is.null(only_regex)) new_files <- new_files[grepl(only_regex, new_files)]
if (length(new_files)) {
  report <- rbind(report, do.call(rbind, lapply(new_files, function(f)
    result_row(f, ext_of(f), "NEW", "not in the baseline"))))
}

report <- report[order(factor(report$status, levels = c("ERROR", "DIFFERENT", "NOT_COMPARED", "MISSING", "NEW", "IDENTICAL")),
                       report$path), ]
utils::write.table(report, report_path, sep = "\t", quote = FALSE, row.names = FALSE)

cat("\n")
print(table(report$status))
cat("\n")
for (st in c("ERROR", "DIFFERENT", "NOT_COMPARED", "MISSING", "NEW")) {
  sub <- report[report$status == st, ]
  if (!nrow(sub)) next
  cat(st, " (", nrow(sub), ")\n", sep = "")
  for (r in seq_len(nrow(sub))) cat("  ", sub$path[r], if (nzchar(sub$detail[r])) paste0("  [", sub$detail[r], "]") else "", "\n", sep = "")
  cat("\n")
}
cat("Report written to ", report_path, "\n", sep = "")

if (any(report$status %in% c("DIFFERENT", "ERROR"))) quit(status = 1)
quit(status = 0)
