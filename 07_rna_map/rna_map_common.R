## ---------------------------------------------------------------------------
## rna_map_common.R
##
## Shared helpers and path constants for the positional RNA-map pipeline
## (rna_map.R, run_all.R, rna_map_families.R, rna_map_intronic.R,
## rna_map_figures.R). Source config.R first, then this file. It defines no
## analysis parameters, only the pieces every script in the folder needs.
## ---------------------------------------------------------------------------

if (!exists("BASE_DIR")) stop("Source config.R before this helper.")

## ---------------------------------------------------------------- paths -----
## The pipeline folder itself, and where its runs write.
RNA_MAP_DIR         <- file.path(BASE_DIR, "scripts_public", "07_rna_map")
RNA_MAP_CONFIG_DIR  <- file.path(RNA_MAP_DIR, "configs")
RNA_MAP_MAIN_SCRIPT <- file.path(RNA_MAP_DIR, "rna_map.R")
SPLICING_DIR        <- file.path(BASE_DIR, "splicing")
## The 8-year run folder. The family tables and the intronic test table are
## written here, the other comparisons write into sibling folders named in
## their configs.
RNA_MAP_OUT_DIR     <- file.path(SPLICING_DIR, "rna_map_out")

## External inputs under sources/. None of them is produced by any script in the
## project; the README lists where each comes from.
RMATS_RDS   <- file.path(SOURCES_DIR, "all_rmats_results.rds")
GENOME_FA   <- file.path(SOURCES_DIR, "Sus_scrofa.Sscrofa11.1.dna.toplevel.fa")
ATTRACT_DB  <- file.path(SOURCES_DIR, "ATtRACT_db.txt")
MEME_FILE   <- file.path(SOURCES_DIR, "motifs.meme")
GENE_LUT    <- file.path(SOURCES_DIR, "ensembl_gene_id_to_name.tsv")
## CisBP-RNA per-species archive for Sus scrofa, unzipped. Downloaded
## 2026-09-16. The archive unpacks into a folder named after the download time;
## rename that folder to this undated name.
CISBP_DIR   <- file.path(SOURCES_DIR, "cisbp_rna_sus_scrofa")

## The single result object of the analysis, written by rna_map_intronic.R and
## read by rna_map_figures.R and the supplementary tables script.
RNA_MAP_BUNDLE <- file.path(SOURCES_DIR, "rna_map_rbp.rds")

## A relative path in a config resolves against the project root.
.is_abs  <- function(p) grepl("^(/|~|[A-Za-z]:[/\\\\])", p)
.resolve <- function(p) {
  if (!is.character(p) || !nzchar(p) || .is_abs(p)) return(p)
  file.path(BASE_DIR, p)
}

## -------------------------------------------------------------- logging -----
msg <- function(...) cat(sprintf(...), "\n", sep = "")
stopifnot_msg <- function(ok, m) if (!isTRUE(ok)) stop(m, call. = FALSE)

## ---------------------------------------------------- the matrix readers -----
## MEME format: every "MOTIF <name>" block, its letter-probability matrix read
## as rows of four numbers until the first line that is not one.
read_meme <- function(path) {
  ln <- readLines(path, warn = FALSE); out <- list(); i <- 1
  while (i <= length(ln)) {
    if (grepl("^MOTIF\\s", ln[i])) {
      nm <- sub("^MOTIF\\s+(\\S+).*$", "\\1", ln[i]); j <- i + 1
      while (j <= length(ln) && !grepl("letter-probability matrix", ln[j])) j <- j + 1
      rows <- list(); j <- j + 1
      while (j <= length(ln)) {
        v <- suppressWarnings(as.numeric(strsplit(trimws(ln[j]), "\\s+")[[1]]))
        if (length(v) == 4 && !any(is.na(v))) { rows[[length(rows)+1]] <- v; j <- j + 1 } else break
      }
      if (length(rows)) out[[nm]] <- do.call(rbind, rows)
      i <- j
    } else i <- i + 1
  }
  out
}

## CisBP ships one plain-text matrix per motif: a Pos column then A C G U
## probabilities. An empty or truncated file means the motif has no matrix in
## this release. The caller counts those, so they are never dropped in silence.
read_cisbp_pwm <- function(path) {
  if (!file.exists(path)) return(NULL)
  ln <- readLines(path, warn = FALSE)
  ln <- ln[nzchar(trimws(ln))]
  if (length(ln) < 2) return(NULL)
  hdr <- trimws(strsplit(ln[1], "\t")[[1]])
  j   <- match(c("A", "C", "G", "U"), hdr)
  if (anyNA(j)) j <- match(c("A", "C", "G", "T"), hdr)
  if (anyNA(j)) return(NULL)
  rows <- lapply(ln[-1], function(l) {
    v <- suppressWarnings(as.numeric(strsplit(l, "\t")[[1]]))
    if (length(v) < max(j) || anyNA(v[j])) NULL else v[j]
  })
  rows <- rows[!vapply(rows, is.null, TRUE)]
  if (!length(rows)) return(NULL)
  m <- do.call(rbind, rows)
  colnames(m) <- c("A", "C", "G", "T")          # U is T on the DNA we scan
  m
}

## ---------------------------------------------------------- motif maths -----
## Consensus: the most probable base at each position of an L x 4 matrix.
motif_consensus <- function(m) paste(c("A", "C", "G", "T")[apply(m, 1, which.max)], collapse = "")

## Low complexity: at most max_bases distinct bases in the consensus, or one
## base at max_share or more of the positions. Both are met by a poly-U or
## poly-A word. The same rule is used by the dominance override in rna_map.R,
## which selects the matrix, and by rna_map_families.R, which flags the row in
## the figure, so the flag always matches the rule that picked the matrix.
motif_lowcx <- function(cons, max_bases = 2L, max_share = 0.75) {
  ch <- strsplit(cons, "", fixed = TRUE)[[1]]
  if (!length(ch)) return(TRUE)
  tb <- table(ch)
  length(tb) <= max_bases || max(tb) / length(ch) >= max_share
}
