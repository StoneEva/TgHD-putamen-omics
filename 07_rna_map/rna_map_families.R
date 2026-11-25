## ---------------------------------------------------------------------------
## rna_map_families.R -- group the tested motifs into families of near-identical
## position weight matrices, so the figure can show a motif family rather than
## implying that each significant row is an independent protein.
##
## WHY THIS EXISTS
##   The RNA map tests MOTIFS but the figure labels rows with PROTEIN names, and
##   those are not the same thing. Three problems follow:
##
##     1. one matrix annotated to several proteins       (label reads "A/B/C")
##     2. two matrices giving byte-identical counts      (shared letter)
##     3. two matrices with the SAME motif and different counts, one of which
##        falls above the row cutoff and disappears from the figure
##
##   Case 3 is why RBFOX1 was absent from the 8-year panel before families were
##   used. ATtRACT holds RBFOX2 as TGCATG and RBFOX1 as TGCATGC. The two
##   matrices correlate at r = 0.970, so they are one motif, and showing only
##   the stronger of them reads as a result about RBFOX2 specifically.
##
##   A fourth problem this file makes visible rather than fixes: a motif of four
##   to six low-complexity bases cannot identify any protein at all. Seven of
##   the eleven ATtRACT hits at 8 years have such a consensus.
##
## WHAT IT DOES
##   For every matrix that the RNA map actually tested, in each database:
##     * the consensus (most probable base per position)
##     * a low-complexity flag
##     * pairwise similarity to every other tested matrix of that database
##     * single-linkage families at similarity >= cfg$r_cut
##
##   Similarity is the Pearson correlation of the two matrices over their best
##   ungapped alignment, which is how Tomtom and the CisBP similarity tables do
##   it. Every offset is tried and the best kept, with a minimum overlap so a
##   two-position corner match cannot join two families.
##
## WHY IT IS A SEPARATE SCRIPT
##   It reads only the motif databases and the finished summary tables, so it
##   needs neither the genome nor Biostrings and runs in a few seconds. Folding
##   it into rna_map.R would make every one of the eight runs redo the same
##   clustering, and would force a full re-run of a finished analysis.
##
## Usage, from the project root:  Rscript scripts_public/07_rna_map/rna_map_families.R
## run_all.R runs it after the eight scans.
##
## Writes, into cfg$outdir:
##   rna_map_families_attract.tsv        one row per tested matrix
##   rna_map_families_cisbp.tsv
##   rna_map_family_pairs_attract.tsv    every pair above cfg$r_report
##   rna_map_family_pairs_cisbp.tsv
## ---------------------------------------------------------------------------

## Shared configuration. Finds the project root and defines every folder.
.config <- c("config.R", "../config.R", "../../config.R", "scripts_public/config.R")
.config <- .config[file.exists(.config)][1]
if (is.na(.config)) stop("config.R not found. Run from the project root or from scripts_public/.")
source(.config)

source(file.path(BASE_DIR, "scripts_public", "07_rna_map", "rna_map_common.R"))

cfg <- list(
  meme       = MEME_FILE,
  cisbp_dir  = CISBP_DIR,

  ## Where the family tables are written. The intronic script reads them from
  ## here, so this must be the 8-year folder.
  outdir     = RNA_MAP_OUT_DIR,
  ## Every folder whose summary tables are scanned for tested matrices. Found
  ## by pattern, so a new comparison folder is picked up without editing this.
  out_parent = SPLICING_DIR,
  out_glob   = "^rna_map_out",

  ## Which matrices were tested is read from the finished summary tables, and
  ## from ALL of them for that database, not one. A matrix that matched nothing
  ## anywhere in one comparison leaves no rows in that run's table, so the
  ## union is what guarantees every matrix any run tested gets a family.

  ## The analysis script. Every summary table must be newer than it, the same
  ## staleness test run_all.R applies.
  main_script = RNA_MAP_MAIN_SCRIPT,

  ## Single-linkage cut. 0.85 is the value CisBP uses for its own motif
  ## similarity tables. The pairs file lists everything above r_report so the
  ## cut can be checked rather than taken on trust.
  r_cut      = 0.85,
  r_report   = 0.75,

  ## A pair is only compared where the alignment overlaps by at least this many
  ## positions AND this fraction of the shorter matrix. Without the fraction a
  ## 5-mer would join a 12-mer on a 5-position corner.
  min_overlap     = 5L,
  min_overlap_frac = 0.6,

  ## Low complexity: at most this many distinct bases in the consensus, or one
  ## base at this share or more. Both are met by a poly-U or poly-A word. The
  ## defaults of motif_lowcx() in rna_map_common.R, which the dominance
  ## override in rna_map.R uses, are the same two values.
  lowcx_bases = 2L,
  lowcx_share = 0.75
)

options(width = 200)

## --------------------------------------------------------------- paths -----
MAIN_SCRIPT <- cfg$main_script

stopifnot_msg(dir.exists(cfg$outdir), sprintf(
  "output folder not found: %s\n  Run the RNA map first; this script reads its summary tables.",
  cfg$outdir))

## Every comparison writes into its own folder (rna_map_out, rna_map_out_4yo,
## rna_map_out_tg_aging, rna_map_out_wt_aging). All of them are scanned: the
## intronic script requires a family for every matrix any run tested, and the
## sets differ between runs because a matrix that matched nothing in one
## comparison leaves no rows in that run's table at all.
.norm <- function(p) normalizePath(p, winslash = "/", mustWork = FALSE)
OUT_DIRS <- list.dirs(cfg$out_parent, recursive = FALSE, full.names = TRUE)
OUT_DIRS <- OUT_DIRS[grepl(cfg$out_glob, basename(OUT_DIRS))]
OUT_DIRS <- unique(.norm(c(cfg$outdir, OUT_DIRS)))
stopifnot_msg(length(OUT_DIRS) > 0L, sprintf(
  "no rna_map output folders found under %s", cfg$out_parent))

## The matrix readers read_meme() and read_cisbp_pwm() come from
## rna_map_common.R, the same functions rna_map.R scans with. The row-sum
## assertion further down still checks that every matrix read here is a
## probability matrix.

## --------------------------------------------------------------- motif maths -
## Displayed as RNA, because these are RNA-binding motifs. The scan itself runs
## on the genomic DNA, where U is T.
as_rna <- function(s) chartr("T", "U", s)

## Pearson of two numeric vectors. Written out rather than calling stats::cor
## because this runs about 200,000 times and cor()'s argument handling
## dominates the cost. A flat vector has no correlation with anything, so it
## returns 0 rather than NA and can never join a family.
.pearson <- function(a, b) {
  n <- length(a)
  sa <- sum(a); sb <- sum(b)
  num <- sum(a * b) - sa * sb / n
  da  <- sum(a * a) - sa * sa / n
  db  <- sum(b * b) - sb * sb / n
  if (da <= 0 || db <= 0) 0 else num / sqrt(da * db)
}

## Pearson over the best ungapped alignment. Takes the TRANSPOSED matrices (4 x
## L), so a column is one position and a slice of columns flattens to the
## aligned overlap in one step. Returns -1 when no offset clears the overlap
## requirement, so such a pair can never be joined.
motif_similarity <- function(t1, t2) {
  n1 <- ncol(t1); n2 <- ncol(t2)
  need <- max(cfg$min_overlap, cfg$min_overlap_frac * min(n1, n2))
  best <- -1
  for (off in -(n2 - 1L):(n1 - 1L)) {
    s1 <- max(0L, off); s2 <- max(0L, -off)
    ov <- min(n1 - s1, n2 - s2)
    if (ov < need) next
    r <- .pearson(t1[, (s1 + 1L):(s1 + ov)], t2[, (s2 + 1L):(s2 + ov)])
    if (r > best) best <- r
  }
  best
}

## ------------------------------------------------------------- the clustering
## Single linkage by union-find. Single linkage is the permissive choice and it
## is the right one here: the question the figure has to answer is "could this
## row be the same motif as that one", so a chain of near-identical matrices
## should end up in one family. It is also why the low-complexity flag is
## needed: a poly-U family chains together eighteen matrices that are not one
## protein's binding site but one kind of sequence.
uf_family <- function(mats, r_cut, r_report) {
  ids <- names(mats)
  n   <- length(ids)
  tm  <- lapply(mats, t)                 # 4 x L, one column per position
  par <- seq_len(n); names(par) <- NULL
  find <- function(x) { while (par[x] != x) { par[x] <<- par[par[x]]; x <- par[x] }; x }
  pairs <- list()
  for (a in seq_len(n - 1L)) for (b in (a + 1L):n) {
    r <- motif_similarity(tm[[a]], tm[[b]])
    if (r >= r_report)
      pairs[[length(pairs) + 1L]] <- data.frame(
        matrix_a = ids[a], matrix_b = ids[b], r = round(r, 5),
        joined = r >= r_cut, stringsAsFactors = FALSE)
    if (r >= r_cut) {
      ra <- find(a); rb <- find(b)
      if (ra != rb) par[ra] <- rb
    }
  }
  root <- vapply(seq_len(n), find, 0L)
  list(root = stats::setNames(root, ids),
       pairs = if (length(pairs)) do.call(rbind, pairs) else
         data.frame(matrix_a = character(0), matrix_b = character(0),
                    r = numeric(0), joined = logical(0)))
}

## ------------------------------------------- which summary tables belong here -
## Every file in the output folder is classified by the exact tail of its name
## after "_SE". A tail this function does not recognise is REPORTED, never
## quietly ignored, because that is how a whole run would drop out of the
## clustering without anyone noticing.
summary_files <- function(db_label) {
  all <- list.files(OUT_DIRS, pattern = "^rna_map_summary_.*\\.tsv$",
                    full.names = TRUE)
  tail <- sub("^rna_map_summary_.*_SE", "", sub("\\.tsv$", "", basename(all)))

  known_attract <- tail == ""
  known_cisbp   <- tail == "_cisbp"
  odd <- all[!known_attract & !known_cisbp]
  if (length(odd))
    msg("  ! %d summary files have an unrecognised name and were NOT used: %s",
        length(odd), paste(basename(odd), collapse = ", "))
  f <- if (identical(db_label, "attract")) all[known_attract] else all[known_cisbp]
  stopifnot_msg(length(f) > 0L, sprintf(
    "no %s summary tables under %s\n  Run scripts_public/07_rna_map/run_all.R first.",
    db_label, paste(OUT_DIRS, collapse = ", ")))

  ## Every table must be newer than rna_map.R, the same test run_all.R uses.
  ## Without it a comparison whose output predates the last change to the motif
  ## selection would be clustered along with the current ones, and the family
  ## sizes would come out of two different analyses. The only visible sign of
  ## that, when it happened, was PPIE carrying two matrices instead of one.
  stopifnot_msg(file.exists(MAIN_SCRIPT), sprintf(
    "%s not found, so the age of the summary tables cannot be checked", MAIN_SCRIPT))
  old <- f[file.mtime(f) <= file.mtime(MAIN_SCRIPT)]
  stopifnot_msg(!length(old), sprintf(
    "%d %s summary tables are older than %s:\n%s\n\n  Re-run scripts_public/07_rna_map/run_all.R. It skips whatever is already current.",
    length(old), db_label, basename(MAIN_SCRIPT),
    paste(sprintf("    %-56s %s", basename(old),
                  format(file.mtime(old), "%Y-%m-%d %H:%M")), collapse = "\n")))
  f
}

## ------------------------------------------------------------------ one db ---
family_table <- function(db_label, load_matrix) {
  msg("\n== %s ==", db_label)
  files <- summary_files(db_label)
  got <- lapply(files, function(f) {
    s <- utils::read.delim(f, stringsAsFactors = FALSE, quote = "",
                           comment.char = "")
    stopifnot_msg(all(c("matrix_id", "rbp") %in% names(s)), sprintf(
      "%s has no matrix_id/rbp columns. It was written by an older version of rna_map.R and must be re-run.",
      basename(f)))
    u <- unique(data.frame(matrix_id = as.character(s$matrix_id),
                           rbp = trimws(s$rbp), stringsAsFactors = FALSE))
    msg("  %-58s %4d matrices", basename(f), nrow(u))
    u
  })
  tested <- unique(do.call(rbind, got))
  tested <- tested[order(tested$matrix_id), ]
  msg("  union over %d summary tables: %d matrices", length(files), nrow(tested))
  ## one matrix must carry one rbp label, or the join in the intronic script is
  ## no longer one to one
  dup <- tested$matrix_id[duplicated(tested$matrix_id)]
  stopifnot_msg(!length(dup), sprintf(
    "%d matrices carry more than one rbp label across the runs, e.g. %s.",
    length(unique(dup)), dup[1]))

  mats <- list(); gone <- character()
  for (m in tested$matrix_id) {
    p <- load_matrix(m)
    if (is.null(p) || !nrow(p)) gone <- c(gone, m) else mats[[m]] <- p
  }
  ## A tested matrix with no matrix file would mean this script and the
  ## analysis disagree about what was scanned, which is exactly the silent
  ## mismatch the whole file exists to prevent.
  stopifnot_msg(!length(gone), sprintf(
    "%d matrices were tested but have no usable matrix here: %s\n  The matrix files under sources/ do not match the ones rna_map.R scanned.",
    length(gone), paste(utils::head(gone, 10), collapse = ", ")))

  ## The summary tables do not record the motif width, so the reader cannot be
  ## checked against them directly. Instead every matrix must BE a probability
  ## matrix: each position sums to 1. That catches the realistic way a reader
  ## drifts, which is picking up the wrong columns or reading counts as
  ## probabilities. It is not a formality; the CisBP files carry a leading Pos
  ## column and the archives mix A C G U with A C G T headers.
  ## Tolerance 0.02, not 1e-3: three ATtRACT matrices carry a 0.01 pseudocount
  ## floor that leaves their positions summing to 1.01. Picking up the wrong
  ## columns would be off by far more than that.
  rs  <- vapply(mats, function(m) max(abs(rowSums(m) - 1)), 0)
  bad <- which(rs > 0.02)
  stopifnot_msg(!length(bad), sprintf(
    "%d matrices do not sum to 1 per position, e.g. %s (off by %.3g).\n  The matrix reader is not reading probabilities.",
    length(bad), names(mats)[bad[1]], rs[bad[1]]))
  msg("  every matrix is a probability matrix (worst position sums to %.4f)",
      1 + max(rs))

  cl <- uf_family(mats, cfg$r_cut, cfg$r_report)

  out <- tested
  out$n_pos      <- vapply(mats[out$matrix_id], nrow, 0L)
  out$consensus  <- vapply(mats[out$matrix_id], motif_consensus, "")
  out$motif      <- as_rna(out$consensus)
  out$low_complexity <- vapply(out$consensus,
                               function(cc) motif_lowcx(cc, cfg$lowcx_bases, cfg$lowcx_share),
                               TRUE, USE.NAMES = FALSE)
  out$.root      <- unname(cl$root[out$matrix_id])

  ## Stable family ids: biggest family first, ties by the smallest matrix id in
  ## the family, so the same input always gives the same F-number.
  sz  <- table(out$.root)
  ord <- data.frame(root = names(sz), size = as.integer(sz),
                    first = vapply(names(sz), function(r)
                      min(out$matrix_id[out$.root == as.integer(r)]), ""),
                    stringsAsFactors = FALSE)
  ord <- ord[order(-ord$size, ord$first), ]
  ord$family <- sprintf("F%02d", seq_len(nrow(ord)))
  out$family      <- ord$family[match(as.character(out$.root), ord$root)]
  out$family_size <- ord$size[match(as.character(out$.root), ord$root)]

  ## Family representative: the LONGEST matrix, ties by matrix id. Chosen
  ## without looking at any p-value, so the family label does not depend on the
  ## result it is used to describe.
  rep_of <- vapply(split(out$matrix_id, out$family), function(ids) {
    sub <- out[match(ids, out$matrix_id), ]
    sub$matrix_id[order(-sub$n_pos, sub$matrix_id)][1]
  }, "")
  out$family_rep    <- unname(rep_of[out$family])
  out$family_motif  <- out$motif[match(out$family_rep, out$matrix_id)]
  ## whether EVERY member of the family is low complexity, which is the case
  ## where the family names a kind of sequence and not a protein
  allc <- vapply(split(out$low_complexity, out$family), all, TRUE)
  out$family_low_complexity <- unname(allc[out$family])

  out$.root <- NULL
  out <- out[order(out$family, -out$n_pos, out$matrix_id), ]

  msg("  families at r >= %.2f: %d   (largest %d matrices, %d singletons)",
      cfg$r_cut, nrow(ord), max(ord$size), sum(ord$size == 1L))
  msg("  low-complexity consensus: %d of %d matrices, %d of %d families entirely so",
      sum(out$low_complexity), nrow(out), sum(allc), length(allc))
  msg("  pairs listed above r = %.2f: %d, of which %d joined",
      cfg$r_report, nrow(cl$pairs), sum(cl$pairs$joined))
  ## the strongest pair NOT joined, which is what justifies the cut
  nj <- cl$pairs[!cl$pairs$joined, ]
  if (nrow(nj)) {
    nj <- nj[order(-nj$r), ][1, ]
    msg("  highest similarity left unjoined: r = %.5f  (%s vs %s)",
        nj$r, nj$matrix_a, nj$matrix_b)
  }

  fam_file  <- file.path(cfg$outdir, sprintf("rna_map_families_%s.tsv", db_label))
  pair_file <- file.path(cfg$outdir, sprintf("rna_map_family_pairs_%s.tsv", db_label))
  utils::write.table(out, fam_file, sep = "\t", quote = FALSE, row.names = FALSE)
  utils::write.table(cl$pairs[order(-cl$pairs$r), ], pair_file, sep = "\t",
                     quote = FALSE, row.names = FALSE)
  msg("  wrote %s and %s", basename(fam_file), basename(pair_file))
  out
}

## -------------------------------------------------------------------- run ----
msg("rna_map_families.R")
msg("  project root : %s", BASE_DIR)
msg("  writes into  : %s", cfg$outdir)
msg("  scans        : %s", paste(basename(OUT_DIRS), collapse = ", "))

RNA_MAP_FAMILIES <- list()

stopifnot_msg(file.exists(cfg$meme), sprintf("MEME file not found: %s", cfg$meme))
.meme <- read_meme(cfg$meme)
msg("  matrices in the MEME file: %d", length(.meme))
RNA_MAP_FAMILIES$attract <- family_table(
  "attract", function(m) .meme[[m]])

.cisbp_pwm_dir <- file.path(cfg$cisbp_dir, "pwms_all_motifs")
stopifnot_msg(dir.exists(.cisbp_pwm_dir),
              sprintf("CisBP matrix folder not found: %s", .cisbp_pwm_dir))
RNA_MAP_FAMILIES$cisbp <- family_table(
  "cisbp",
  function(m) read_cisbp_pwm(file.path(.cisbp_pwm_dir, paste0(m, ".txt"))))
