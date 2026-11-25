## ---------------------------------------------------------------------------
## rna_map.R -- rMAPS-style positional RBP motif map, run locally.
##
## Reproduces the published RNA-map design (Park 2016 NAR; Hwang 2020 NAR;
## Yee 2019 RNA) instead of a single merged window:
##
##   * four junction-anchored windows, 50 bp exonic + 250 bp intronic each
##   * sequence fetched strand-aware, so minus-strand genes are not scanned
##     as their reverse complement
##   * motif threshold set from an explicit p-value, not a bare number whose
##     meaning depends on a default argument
##   * one matrix per RBP, chosen by the rules set out in full under
##     "MOTIF SELECTION, IN PLAIN LANGUAGE" further down this file. That block,
##     not this summary, is the statement of the rule.
##   * background restricted to genuinely alternative exons (rMAPS criterion)
##   * inclusion-up and inclusion-down events tested separately
##   * exact hypergeometric (Fisher) test per sliding window, on whether an
##     event carries the motif there, so no approximation to break on sparse data
##
## Dependencies: Biostrings, GenomicRanges, Rsamtools, matrixStats.
## No universalmotif: scanning uses Biostrings::matchPWM with an absolute
## score threshold, so the threshold semantics are explicit.
##
## Usage, from the project root (the folder that holds sources/ and splicing/):
##   Rscript scripts_public/07_rna_map/rna_map.R scripts_public/07_rna_map/configs/8yo.R
## run_all.R runs it once per config. Writes, into the config's outdir:
##   rna_map_positions_<comparison>_SE<tag>.tsv   the 1 bp profile (panel A)
##   rna_map_summary_<comparison>_SE<tag>.tsv     the inference grid
##   rna_map_<comparison>_SE<tag>.pdf             diagnostic plots
##   rna_map_<comparison>_SE<tag>.rds             config, motifs and grid
## Nothing in the manuscript reads these directly: rna_map_intronic.R derives
## the reported tests from the summary tables and rna_map_figures.R draws the
## panels from its bundle and the positions tables.
## ---------------------------------------------------------------------------

## Shared configuration. Finds the project root and defines every folder.
.config <- c("config.R", "../config.R", "../../config.R", "scripts_public/config.R")
.config <- .config[file.exists(.config)][1]
if (is.na(.config)) stop("config.R not found. Run from the project root or from scripts_public/.")
source(.config)

suppressPackageStartupMessages({
  library(Biostrings); library(GenomicRanges)
  library(Rsamtools);  library(matrixStats)
})
source(file.path(BASE_DIR, "scripts_public", "07_rna_map", "rna_map_common.R"))

## ---------------------------------------------------------------- config ----
cfg <- list(
  rds          = RMATS_RDS,
  genome       = GENOME_FA,
  attract      = ATTRACT_DB,
  meme         = MEME_FILE,
  outdir       = "splicing/rna_map_out",

  comparison   = "wt8yo_vs_tg8yo",
  file_type    = "MATS.JC",
  event_type   = "SE",

  ## Confirmed from all_splicing_files/wt8yo_vs_tg8yo_b1.txt and _b2.txt:
  ## --b1 = 8yo_wt_1..3.bam, --b2 = 8yo_tg_1..3.bam. rMATS defines
  ## IncLevelDifference as IncLevel1 - IncLevel2, so a POSITIVE value means
  ## higher inclusion in WT, i.e. the exon is more often skipped in TgHD.
  group1       = "WT 8y",
  group2       = "TgHD 8y",

  exon_len     = 50,     # bp of exon in each window   (rMAPS default)
  intron_len   = 250,    # bp of intron in each window (rMAPS default)
  win          = 50,     # sliding window              (rMAPS default)
  step         = 1,      # sliding step                (rMAPS default)

  fdr_cut      = 0.05,
  dpsi_cut     = 0.10,
  bg_psi_lo    = 0.15,   # rMAPS: background must be genuinely alternative
  bg_psi_hi    = 0.85,
  bg_max       = 4000,   # cap on background events (NA = use all)
  min_events   = 10,     # a test needs at least this many events carrying the motif

  ## rMATS lists the same target exon more than once when it pairs it with
  ## different flanking exons. Where two events give the SAME window
  ## coordinates the same sequence is scanned twice and counted twice. The rate
  ## is not even between the groups: per window it runs 4 to 9% in the two
  ## changed groups against 14 to 20% in the background, so the background
  ## percentage is the one most affected and the effective background size is
  ## smaller than the number of events suggests. TRUE keeps the first event at
  ## each distinct window coordinate, separately per window, so an event that
  ## duplicates at W2 and W3 still contributes its own W1 and W4.
  dedupe_windows = TRUE,

  ## Which motif database to scan with. "attract" scans the human ATtRACT
  ## matrices, "cisbp" reads an unzipped CisBP-RNA per-species archive instead;
  ## run the same comparison both ways and the result either survives the
  ## change of database or it does not.
  motif_source     = "attract",   # "attract" or "cisbp"
  cisbp_dir        = CISBP_DIR,
  cisbp_allow_jple = TRUE,        # FALSE keeps only experimentally derived motifs
  ## 40% of the pig entries in CisBP carry no gene symbol, only an ENSSSCG
  ## identifier, which is the Sscrofa annotation gap showing up directly. This
  ## lookup recovers the symbol where Ensembl has one. It matters: without it
  ## pig PTBP1 stays ENSSSCG00000013421 and cannot be matched against the
  ## ATtRACT run or against any gene-symbol list. Required for a CisBP run.
  gene_lut         = GENE_LUT,

  ## How the genome is read. "faidx" is a plain-R reader over the .fai index
  ## and is the route every manuscript run used. "index" reads through
  ## Rsamtools (htslib), which on some machines fails on records late in a
  ## large FASTA or takes the whole R process down with exit status 5 before
  ## any message can be printed. "memory" loads the FASTA into RAM and needs
  ## several GB. "auto" tries index, then faidx.
  genome_mode  = "faidx", # "faidx", "auto", "index" or "memory"
  motif_pvalue = 1e-4,   # per-position threshold, FIMO's convention
  gc           = 0.456,  # measured GC of these windows; sets the background model
  seed         = 42
)
options(width = 200)

## Where the config comes from, in order:
##   1. the command line          Rscript rna_map.R myconfig.R
##   2. a `cfg_file` variable      cfg_file <- "myconfig.R"; source("rna_map.R")
##   3. $RNA_MAP_CONFIG
## commandArgs() is empty when you source() the file in RStudio, which is why
## option 2 exists. Remove cfg_file from the session before sourcing again
## without it, or the old config is picked up.
.args <- commandArgs(trailingOnly = TRUE)
.cfg_path <- ""
if (length(.args) >= 1 && nzchar(.args[1])) {
  .cfg_path <- .args[1]
} else if (exists("cfg_file", envir = globalenv())) {
  v <- get("cfg_file", envir = globalenv())
  if (is.character(v) && length(v) == 1 && nzchar(v)) .cfg_path <- v
}
if (!nzchar(.cfg_path)) .cfg_path <- Sys.getenv("RNA_MAP_CONFIG", "")
if (nzchar(.cfg_path)) {
  stopifnot_msg(file.exists(.cfg_path),
    sprintf("config file not found: %s\n  working directory is: %s", .cfg_path, getwd()))
  local({ user <- new.env(); sys.source(.cfg_path, envir = user)
          if (!is.null(user$cfg)) cfg[names(user$cfg)] <<- user$cfg })
  msg("config: %s", .cfg_path)
}

## A relative path in the config resolves against the project root (BASE_DIR
## from config.R), so it does not matter where the script is run from.
for (k in c("rds", "genome", "attract", "meme")) cfg[[k]] <- .resolve(cfg[[k]])
cfg$outdir <- .resolve(cfg$outdir)

## The ATtRACT table and the MEME file are only needed for motif_source =
## "attract"; the CisBP directory and the gene lookup only for "cisbp". Check
## whichever applies, so a run is never started with a missing input and never
## blocked by a file it will not read.
.need <- c(rds = cfg$rds, genome = cfg$genome)
if (identical(cfg$motif_source, "cisbp")) {
  cfg$cisbp_dir <- .resolve(cfg$cisbp_dir)
  cfg$gene_lut  <- .resolve(if (is.null(cfg$gene_lut)) "" else cfg$gene_lut)
  .need <- c(.need, cisbp = file.path(cfg$cisbp_dir, "RBP_Information.txt"),
             gene_lut = cfg$gene_lut)
} else {
  .need <- c(.need, attract = cfg$attract, meme = cfg$meme)
}
.gone <- .need[!file.exists(.need)]
if (length(.gone)) {
  stop("cannot find these input files:\n",
       paste(sprintf("  %-8s %s", names(.gone), .gone), collapse = "\n"),
       "\n\n  working directory : ", getwd(),
       "\n  project root      : ", BASE_DIR,
       "\n\nThese are external inputs under sources/ (see the README). Put them there,",
       "\nor pass a config file naming other paths:",
       "\n      Rscript scripts_public/07_rna_map/rna_map.R myconfig.R\n",
       call. = FALSE)
}

set.seed(cfg$seed)
## Outputs carry the motif source in the file name, so the two runs sit side by
## side and can be compared rather than one silently replacing the other.
## ATtRACT keeps the plain names.
OUT_TAG <- if (identical(cfg$motif_source, "cisbp")) "_cisbp" else ""
dir.create(cfg$outdir, showWarnings = FALSE, recursive = TRUE)

WIN_LEN  <- cfg$exon_len + cfg$intron_len
N_POS    <- WIN_LEN - cfg$win + 1
## layout of each window after strand-aware retrieval (5' -> 3')
WINDOWS  <- c(W1 = "upstream exon 5'SS",
              W2 = "target exon 3'SS",
              W3 = "target exon 5'SS",
              W4 = "downstream exon 3'SS")
EXON_FIRST <- c(W1 = TRUE, W2 = FALSE, W3 = TRUE, W4 = FALSE)

## ------------------------------------------------------------- 1. events ----
rm_all <- readRDS(cfg$rds)
stopifnot_msg(all(c("FileType","Comparison","EventType","FDR","IncLevelDifference")
                  %in% names(rm_all)), "rMATS object is missing expected columns")

ev <- rm_all[rm_all$FileType == cfg$file_type &
             rm_all$Comparison == cfg$comparison &
             rm_all$EventType  == cfg$event_type, ]
stopifnot_msg(nrow(ev) > 0, sprintf("no events for %s / %s / %s",
              cfg$file_type, cfg$comparison, cfg$event_type))
msg("events loaded: %d", nrow(ev))

mean_psi <- function(x) vapply(strsplit(as.character(x), ","), function(v) {
  v <- suppressWarnings(as.numeric(v)); if (all(is.na(v))) NA_real_ else mean(v, na.rm = TRUE)
}, numeric(1))
p1 <- mean_psi(ev$IncLevel1); p2 <- mean_psi(ev$IncLevel2)
ev$psi_max <- pmax(p1, p2, na.rm = TRUE)
ev$psi_min <- pmin(p1, p2, na.rm = TRUE)

sig  <- !is.na(ev$FDR) & ev$FDR < cfg$fdr_cut & abs(ev$IncLevelDifference) > cfg$dpsi_cut
ev$group <- NA_character_
ev$group[sig & ev$IncLevelDifference > 0] <- "up"
ev$group[sig & ev$IncLevelDifference < 0] <- "dn"
## rMAPS background: NOT significant AND genuinely alternative
is_bg <- !sig & !is.na(ev$psi_max) & !is.na(ev$psi_min) &
         ev$psi_max > cfg$bg_psi_lo & ev$psi_min < cfg$bg_psi_hi
ev$group[is_bg] <- "bg"

msg("  up (higher inclusion in %s, so more skipping in %s): %d",
    cfg$group1, cfg$group2, sum(ev$group == "up", na.rm = TRUE))
msg("  dn (higher inclusion in %s): %d",
    cfg$group2, sum(ev$group == "dn", na.rm = TRUE))
msg("  bg (non-sig AND %.2f < PSI < %.2f): %d of %d non-significant",
    cfg$bg_psi_lo, cfg$bg_psi_hi, sum(is_bg), sum(!sig))

ev <- ev[!is.na(ev$group), ]

if (!is.na(cfg$bg_max)) {
  bgi <- which(ev$group == "bg")
  if (length(bgi) > cfg$bg_max) {
    drop <- sample(bgi, length(bgi) - cfg$bg_max)
    ev <- ev[-drop, ]
    msg("  background downsampled to %d", cfg$bg_max)
  }
}
stopifnot_msg(all(c("up","dn","bg") %in% ev$group), "one of up/dn/bg is empty")

## -------------------------------------------------------- 2. the windows ----
## rMATS gives 0-based starts and 1-based ends, and reports upstream/downstream
## in GENOMIC order: the "upstream" exon is always the one at lower coordinates,
## on the minus strand as well as the plus strand. (Verified on this dataset:
## upstreamEE <= exonStart_0base for 100% of events on both strands.) So on the
## minus strand the exon that PRECEDES the target in the transcript is the one
## rMATS calls "downstream", and the windows have to be anchored accordingly.
##
## Each window below is contiguous and exon_len + intron_len long. Retrieved
## with strand set, the exon part lands on the side EXON_FIRST says, the same
## way round on both strands.
build_windows <- function(d, exon_len, intron_len) {
  tStart <- d$exonStart_0base + 1; tEnd <- d$exonEnd
  uEnd   <- d$upstreamEE              # genomic-left flanking exon, right edge
  dStart <- d$downstreamES + 1        # genomic-right flanking exon, left edge
  plus   <- d$strand == "+"

  ## [start, end] genomic, per window
  s <- e <- matrix(NA_real_, nrow = nrow(d), ncol = 4,
                   dimnames = list(NULL, names(WINDOWS)))
  ## W1 -- 5'SS of the exon preceding the target in the TRANSCRIPT
  s[,1] <- ifelse(plus, uEnd - exon_len + 1,   dStart - intron_len)
  e[,1] <- ifelse(plus, uEnd + intron_len,     dStart + exon_len - 1)
  ## W2 -- 3'SS of the target exon
  s[,2] <- ifelse(plus, tStart - intron_len,   tEnd - exon_len + 1)
  e[,2] <- ifelse(plus, tStart + exon_len - 1, tEnd + intron_len)
  ## W3 -- 5'SS of the target exon
  s[,3] <- ifelse(plus, tEnd - exon_len + 1,   tStart - intron_len)
  e[,3] <- ifelse(plus, tEnd + intron_len,     tStart + exon_len - 1)
  ## W4 -- 3'SS of the exon following the target in the TRANSCRIPT
  s[,4] <- ifelse(plus, dStart - intron_len,   uEnd - exon_len + 1)
  e[,4] <- ifelse(plus, dStart + exon_len - 1, uEnd + intron_len)
  list(start = s, end = e)
}

## Guard the convention itself: if a future input really did use transcript
## order, this would fire rather than silently mis-anchoring half the events.
.bad <- sum(ev$upstreamEE > ev$exonStart_0base | ev$downstreamES < ev$exonEnd, na.rm = TRUE)
stopifnot_msg(.bad == 0, sprintf(paste(
  "%d of %d events do not follow the genomic upstream/downstream convention",
  "(expected upstreamEE <= exonStart_0base < exonEnd <= downstreamES).",
  "build_windows() assumes the genomic reading -- check the input."), .bad, nrow(ev)))

w <- build_windows(ev, cfg$exon_len, cfg$intron_len)
stopifnot_msg(all(w$end - w$start + 1 == WIN_LEN, na.rm = TRUE),
              "window width is not exon_len + intron_len -- coordinate bug")

## Introns shorter than the intronic arm: the window reaches into the
## neighbouring exon. rMAPS keeps these, so we do too, and report the count.
intronA <- (ev$exonStart_0base + 1) - ev$upstreamEE - 1     # genomic, left of target
intronB <- (ev$downstreamES + 1) - ev$exonEnd - 1           # genomic, right of target
msg("  flanking intron median %.0f bp; shorter than %d bp in %d of %d events",
    median(c(intronA, intronB), na.rm = TRUE), cfg$intron_len,
    sum(intronA < cfg$intron_len | intronB < cfg$intron_len, na.rm = TRUE), nrow(ev))

## ------------------------------------------------------- 3. the sequence ----
stopifnot_msg(file.exists(cfg$genome), sprintf("genome not found: %s", cfg$genome))

## Reading the genome. Three routes, chosen by cfg$genome_mode.
##   "index"  Rsamtools over the .fai, through htslib. Probed with sequences from
##            the END of the index, because htslib can fail with "Failed to
##            retrieve block" on records late in a large FASTA.
##   "faidx"  the same faidx arithmetic in plain R, with seek() and readBin(),
##            holding no sequence in memory. The default, and the route every
##            manuscript run used. It is probed the same way.
##   "memory" the whole FASTA loaded with readDNAStringSet. Needs several GB, so
##            it is never entered unless asked for.
##   "auto"   index, then faidx.
## Every failed attempt keeps its error text, so the final stop() says why.
open_genome <- function(p, want = character(), mode = "auto") {
  base  <- sub("\\.(bgz|gz)$", "", p)
  why   <- character()

  if (mode %in% c("auto", "index")) {
    cands <- unique(c(paste0(base, ".bgz"), base, paste0(base, ".gz"), p))
    cands <- cands[file.exists(cands)]
    for (g in cands) {
      if (grepl("\\.(bgz|gz)$", g) && !file.exists(paste0(g, ".gzi"))) {
        why <- c(why, sprintf("%s: no .gzi", basename(g))); next
      }
      ff <- tryCatch({
        if (!file.exists(paste0(g, ".fai"))) indexFa(g)
        f  <- FaFile(g); sl <- seqlengths(seqinfo(f))
        pick <- intersect(names(sl), want)
        pick <- if (length(pick)) utils::tail(pick[order(match(pick, names(sl)))], 3)
                else utils::tail(names(sl), 3)
        pick <- unique(c(names(sl)[1], pick))
        invisible(getSeq(f, GRanges(pick, IRanges(1, pmin(200, sl[pick])), strand = "+")))
        f
      }, error = function(e) { why <<- c(why, sprintf("%s: %s", basename(g),
                                 conditionMessage(e))); NULL })
      if (!is.null(ff)) {
        msg("  genome: %s (indexed)", basename(g))
        return(list(seqlengths = seqlengths(seqinfo(ff)),
                    fetch = function(gr) getSeq(ff, gr)))
      }
    }
    if (mode == "index")
      stop("no FASTA could be read through its index:\n  ",
           paste(why, collapse = "\n  "), call. = FALSE)
    msg("  indexed read failed on every candidate, trying the plain-R faidx reader:")
    for (r in why) msg("    %s", r)
  }

  ## ---- faidx route, implemented in plain R -----------------------------
  ## Same arithmetic faidx uses, but with seek() and readBin() instead of
  ## htslib, and without holding any sequence in memory. Peak memory is one
  ## 300 bp window.
  if (mode %in% c("auto", "faidx")) {
    fa  <- if (file.exists(base)) base else p
    fai <- paste0(fa, ".fai")
    if (!file.exists(fai)) {
      ## the index is built once; if that fails the reason is kept for the stop()
      idx_err <- tryCatch({ indexFa(fa); NULL },
                          error = function(e) conditionMessage(e))
      if (!is.null(idx_err))
        why <- c(why, sprintf("%s: indexFa could not build the .fai: %s", basename(fa), idx_err))
    }
    if (file.exists(fai)) {
      ix <- utils::read.table(fai, sep = "\t", quote = "", stringsAsFactors = FALSE,
              col.names = c("name", "length", "offset", "linebases", "linewidth"),
              colClasses = c("character", "numeric", "numeric", "numeric", "numeric"))
      rownames(ix) <- ix$name
      ## structural check: the index must describe a file this size
      last <- ix[nrow(ix), ]
      need <- last$offset + ceiling(last$length / last$linebases) *
                (last$linewidth - last$linebases) + last$length
      stopifnot_msg(file.size(fa) >= need - last$linewidth,
        sprintf("%s looks inconsistent with %s (index wants >= %.0f bytes, file has %.0f)",
                basename(fai), basename(fa), need, file.size(fa)))

      con <- file(fa, open = "rb")
      reg.finalizer(environment(), function(...) try(close(con), silent = TRUE), TRUE)
      byte_of <- function(r, q) r$offset + (q - 1) %/% r$linebases * r$linewidth +
                                           (q - 1) %%  r$linebases
      get1 <- function(nm, s, e) {
        r  <- ix[nm, ]
        b0 <- byte_of(r, s); b1 <- byte_of(r, e)
        seek(con, b0)
        v  <- readBin(con, "raw", n = b1 - b0 + 1)
        v  <- v[v != as.raw(10L) & v != as.raw(13L)]     # drop newlines
        rawToChar(v)
      }
      ## must agree with the index on a sequence late in the file
      probe_ok <- tryCatch({
        nm <- utils::tail(intersect(ix$name, if (length(want)) want else ix$name), 1)
        q  <- get1(nm, max(1, ix[nm, "length"] - 199), ix[nm, "length"])
        nchar(q) == min(200, ix[nm, "length"]) && !grepl(">", q, fixed = TRUE)
      }, error = function(e) {
        why <<- c(why, sprintf("%s: faidx probe failed: %s", basename(fa), conditionMessage(e)))
        NA
      })

      if (isTRUE(probe_ok)) {
        msg("  genome: %s (faidx in R, low memory)", basename(fa))
        return(list(
          seqlengths = setNames(ix$length, ix$name),
          fetch = function(gr) {
            nm <- as.character(seqnames(gr)); st <- start(gr); en <- end(gr)
            s  <- vapply(seq_along(gr), function(i) get1(nm[i], st[i], en[i]), "")
            ss <- DNAStringSet(s)
            neg <- as.character(strand(gr)) == "-"
            if (any(neg)) ss[neg] <- reverseComplement(ss[neg])
            ss
          }))
      }
      try(close(con), silent = TRUE)
      if (isFALSE(probe_ok))
        why <- c(why, sprintf("%s: faidx probe read a sequence of the wrong length or hit a header",
                              basename(fa)))
      msg("  faidx route failed its probe")
    }
  }

  ## The memory route needs several GB and will kill an R session that does not
  ## have them, so it is never entered by accident: ask for it explicitly.
  if (!identical(mode, "memory"))
    stop("could not read the genome without loading it into memory.\n",
         "  The indexed route and the plain-R faidx route failed for\n  ",
         p, "\n  ",
         paste(why, collapse = "\n  "), "\n\n",
         "If the machine has several GB of RAM free, retry with:\n",
         "  cfg$genome_mode <- \"memory\"\n",
         "Otherwise the .fai is probably stale: delete it and let the script\n",
         "rebuild it, or re-download the FASTA.\n", call. = FALSE)

  ## ---- in-memory route, only on request --------------------------------
  src <- c(base, paste0(base, ".gz"), paste0(base, ".bgz"), p)
  src <- src[file.exists(src)][1]
  stopifnot_msg(!is.na(src), sprintf("no readable FASTA near %s", p))
  msg("  genome: %s (loading into memory; needs several GB of free RAM)", basename(src))
  g <- readDNAStringSet(src)
  names(g) <- sub(" .*", "", names(g))
  if (length(want)) {                    # drop scaffolds we will never touch
    keep <- names(g) %in% want
    if (any(keep)) g <- g[keep]
  }
  gc()
  msg("  loaded %d sequences, %.1f Gb", length(g), sum(as.numeric(width(g))) / 1e9)

  list(seqlengths = setNames(width(g), names(g)),
       fetch = function(gr) {
         res <- vector("list", length(gr))
         for (cn in unique(as.character(seqnames(gr)))) {
           i <- which(as.character(seqnames(gr)) == cn)
           res[i] <- as.list(DNAStringSet(
             Views(g[[cn]], start = start(gr)[i], end = end(gr)[i])))
         }
         s <- DNAStringSet(res)
         neg <- as.character(strand(gr)) == "-"
         if (any(neg)) s[neg] <- reverseComplement(s[neg])
         s
       })
}
chr <- sub("^chr", "", as.character(ev$chr))          # rMATS "chr1" -> Ensembl "1"
gen <- open_genome(cfg$genome, unique(chr),
                   if (is.null(cfg$genome_mode)) "auto" else cfg$genome_mode)
sl  <- gen$seqlengths
stopifnot_msg(any(chr %in% names(sl)),
  "no rMATS chromosome name matches the genome FASTA -- check the chr prefix")

ok <- chr %in% names(sl)
for (k in 1:4) ok <- ok & !is.na(w$start[,k]) & w$start[,k] >= 1 &
                          w$end[,k] <= sl[chr]
msg("  events with all four windows inside the assembly: %d of %d", sum(ok), length(ok))
ev <- ev[ok, ]; chr <- chr[ok]
w$start <- w$start[ok, , drop = FALSE]; w$end <- w$end[ok, , drop = FALSE]
tab <- table(ev$group); msg("  final: up=%d dn=%d bg=%d", tab["up"], tab["dn"], tab["bg"])

seqs <- lapply(1:4, function(k) {
  gr <- GRanges(chr, IRanges(w$start[,k], w$end[,k]), strand = ev$strand)
  ## fetched in blocks: kinder on memory, and a failure names the record
  idx <- split(seq_along(gr), ceiling(seq_along(gr) / 5000))
  out <- lapply(idx, function(i) tryCatch(gen$fetch(gr[i]),   # strand-aware
    error = function(e) stop(sprintf(
      "reading %s failed at records %d-%d (e.g. %s:%d-%d): %s",
      names(WINDOWS)[k], min(i), max(i), as.character(seqnames(gr[i[1]])),
      start(gr[i[1]]), end(gr[i[1]]), conditionMessage(e)), call. = FALSE)))
  s <- do.call(c, unname(out)); names(s) <- NULL
  s
})
names(seqs) <- names(WINDOWS)
stopifnot_msg(all(vapply(seqs, function(s) all(width(s) == WIN_LEN), TRUE)),
              "retrieved sequence has the wrong width")

## --------------------------------------------------------- 4. the motifs ----
## read_meme() and read_cisbp_pwm() come from rna_map_common.R, shared with
## rna_map_families.R so the two scripts cannot read a matrix differently.
##
## ---------------------------------------------------------------------------
## Two motif sources, selected by cfg$motif_source. Both produce exactly the
## same two objects and nothing downstream knows which was used:
##
##   ppm   named list of probability matrices, L x 4, columns A C G T
##   best  data.frame with Gene_name and Matrix_id, ONE ROW PER RBP
##
## "attract"  ATtRACT (Giudice et al. 2016). Broad but unsorted: it pools a
##            4-mer from a single crystal structure with a matrix measured from
##            millions of sequences, and offers no way to tell them apart. The
##            selection rule below is ours, which is its weakest point.
##
## "cisbp"    CisBP-RNA (Ray et al. 2013; Weirauch lab update, Nucleic Acids Res
##            2026;54:D98), per-species download. For Sus scrofa it carries
##            exactly one motif per RBP, so no selection rule is needed at all.
##            Every pig motif is inferred rather than measured in pig: 280 of
##            342 are JPLE sequence-based predictions and the remaining 62 are
##            experimental motifs transferred from a homologous protein. The
##            inference recovers the canonical sites (pig RBFOX2 comes out as
##            aUGCAUGc, QKI as uACUAACa), but "inferred" has to be stated in
##            the Methods, and cisbp_allow_jple lets the stricter subset be run.
## ---------------------------------------------------------------------------

## Recover gene symbols for entries that carry only an Ensembl identifier.
## Returns the names unchanged, with whatever could be resolved substituted in,
## and reports both counts so the annotation gap is visible in the run log
## rather than showing up later as an unlabelled row in a figure. The lookup
## table is required: without it the CisBP labels in every downstream table
## and panel would silently change from symbols to ENSSSCG identifiers.
resolve_symbols <- function(x, lut_path) {
  ens <- grepl("^ENS[A-Z]*G[0-9]+", x)
  if (!any(ens)) return(x)
  stopifnot_msg(nzchar(lut_path) && file.exists(lut_path), sprintf(paste0(
    "%d of %d RBPs carry only an Ensembl ID and the gene lookup table is missing: %s\n",
    "  It is a required input for a CisBP run (two columns, Ensembl gene ID and symbol, no header)."),
    sum(ens), length(x), lut_path))
  lut <- utils::read.delim(lut_path, header = FALSE, stringsAsFactors = FALSE,
                           quote = "", comment.char = "")
  stopifnot_msg(ncol(lut) >= 2, sprintf(
    "gene lookup %s has fewer than two columns", basename(lut_path)))
  map <- stats::setNames(trimws(lut[[2]]), trimws(lut[[1]]))
  map <- map[nzchar(map) & !is.na(map)]
  hit <- !is.na(map[x]) & ens
  x[hit] <- unname(map[x[hit]])
  msg("  gene symbols: %d of %d Ensembl-only IDs resolved, %d still unnamed",
      sum(hit), sum(ens), sum(ens) - sum(hit))
  x
}

read_cisbp <- function(dir, allow_jple = TRUE, gene_lut = "") {
  info <- file.path(dir, "RBP_Information.txt")
  stopifnot_msg(file.exists(info), sprintf(
    "CisBP RBP_Information.txt not found under %s\n  Expected the unzipped species archive (see CISBP_DIR in rna_map_common.R)", dir))
  d <- read.delim(info, stringsAsFactors = FALSE, quote = "", comment.char = "")
  need <- c("RBP_Name", "Motif_ID", "RBP_Status", "Motif_Type", "RBP_Species")
  stopifnot_msg(all(need %in% names(d)),
                sprintf("CisBP table is missing: %s",
                        paste(setdiff(need, names(d)), collapse = ", ")))
  d$RBP_Name <- trimws(d$RBP_Name)          # the ATtRACT lesson, applied pre-emptively
  d <- d[nzchar(d$RBP_Name) & !d$Motif_ID %in% c(".", "", NA), ]
  d$RBP_Name <- resolve_symbols(d$RBP_Name, gene_lut)
  msg("  CisBP species in file: %s", paste(unique(d$RBP_Species), collapse = ", "))
  n_all <- nrow(d)
  if (!allow_jple) {
    d <- d[d$Motif_Type != "JPLE", ]
    msg("  cisbp_allow_jple = FALSE: dropped %d JPLE (sequence-predicted) rows, %d left",
        n_all - nrow(d), nrow(d))
  }
  status <- table(d$RBP_Status)
  msg("  motif rows: %d  (RBP_Status %s)", nrow(d),
      paste(sprintf("%s=%d", names(status), status), collapse = " "))
  msg("  motif types: %s", paste(sprintf("%s=%d", names(table(d$Motif_Type)),
                                         table(d$Motif_Type)), collapse = " "))

  ## the table repeats a protein once per source record, so collapse first
  d <- d[!duplicated(d[, c("RBP_Name", "Motif_ID")]), ]

  ## Evidence ranking, used only where a protein carries more than one motif.
  ## For Sus scrofa no protein does, so for the pig run this is inert and the
  ## analysis needs no motif-selection rule of our own at all. It bites on the
  ## human download, where one RBP can carry up to twelve motifs.
  rk <- function(x) {
    x <- toupper(as.character(x))
    ifelse(grepl("BIND-N-SEQ", x), 1L,     # Dominguez 2018, newest uniform assay
    ifelse(grepl("RNACOMPETE", x), 2L,     # Ray 2013 and the RNA Zoo follow-ups
    ifelse(grepl("HTR-SELEX", x), 3L,      # Jolma 2020
    ifelse(grepl("SELEX|SEQRS", x), 4L,
    ifelse(grepl("JPLE", x), 6L, 5L)))))   # JPLE is a prediction, so it ranks last
  }
  d$.rank  <- rk(d$Motif_Type)
  d$.direct <- ifelse(d$RBP_Status == "D", 0L, 1L)   # measured on this protein

  pwms <- list(); miss <- character()
  for (m in unique(d$Motif_ID)) {
    p <- read_cisbp_pwm(file.path(dir, "pwms_all_motifs", paste0(m, ".txt")))
    if (is.null(p)) miss <- c(miss, m) else pwms[[m]] <- p
  }
  if (length(miss))
    msg("  %d of %d motifs have no usable matrix file and were skipped",
        length(miss), length(unique(d$Motif_ID)))
  d <- d[d$Motif_ID %in% names(pwms), ]
  d$.len <- vapply(d$Motif_ID, function(m) nrow(pwms[[m]]), 0L)

  d <- d[order(d$RBP_Name, d$.direct, d$.rank, -d$.len), ]
  best <- d[!duplicated(d$RBP_Name), c("RBP_Name", "Motif_ID")]
  names(best) <- c("Gene_name", "Matrix_id")
  msg("  RBPs with a usable matrix: %d  (motif width: median %d, %d are <= 5 nt)",
      nrow(best), stats::median(d$.len[!duplicated(d$RBP_Name)]),
      sum(d$.len[!duplicated(d$RBP_Name)] <= 5))
  list(ppm = pwms, best = best)
}

## =============================================================================
## MOTIF SELECTION, IN PLAIN LANGUAGE
## =============================================================================
## This block is the written-down selection rule, read off the code below rule
## by rule, and it is what the Methods and the Table S10 overview describe. If
## a rule changes, it changes here in the same edit as the code.
##
## Why a rule is needed at all: both databases list more than one motif for
## some proteins, and the scan uses exactly one matrix per protein. The two
## databases get different rules because they record different things.
##
## ---------------------------------------------------------------- ATtRACT ---
## Input: sources/ATtRACT_db.txt, rows with Organism = Homo_sapiens. At the
## time of writing, 3,256 rows, 1,194 distinct matrices, 160 gene names as
## written, 159 after A0.
##
##  A0  Gene names are stripped of surrounding whitespace first. ATtRACT ships
##      "NOVA1 " with a trailing space, which R would otherwise treat as a
##      second protein, giving NOVA1 two matrices and two chances at
##      significance. This is what takes 160 names down to 159 proteins.
##
##  A1  Entries whose Matrix_id has no matrix in sources/motifs.meme are
##      removed BEFORE any choosing, so a protein whose best-ranked entry has
##      no matrix falls back to its next best instead of leaving the analysis
##      entirely. On the current files nothing is removed.
##
##  A2  Each remaining entry gets an experiment rank read off its
##      Experiment_description: 1 RNAcompete, 2 SELEX, 3 immunoprecipitation or
##      cross-linking, 4 EMSA or affinity, 5 anything else. ATtRACT's own Score
##      column is NOT used, because it is set to 1.0 for every single-sequence
##      experiment and therefore does not rank quality.
##
##  A3  Each entry also gets its consensus, the most probable base at each
##      position of its matrix, and two counts.
##        consensus votes   how many DISTINCT matrices of this protein read
##                          this same consensus. Distinct matrices, not table
##                          rows: ATtRACT lists one row per reported motif
##                          instance, so one matrix can appear 32 times and
##                          would otherwise outvote everything.
##        database support  how many ATtRACT rows point at this matrix for
##                          this protein.
##
##  A4  The protein's entries are sorted by experiment rank ascending, then
##      motif length descending, then consensus votes descending, then database
##      support descending, then Matrix_id ascending. The first one wins.
##      Length breaks a rank tie because a longer matrix carries more
##      information and saturates less. Matrix_id is the last resort and
##      decides only HNRNPA0 and NELFE, neither of which reaches significance.
##
##  A5  Dominance override. Rank still decides, unless the protein's own
##      matrices overwhelmingly read a different consensus. Take the consensus
##      that the most distinct matrices of that protein read, breaking a tie
##      among equally supported consensuses by best experiment rank. It
##      replaces the A4 winner only if all three of these hold:
##        * at least 3 distinct matrices read it
##        * at least 3 times as many as read the A4 winner's consensus
##        * it is not low complexity unless the A4 winner's already was
##      Low complexity means two or fewer distinct bases, or one base at 75% or
##      more of the positions. Within the winning consensus the matrix is
##      picked by the A4 order.
##      The third condition is load-bearing. Without it the rule moves a dozen
##      proteins onto poly-A, poly-C, poly-G or poly-T, because a protein's
##      many casual literature entries tend to agree on a simple repeat, and
##      NOVA1 lands on the 4-mer TCAC.
##      Effect on the current files, checked by reimplementing A0 to A6
##      independently and comparing: 12 of 159 selections move.
##        HNRNPA1    TTAGGGA     -> TAGAGT       (6 matrices against 1)
##        HNRNPA2B1  TTAGGGA     -> GCCAAGGAGCC  (3 against 1)
##        HNRNPC     ATTTTTT     -> TTTTTTT      (4 against 1)
##        HNRNPH2    GGGAGGG     -> AGGGA        (5 against 1)
##        HNRNPK     CCAACCC     -> CCCCCCC      (8 against 1)
##        KHSRP      CACCCTCC    -> TATTAT       (3 against 1)
##        PCBP1      CCTTTCC     -> CCCCCCC      (5 against 1)
##        PCBP2      CCTTCCC     -> CCCCCCC      (3 against 1)
##        PTBP1      TTTCTTT     -> CTCTCT       (6 against 2)
##        RBFOX1     TGCATGC     -> TGCATG       (5 against 1)
##        SF1        ATTAAC      -> TACTAAC      (4 against 1)
##        SRSF9      GGAAGGA     -> AGGAC        (3 against 1)
##      RBFOX1 is the case this was built for: six of its distinct matrices
##      read TGCATG, four of them byte-identical to the RBFOX2 matrix carrying
##      the reported result, and all six were passed over for a single
##      RNAcompete 7-mer, so RBFOX1 was tested with a stricter motif than
##      RBFOX2 and looked weaker for a reason about database curation.
##      RBFOX2 keeps 625 and no protein moves onto a low-complexity consensus
##      that was not one already.
##      Known cost, to be reported honestly rather than defended: HNRNPA1 and
##      HNRNPA2B1 move OFF a UAGGGA-containing consensus, which is their
##      canonical high-affinity site. Neither reaches significance, so nothing
##      in the manuscript rests on them, but the override is not free.
##
##  A6  Matrices that are numerically identical are collapsed, because nothing
##      in the scan can tell them apart. 159 proteins give 146 distinct
##      matrices. PTBP1 and PTBP2 come out as the single row "PTBP1/PTBP2".
##
## ------------------------------------------------------------------ CisBP ---
##  C0  Input: the per-species CisBP-RNA download,
##      sources/cisbp_rna_sus_scrofa/RBP_Information.txt. At the time of
##      writing, 342 rows carrying a motif, 202 proteins.
##
##  C1  Rows are collapsed to one per protein and motif, because the table
##      repeats a protein once per source record.
##
##  C2  A selection rule exists in read_cisbp(): sort by whether the motif was
##      measured on this protein (RBP_Status D before I), then motif type
##      (1 RNA-Bind-n-Seq, 2 RNAcompete, 3 HTR-SELEX, 4 SELEX or SEQRS,
##      5 anything else, 6 JPLE, which is a prediction and ranks last), then
##      length descending. It is there for the human download, where one RBP
##      can carry up to twelve motifs.
##
##  C3  For Sus scrofa the rule never fires. No pig protein carries more than
##      one distinct motif, and every row has RBP_Status = I, so both sort keys
##      are constant. The pig run therefore needs no selection rule of ours at
##      all. The Methods have to say this, because it means the two databases
##      are not two runs of one procedure: only the ATtRACT arm carries the
##      selection rule, and only it carries that rule's risk.
##
##  C4  Every pig motif is INFERRED, never measured in pig. 280 of the 342 are
##      JPLE sequence-based predictions and the other 62 are experimental
##      motifs transferred from a homologous protein. The manuscript runs have
##      cisbp_allow_jple = TRUE, so all of them are used. The inference does
##      recover the canonical sites: pig RBFOX2 comes out as aUGCAUGc and QKI
##      as uACUAACa.
## =============================================================================

if (identical(cfg$motif_source, "cisbp")) {
  .src <- read_cisbp(cfg$cisbp_dir, isTRUE(cfg$cisbp_allow_jple), cfg$gene_lut)
  ppm  <- .src$ppm
  best <- .src$best
  MOTIF_SOURCE_LABEL <- sprintf("CisBP-RNA (%s%s)", basename(cfg$cisbp_dir),
                                if (isTRUE(cfg$cisbp_allow_jple)) "" else ", JPLE excluded")
} else {

ppm <- read_meme(cfg$meme)
msg("  matrices in MEME file: %d", length(ppm))

db <- read.table(cfg$attract, header = TRUE, sep = "\t", quote = "",
                 stringsAsFactors = FALSE, comment.char = "")
db <- db[db$Organism == "Homo_sapiens", ]
## ATtRACT ships one human gene name with a trailing space, "NOVA1 ". Without
## this line R treats it as a 26th RBP distinct from NOVA1, so NOVA1 gets two
## matrices instead of one and therefore two chances at significance. The two
## picks are not equivalent either: real NOVA1 selects s94, a 12-mer SELEX
## matrix, while the phantom selects 1394, the 4-mer UCAC, which produced a
## spurious hit at FDR 0.048 in the 8-year run before the fix.
db$Gene_name <- trimws(db$Gene_name)
## ATtRACT's Score is forced to 1.0 for single-sequence experiments, so it is
## NOT a quality ranking. Rank by experiment type instead, longer motif as the
## tie-break (a longer matrix carries more information and saturates less).
rank_exp <- function(x) {
  x <- toupper(as.character(x))
  ifelse(grepl("RNACOMPETE", x), 1L,
  ifelse(grepl("SELEX", x), 2L,
  ifelse(grepl("IMMUNOPRECIPITATION|CROSS-LINKING", x), 3L,
  ifelse(grepl("EMSA|AFFINITY", x), 4L, 5L))))
}
db$.rank <- rank_exp(db$Experiment_description)
db$.len  <- as.integer(db$Len)

## Drop entries with no matrix in the MEME file BEFORE the selection, so a
## protein whose top-ranked entry happens to be missing falls back to its next
## best rather than dropping out of the analysis. On this database nothing is
## lost either way, but the other order could lose a protein silently.
.n_pre <- nrow(db)
db <- db[db$Matrix_id %in% names(ppm), ]
if (nrow(db) < .n_pre)
  msg("  dropped %d of %d entries with no matrix in the MEME file",
      .n_pre - nrow(db), .n_pre)

## Tie-break, replacing any reliance on row order in the file.
## Rank and length leave 12 of 159 proteins with two or more candidates that
## the rules cannot separate, and which of them wins must not depend on
## whichever row comes first in ATtRACT. For RBFOX2 file order picked matrix
## 625, TGCATG, over 622, TGACTG, by luck; the significant result is that
## matrix, so the rule behind it has to be one that can be written down. Two
## further criteria are applied, in this order:
##
##   consensus votes   how many DISTINCT matrices for this same protein read
##                     the same consensus sequence. Counting distinct matrices
##                     rather than database rows matters: ATtRACT lists one row
##                     per reported motif instance, so one matrix can appear 32
##                     times and would otherwise outvote everything.
##   database support  how many ATtRACT entries point at this matrix for this
##                     protein.
##
## Matrix identifier is the last resort and decides only HNRNPA0 and NELFE,
## neither of which reaches significance. RBFOX2 keeps 625 (5 matrices read
## TGCATG, one reads TGACTG) and ZRANB2 keeps s21, AGGTAA (10 entries against
## 5 for s20, CGGTAA), so both headline picks are chosen for a stated reason
## rather than by file order. Against file order, nine of 159 selections
## differ, six of them to a different consensus, and the only one among the
## significant proteins is SRSF1, which moves from GCGCGGG to GGAGGAG, its
## purine-rich ESE motif.
db$.cons <- vapply(db$Matrix_id, function(m) motif_consensus(ppm[[m]]), "")
.sup <- table(paste(db$Gene_name, db$Matrix_id))
.gm  <- unique(db[, c("Gene_name", "Matrix_id", ".rank", ".len", ".cons")])
.gm$.support <- as.integer(.sup[paste(.gm$Gene_name, .gm$Matrix_id)])
.gm$.votes   <- 0L
for (.g in unique(.gm$Gene_name)) {
  .i <- which(.gm$Gene_name == .g)
  .t <- table(.gm$.cons[.i])
  .gm$.votes[.i] <- as.integer(.t[.gm$.cons[.i]])
}
.gm <- .gm[order(.gm$Gene_name, .gm$.rank, -.gm$.len,
                 -.gm$.votes, -.gm$.support, .gm$Matrix_id), ]
best <- .gm[!duplicated(.gm$Gene_name),
            c("Gene_name", "Matrix_id", ".rank", ".len", ".cons", ".votes", ".support")]

## ------------------------------------------------------ dominance override ---
## Experiment rank alone can hand a protein a matrix that almost none of its
## own entries agree with, because one RNAcompete row outranks everything below
## it. RBFOX1 is the case that exposed this: six of its distinct matrices read
## TGCATG, four of them byte-identical to the RBFOX2 matrix that carries the
## reported result, and all six were passed over for a single RNAcompete 7-mer.
## RBFOX1 was then tested with a stricter motif than RBFOX2 and looked weaker
## for a reason that is about database curation.
##
## So rank still decides, unless the protein's own matrices overwhelmingly read
## a different consensus. Three conditions, all required:
##   * the rival consensus is read by at least min_votes distinct matrices
##   * it has at least vote_ratio times the support of the rank winner's
##   * it is not low complexity when the rank winner's is not
## The third condition matters. Without it the rule collapses a dozen proteins
## onto poly-A, poly-C, poly-G or poly-T, because a protein's many casual
## literature entries tend to agree on a simple repeat, and NOVA1 lands on the
## 4-mer TCAC. On the current files 12 of 159 selections change, none onto a
## low-complexity consensus that was not one already, RBFOX1 moves to TGCATG
## and RBFOX2 keeps 625.
## motif_lowcx() is shared with rna_map_families.R, so the flag drawn on the
## figure follows the same rule as the override that picked the matrix.
.dom <- list(min_votes = 3L, vote_ratio = 3)
local({
  moved <- character(0)
  for (.g in best$Gene_name) {
    x <- .gm[.gm$Gene_name == .g, ]
    w <- best[best$Gene_name == .g, ]
    tops <- unique(x$.cons[x$.votes == max(x$.votes)])
    ## among equally supported consensuses take the one with the best evidence
    top <- tops[which.min(vapply(tops, function(cc) min(x$.rank[x$.cons == cc]), 0L))]
    if (identical(top, w$.cons)) next
    nv <- max(x$.votes[x$.cons == top])
    if (nv < .dom$min_votes || nv < .dom$vote_ratio * w$.votes) next
    if (motif_lowcx(top) && !motif_lowcx(w$.cons)) next
    pool <- x[x$.cons == top, ]
    pool <- pool[order(pool$.rank, -pool$.len, -pool$.support, pool$Matrix_id), ]
    best[best$Gene_name == .g, names(pool)] <<- pool[1, names(pool)]
    moved <- c(moved, sprintf("%s %s %s -> %s %s (%d matrices against %d)",
                              .g, w$Matrix_id, w$.cons,
                              pool$Matrix_id[1], top, nv, w$.votes))
  }
  if (length(moved)) {
    msg("  dominance override moved %d of %d selections:", length(moved), nrow(best))
    for (m in moved) msg("    %s", m)
  } else msg("  dominance override moved no selection")
})

msg("  human RBPs with a usable matrix: %d", nrow(best))
## Which criterion actually decided, so the log says how much work the
## tie-break rules are doing and how many proteins still fall to the identifier.
local({
  by <- c(tied = 0L, votes = 0L, support = 0L, id = 0L)
  for (g in best$Gene_name) {
    x <- .gm[.gm$Gene_name == g, ]
    x <- x[x$.rank == x$.rank[1] & x$.len == x$.len[1], ]
    if (nrow(x) < 2L) next
    by["tied"] <- by["tied"] + 1L
    if      (x$.votes[1]   > x$.votes[2])   by["votes"]   <- by["votes"] + 1L
    else if (x$.support[1] > x$.support[2]) by["support"] <- by["support"] + 1L
    else                                    by["id"]      <- by["id"] + 1L
  }
  msg("  rank and length left a tie for %d of %d proteins: %d decided by consensus votes, %d by database support, %d by matrix identifier",
      by[["tied"]], nrow(best), by[["votes"]], by[["support"]], by[["id"]])
})
MOTIF_SOURCE_LABEL <- "ATtRACT (human)"

}   # end of motif-source switch
msg("  motif source: %s", MOTIF_SOURCE_LABEL)

## collapse matrices that are numerically identical -- they cannot be told apart
key  <- vapply(best$Matrix_id, function(m) paste(round(ppm[[m]], 6), collapse = ","), "")
grp  <- split(best$Gene_name, key)
uniq <- best[!duplicated(key), ]
uniq$members <- vapply(grp[key[!duplicated(key)]], paste, "", collapse = "/")
uniq$n_rbp   <- lengths(grp[key[!duplicated(key)]])
msg("  distinct matrices after collapsing identical ones: %d (from %d RBPs)",
    nrow(uniq), nrow(best))

## log-odds matrices and an exact p-value threshold per motif
bgfreq <- c(A = (1-cfg$gc)/2, C = cfg$gc/2, G = cfg$gc/2, T = (1-cfg$gc)/2)
make_lo <- function(p, pseudo = 1e-3) {
  p <- p + pseudo; p <- p / rowSums(p)
  m <- t(log2(sweep(p, 2, bgfreq, "/")))       # 4 x L
  dimnames(m) <- list(c("A","C","G","T"), NULL)
  m
}
## exact tail of the score distribution under bgfreq, by dynamic programming.
## Scores are accumulated as an offset above the minimum possible score, so
## every shift is >= 0 and the grid cannot run off either end.
score_threshold <- function(lo, target_p, nbin = 4000) {
  L <- ncol(lo); cmin <- colMins(lo); cmax <- colMaxs(lo)
  lo_min <- sum(cmin); span <- sum(cmax - cmin)
  if (!is.finite(span) || span <= 0) return(lo_min)
  bw <- span / nbin
  dist <- numeric(nbin + 1); dist[1] <- 1
  for (j in seq_len(L)) {
    nd <- numeric(nbin + 1)
    for (b in 1:4) {
      shift <- round((lo[b, j] - cmin[j]) / bw)
      idx   <- seq_len(nbin + 1) + shift
      keep  <- idx <= nbin + 1
      nd[idx[keep]] <- nd[idx[keep]] + dist[keep] * bgfreq[b]
    }
    dist <- nd
  }
  tail_p <- rev(cumsum(rev(dist)))             # P(score >= grid point)
  i <- which(tail_p <= target_p)[1]
  if (is.na(i)) lo_min + span else lo_min + (i - 1) * bw
}
lo_list <- lapply(uniq$Matrix_id, function(m) make_lo(ppm[[m]]))
names(lo_list) <- uniq$Matrix_id
uniq$thr <- vapply(seq_len(nrow(uniq)),
                   function(i) score_threshold(lo_list[[i]], cfg$motif_pvalue), 0)
uniq$maxsc <- vapply(lo_list, function(m) sum(colMaxs(m)), 0)
uniq$thr_frac <- uniq$thr / uniq$maxsc
## thr_frac is only interpretable for short, highly constrained matrices. A long
## matrix scores almost all random sequence very negatively, so its 1-in-10,000
## cut can sit below zero and the fraction goes negative. That is correct, not a
## fault: verified by simulation, an 18 nt matrix with thr_frac -0.27 gives an
## empirical rate of 9.95e-05 against the 1e-4 target. Only the capped flag
## below carries a warning.
msg("  score threshold at p=%.0e: median %.0f%% of the maximum achievable score (range %.0f%% to %.0f%%;",
    cfg$motif_pvalue, 100*median(uniq$thr_frac), 100*min(uniq$thr_frac), 100*max(uniq$thr_frac))
msg("    a negative value just means a long matrix whose cut-off is below zero, which is expected)")

## ------------------------------------------------------------ 5. scanning ---
## All sequences of one window are concatenated with an N spacer longer than any
## motif, scanned once with matchPWM (C code), then hits are mapped back.
SPACER <- 25
stopifnot_msg(SPACER > max(vapply(lo_list, ncol, 0L)), "spacer shorter than the longest motif")

sliding_mean <- function(cov, win) {           # cov: n x WIN_LEN numeric 0/1
  cs <- cbind(0, rowCumsums(cov))
  (cs[, (win + 1):ncol(cs), drop = FALSE] - cs[, 1:(ncol(cs) - win), drop = FALSE]) / win
}

## Exact test on presence or absence of the motif in the window, one test per
## column, fully vectorised through phyper.
##
## A Wilcoxon rank-sum test on motif coverage is wrong for this data shape:
## coverage is zero for almost every sequence, so a column is one enormous tie
## plus a handful of non-zero values, the tie-corrected variance collapses and
## the normal approximation puts eight or nine standard deviations on what is
## really two observations (2 occurrences in 4,101 sequences, both in the
## 101-sequence group, gives z = 8.9 and p = 5.5e-19 where the exact answer is
## p = 0.0012). Presence or absence needs no approximation: given k sequences
## carrying the motif in total, how surprising is it that k_a of them are in
## group A? That is the hypergeometric.
##
## The two-sided p below is formed by DOUBLING THE SMALLER TAIL, which is not
## identical to Fisher's exact two-sided p (that one sums every table no more
## probable than the observed). Doubling is 1.6 to 2.0 times more conservative
## here, so it never overstates a result, but it is not what fisher.test
## returns. It is used for the 1 bp grid, which is only ever read as a shape.
## The inference grid is rescored with fisher.test in section 6 before any
## correction, so the reported p and FDR are the ones a reviewer can reproduce.
hyper_p <- function(mat, is_a, min_events = 10L) {
  na <- sum(is_a); nb <- nrow(mat) - na
  if (na < 3 || nb < 3)
    return(list(p = rep(NA_real_, ncol(mat)), z = rep(NA_real_, ncol(mat)),
                k_a = rep(NA_integer_, ncol(mat)), k_b = rep(NA_integer_, ncol(mat)),
                sparse = rep(TRUE, ncol(mat))))
  hit <- mat > 0                                   # >= 1 motif overlapping
  k_a <- colSums(hit[is_a, , drop = FALSE])
  k   <- colSums(hit)
  k_b <- k - k_a
  ## two-sided exact p, doubling the smaller tail and capping at 1
  hi  <- phyper(k_a - 1L, k, na + nb - k, na, lower.tail = FALSE)
  lo  <- phyper(k_a,      k, na + nb - k, na, lower.tail = TRUE)
  p   <- pmin(1, 2 * pmin(hi, lo))
  ## signed effect size on the same scale as before, for plotting only
  expct <- k * na / (na + nb)
  vr    <- k * (na / (na + nb)) * (nb / (na + nb)) * ((na + nb - k) / (na + nb - 1))
  z     <- ifelse(vr > 0, (k_a - expct) / sqrt(vr), 0)
  list(p = p, z = z, k_a = k_a, k_b = k_b, sparse = k < min_events)
}

grp_i  <- ev$group
is_up  <- grp_i == "up"; is_dn <- grp_i == "dn"; is_bg <- grp_i == "bg"

## Per-window de-duplication. Two rMATS events that pair the same target exon
## with different flanking exons give IDENTICAL W2 and W3 windows but different
## W1 and W4, so the right unit to de-duplicate on is the window, not the
## event. keep_w[[k]] is TRUE for the first event at each distinct window
## coordinate and FALSE for every repeat of it, computed separately for each
## window, so nothing is thrown away that carries its own sequence.
keep_w <- rep(list(rep(TRUE, nrow(ev))), 4L)
if (isTRUE(cfg$dedupe_windows)) {
  for (k in 1:4) {
    kk <- paste(ev$chr, ev$strand, w$start[, k], w$end[, k])
    keep_w[[k]] <- !duplicated(kk)
    msg("  %s: %d of %d events keep a distinct window (%s)",
        names(WINDOWS)[k], sum(keep_w[[k]]), nrow(ev),
        paste(sprintf("%s %d/%d", c("up","dn","bg"),
              c(sum(keep_w[[k]] & is_up), sum(keep_w[[k]] & is_dn),
                sum(keep_w[[k]] & is_bg)),
              c(sum(is_up), sum(is_dn), sum(is_bg))), collapse = "  "))
  }
  ## a group emptied by de-duplication would make every test in that window NA
  for (k in 1:4)
    stopifnot_msg(all(c(sum(keep_w[[k]] & is_up), sum(keep_w[[k]] & is_dn),
                        sum(keep_w[[k]] & is_bg)) >= 3),
                  sprintf("de-duplication left fewer than 3 events in a group at %s",
                          names(WINDOWS)[k]))
} else {
  msg("  de-duplication OFF, identical windows are counted once per event")
}

msg("scanning %d matrices x 4 windows", nrow(uniq))

res <- list()
for (k in 1:4) {
  wname <- names(WINDOWS)[k]
  ss    <- seqs[[k]]
  n     <- length(ss)
  big   <- DNAString(paste(c(rbind(as.character(ss),
                                   strrep("N", SPACER))), collapse = ""))
  blocklen <- WIN_LEN + SPACER
  for (i in seq_len(nrow(uniq))) {
    lo  <- lo_list[[uniq$Matrix_id[i]]]
    mv  <- matchPWM(lo, big, min.score = uniq$thr[i])
    st  <- start(mv); en <- end(mv)
    cov <- matrix(0, n, WIN_LEN)
    if (length(st)) {
      idx  <- (st - 1) %/% blocklen + 1                # which sequence
      offs <- (st - 1) %%  blocklen + 1                # offset within it
      offe <- offs + (en - st)
      keep <- offe <= WIN_LEN & idx <= n               # drop hits into the spacer
      ## Drop any match containing an ambiguous base. Biostrings assigns weight
      ## ZERO to a non-ACGT letter rather than a mismatch penalty, and zero is
      ## neutral against a log-odds matrix, so an N can carry a partial match
      ## over the threshold. Many of the matrices can reach their threshold
      ## with one N inside the match (the RBFOX matrix is not among them).
      ## Sscrofa11.1 is nearly gap-free (chromosome 1 carries 400 N in 274 Mb),
      ## so this almost never fires, but the guard costs nothing.
      if (any(keep)) {
        amb  <- alphabetFrequency(mv[keep], baseOnly = TRUE)[, "other"] > 0
        if (any(amb)) {
          keep[which(keep)[amb]] <- FALSE
          msg("    %s: dropped %d match(es) containing an ambiguous base",
              uniq$Matrix_id[i], sum(amb))
        }
      }
      if (any(keep)) {
        idx <- idx[keep]; offs <- offs[keep]; offe <- offe[keep]
        for (h in seq_along(idx)) cov[idx[h], offs[h]:offe[h]] <- 1
      }
    }
    sw <- sliding_mean(cov, cfg$win)
    kp <- keep_w[[k]]
    for (contrast in c("up", "dn")) {
      sel <- (if (contrast == "up") is_up | is_bg else is_dn | is_bg) & kp
      isa <- if (contrast == "up") is_up[sel] else is_dn[sel]
      tst <- hyper_p(sw[sel, , drop = FALSE], isa, cfg$min_events)
      n_a <- sum(isa); n_b <- sum(!isa)
      res[[length(res) + 1]] <- data.frame(
        window = wname, region = WINDOWS[[k]], contrast = contrast,
        matrix_id = uniq$Matrix_id[i], rbp = uniq$members[i], n_rbp = uniq$n_rbp[i],
        pos = seq_len(N_POS), p = tst$p, z = tst$z,
        ## how many events carry the motif here, which is what the test uses
        n_sig_with = tst$k_a, n_bg_with = tst$k_b,
        ## group sizes, carried so the 2x2 can be rebuilt downstream without
        ## back-computing it from the rounded percentages
        n_sig_total = n_a, n_bg_total = n_b,
        pct_sig = round(100 * tst$k_a / n_a, 2), pct_bg = round(100 * tst$k_b / n_b, 2),
        sparse = tst$sparse,
        ## mean coverage, kept for interpretation only
        mean_sig = colMeans(sw[(if (contrast == "up") is_up else is_dn) & kp, , drop = FALSE]),
        mean_bg  = colMeans(sw[is_bg & kp, , drop = FALSE]),
        stringsAsFactors = FALSE)
    }
  }
  msg("  %s done", wname)
}
out <- do.call(rbind, res)

## position relative to the splice site: negative = 5' of it
out$dist <- ifelse(EXON_FIRST[out$window],
                   out$pos - cfg$exon_len + cfg$win %/% 2,      # exon | intron
                   out$pos - cfg$intron_len + cfg$win %/% 2)    # intron | exon

## ------------------------------------------------------------- 6. output ----
pos_file <- file.path(cfg$outdir, sprintf("rna_map_positions_%s_%s%s.tsv",
                                          cfg$comparison, cfg$event_type, OUT_TAG))
write.table(out, pos_file, sep = "\t", quote = FALSE, row.names = FALSE)
msg("wrote %s (%d rows)", basename(pos_file), nrow(out))

## Inference is done on a NON-OVERLAPPING grid, one test every `win` bp.
## The 1 bp grid gives 251 windows per region that overlap by 49/50 and are
## nowhere near independent. Taking the minimum p across them and then
## correcting only across matrices treats a selected minimum as if it were a
## single test, which makes almost every motif look significant. The 1 bp grid
## is kept in the positions file and in the plots, the way rMAPS uses it, where
## the p-value trace is read as a shape rather than as a test.
inf_pos <- seq(1, N_POS, by = cfg$win)
agg <- out[out$pos %in% inf_pos,
           c("rbp","n_rbp","matrix_id","window","region","contrast","dist",
             "p","z","n_sig_with","n_bg_with","n_sig_total","n_bg_total",
             "pct_sig","pct_bg","sparse","mean_sig","mean_bg")]
names(agg)[names(agg) == "dist"] <- "pos_bp"
names(agg)[names(agg) == "p"]    <- "p_doubled"

## The p carried down from the scan is a two-sided hypergeometric p formed by
## doubling the smaller tail. That is a valid two-sided test and it is 1.6 to
## 2.0 times more conservative than Fisher's exact two-sided p, but it is NOT
## the number a reviewer gets from fisher.test on the same 2x2, which is the
## number the Methods name. So the inference grid is rescored properly here.
## Only the grid needs it (6 positions x 4 windows x 2 contrasts per matrix,
## 7,008 tests for the 146 ATtRACT matrices); the 1 bp grid keeps the cheap
## version because it is read as a shape and never corrected.
fisher_2x2 <- function(ka, na, kb, nb) {
  if (any(is.na(c(ka, na, kb, nb)))) return(NA_real_)
  stats::fisher.test(matrix(c(ka, na - ka, kb, nb - kb), nrow = 2))$p.value
}
agg$p <- vapply(seq_len(nrow(agg)), function(i)
  fisher_2x2(agg$n_sig_with[i], agg$n_sig_total[i],
             agg$n_bg_with[i],  agg$n_bg_total[i]), 0)
.ratio <- agg$p_doubled / agg$p
msg("  rescored the inference grid with fisher.test: the doubling convention was %.2f to %.2f times more conservative",
    min(.ratio, na.rm = TRUE), max(.ratio, na.rm = TRUE))

## Tests where fewer than min_events sequences carry the motif at all cannot
## say anything, whichever way they come out. Whether a test is sparse does not
## depend on the group labels, so dropping them before correcting is legitimate
## filtering and it stops them from spending the correction budget.
##
## The correction below runs over ALL 24 positions per matrix, exonic ones
## included, and is a diagnostic only. The FDR the manuscript reports is
## computed by rna_map_intronic.R over the 20 intronic positions, so the column
## is named fdr_all_positions and that script discards it.
agg$fdr_all_positions <- NA_real_
agg$fdr_all_positions[!agg$sparse] <- p.adjust(agg$p[!agg$sparse], "BH")
## matrices too short to reach the target p even on a perfect match keep a much
## higher hit rate, so mark them rather than let them pass unremarked
cap <- setNames(uniq$thr >= uniq$maxsc - 1e-9, uniq$Matrix_id)
agg$threshold_capped <- unname(cap[agg$matrix_id])
agg <- agg[order(agg$p), ]
msg("  inference grid: %d positions per window, %d tests", length(inf_pos), nrow(agg))
msg("  %d tests dropped as sparse (fewer than %d events carry the motif there); %d corrected",
    sum(agg$sparse), cfg$min_events, sum(!agg$sparse))
if (any(cap)) msg("  %d of %d matrices are too short to reach p=%.0e; flagged as threshold_capped",
                  sum(cap), length(cap), cfg$motif_pvalue)
sum_file <- file.path(cfg$outdir, sprintf("rna_map_summary_%s_%s%s.tsv",
                                          cfg$comparison, cfg$event_type, OUT_TAG))
write.table(agg, sum_file, sep = "\t", quote = FALSE, row.names = FALSE)
msg("wrote %s (%d rows)", basename(sum_file), nrow(agg))

## Global shift check. If the two sets differ in something that touches every
## motif, the median log ratio moves off zero and the individual hits are not
## motif-specific. This is the first thing to look at, before any RBP name.
## Median z is the right statistic here: scale-free, and centred on zero when
## the two sets differ only motif by motif. A log ratio of the mean coverages
## blows up wherever background coverage is near zero.
gl <- do.call(rbind, lapply(split(agg[!agg$sparse, ],
  list(agg$window[!agg$sparse], agg$contrast[!agg$sparse]), drop = TRUE),
  function(d) data.frame(window = d$window[1], contrast = d$contrast[1],
    n_tests = nrow(d), median_z = round(median(d$z, na.rm = TRUE), 3),
    frac_motifs_up = round(mean(d$pct_sig > d$pct_bg, na.rm = TRUE), 3),
    stringsAsFactors = FALSE)))
## a cell with only a handful of testable matrices cannot say anything about a
## global lean, so it is shown but excluded from the warning
gl$counts_for_warning <- gl$n_tests >= 20
msg("")
msg("global shift check (median_z near 0 and frac_motifs_up near 0.5 is what you want):")
print(gl, row.names = FALSE)
## 0.40 to 0.60 is the band. A warning only above |median_z| > 1 would say
## nothing about a clear shift where every cell sat at 0.36.
gw <- gl[gl$counts_for_warning, ]
if (nrow(gw) && (any(gw$frac_motifs_up < 0.40 | gw$frac_motifs_up > 0.60, na.rm = TRUE) ||
                 any(abs(gw$median_z) > 0.5, na.rm = TRUE)))
  msg(paste("  WARNING: the whole motif set leans one way, not individual motifs.",
            "\n  Something differs between the two event sets that touches every matrix,",
            "\n  so treat the named hits below as unexplained, not as RBP candidates."))

msg("")
msg("top 15 non-sparse tests by p:")
print(head(agg[!agg$sparse,
               c("rbp","window","contrast","pos_bp","n_sig_with","n_bg_with",
                 "pct_sig","pct_bg","p","fdr_all_positions")], 15), row.names = FALSE)
msg("")
msg("tests passing BH FDR < 0.05 over all 24 positions (diagnostic; the reported FDR comes from rna_map_intronic.R): %d of %d corrected, across %d matrices",
    sum(agg$fdr_all_positions < 0.05, na.rm = TRUE), sum(!agg$sparse),
    length(unique(agg$matrix_id[which(agg$fdr_all_positions < 0.05)])))

## Diagnostic PDF, one page per matrix passing the all-positions correction,
## else the ten strongest by p. A QC view of the 1 bp traces; nothing reads it.
sel_ids <- unique(agg$matrix_id[which(agg$fdr_all_positions < 0.05)])
if (!length(sel_ids)) sel_ids <- unique(agg$matrix_id)[seq_len(min(10, nrow(uniq)))]
pdf_file <- file.path(cfg$outdir, sprintf("rna_map_%s_%s%s.pdf", cfg$comparison, cfg$event_type, OUT_TAG))
pdf(pdf_file, width = 11, height = 5)
for (mid in sel_ids) {
  d <- out[out$matrix_id == mid, ]
  op <- par(mfrow = c(1, 4), mar = c(4, 4, 3, 1), oma = c(0, 0, 2, 0))
  for (k in names(WINDOWS)) {
    dd <- d[d$window == k, ]
    yl <- range(-log10(dd$p), na.rm = TRUE); yl[2] <- max(yl[2], 3)
    plot(NA, xlim = range(dd$dist), ylim = yl, xlab = sprintf("%s (bp)", WINDOWS[[k]]),
         ylab = "-log10 p", main = k)
    abline(v = 0, col = "grey70", lty = 2); abline(h = -log10(0.05), col = "grey70", lty = 3)
    for (cn in c("up","dn")) {
      z <- dd[dd$contrast == cn, ]
      lines(z$dist, -log10(z$p), col = ifelse(cn == "up", "#1b6ca8", "#c0392b"), lwd = 1.6)
    }
    if (k == "W1") legend("topleft",
                          c(sprintf("higher inclusion in %s", cfg$group1),
                            sprintf("higher inclusion in %s", cfg$group2)), bty = "n",
                          col = c("#1b6ca8","#c0392b"), lwd = 1.6, cex = 0.8)
  }
  mtext(sprintf("%s  (%s)", d$rbp[1], mid), outer = TRUE, font = 2)
  par(op)
}
invisible(dev.off())
msg("wrote %s (%d matrices)", basename(pdf_file), length(sel_ids))

rds_file <- file.path(cfg$outdir, sprintf("rna_map_%s_%s%s.rds", cfg$comparison, cfg$event_type, OUT_TAG))
saveRDS(list(cfg = cfg, motif_source = MOTIF_SOURCE_LABEL,
             motifs = uniq, summary = agg, events = table(ev$group)),
        rds_file)
msg("wrote %s", basename(rds_file))
msg("written to %s", normalizePath(cfg$outdir))
