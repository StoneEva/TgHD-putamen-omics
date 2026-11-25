## ---------------------------------------------------------------------------
## run_all.R -- the whole positional RNA-map pipeline in one command.
##
## Runs rna_map.R for every comparison and both motif databases, each in its
## OWN R process, then rna_map_families.R, rna_map_intronic.R and
## rna_map_figures.R in that order. Stops at the first failure.
##
## Why separate processes: source()ing rna_map.R several times in one session
## leaves roughly 250 MB of objects behind per run (the rMATS object alone is
## 183 MB) and nothing frees them in between, so the third run sits on top of
## the first two and the session dies. Launching a process per config hands all
## of it back to the operating system each time.
##
## Why it can be re-run: a config whose output is already current is skipped, so
## if R falls over on run six you just source this again and it picks up at six.
## Set FORCE <- TRUE to redo everything.
##
## Run from the project root (the folder that holds sources/ and splicing/):
##   Rscript scripts_public/07_rna_map/run_all.R
##   source("scripts_public/07_rna_map/run_all.R")     # from the project .Rproj
## ---------------------------------------------------------------------------

## Shared configuration. Finds the project root and defines every folder.
.config <- c("config.R", "../config.R", "../../config.R", "scripts_public/config.R")
.config <- .config[file.exists(.config)][1]
if (is.na(.config)) stop("config.R not found. Run from the project root or from scripts_public/.")
source(.config)

source(file.path(BASE_DIR, "scripts_public", "07_rna_map", "rna_map_common.R"))

FORCE <- FALSE

## ---------------------------------------------------------------- locate ----
SCRIPT_DIR    <- RNA_MAP_DIR
ANALYSIS_ROOT <- BASE_DIR
MAIN_SCRIPT   <- RNA_MAP_MAIN_SCRIPT
stopifnot_msg(file.exists(MAIN_SCRIPT) && dir.exists(RNA_MAP_CONFIG_DIR),
  paste0("rna_map.R and configs/ not found under ", SCRIPT_DIR))
cat("scripts:       ", SCRIPT_DIR, "\n", sep = "")
cat("analysis root: ", ANALYSIS_ROOT, "\n", sep = "")

## ATtRACT first, then the CisBP twins. Both sets write into the same output
## folders; the CisBP files carry a _cisbp suffix, so nothing is overwritten and
## the two sit side by side for comparison.
CONFIG_NAMES <- c(
  "8yo.R",              # the reference comparison
  "tg_aging.R",
  "wt_aging.R",
  "4yo.R",
  "8yo_cisbp.R",
  "tg_aging_cisbp.R",
  "wt_aging_cisbp.R",
  "4yo_cisbp.R"
)
configs <- file.path(RNA_MAP_CONFIG_DIR, CONFIG_NAMES)

rscript <- file.path(R.home("bin"),
                     if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
stopifnot(file.exists(rscript), file.exists(MAIN_SCRIPT))
missing <- configs[!file.exists(configs)]
if (length(missing))
  stop("these config files are missing from ", RNA_MAP_CONFIG_DIR, ":\n  ",
       paste(basename(missing), collapse = "\n  "), call. = FALSE)

`%||%` <- function(a, b) if (is.null(a)) b else a

## Work out where a config will write, so a finished run can be skipped without
## starting R. A relative outdir resolves against the analysis root, exactly as
## rna_map.R resolves it. The tag must mirror OUT_TAG in rna_map.R. A config
## that does not parse stops the driver here, before any run starts.
expected_output <- function(f) {
  e <- new.env(); sys.source(f, envir = e)
  cfg <- e$cfg
  tag <- if (identical(cfg$motif_source, "cisbp")) "_cisbp" else ""
  out <- cfg$outdir
  if (!grepl("^(/|~|[A-Za-z]:[/\\\\])", out)) out <- file.path(ANALYSIS_ROOT, out)
  file.path(out, sprintf("rna_map_summary_%s_%s%s.tsv",
                         cfg$comparison, cfg$event_type %||% "SE", tag))
}

## An output file counts as done only if the CURRENT script wrote it. The
## column test rejects tables from older versions of rna_map.R (no n_sig_total,
## no fdr_all_positions). The timestamp test rejects anything older than
## rna_map.R or than its own config, because either change can move the numbers.
is_current <- function(path, config) {
  if (!file.exists(path)) return(FALSE)
  h <- tryCatch(readLines(path, n = 1L, warn = FALSE), error = function(e) "")
  if (!length(h) || !nzchar(h[1])) return(FALSE)
  if (!all(c("n_sig_total", "n_bg_total", "fdr_all_positions") %in% strsplit(h[1], "\t")[[1]]))
    return(FALSE)
  file.mtime(path) > max(file.mtime(MAIN_SCRIPT), file.mtime(config))
}

t0 <- Sys.time(); done <- skipped <- failed <- character()

for (f in configs) {
  nm     <- basename(f)
  target <- expected_output(f)
  if (!FORCE && is_current(target, f)) {
    cat(sprintf("\n[skip] %-22s already current: %s\n", nm, basename(target)))
    skipped <- c(skipped, nm)
    next
  }
  if (file.exists(target) && !is_current(target, f))
    cat(sprintf("\n[stale] %s is older than rna_map.R or its config, re-running\n",
                basename(target)))
  cat(sprintf("\n[run] %s\n", nm))
  ts     <- Sys.time()
  status <- system2(rscript, c(shQuote(MAIN_SCRIPT), shQuote(f)))
  el     <- round(as.numeric(difftime(Sys.time(), ts, units = "mins")), 1)
  if (status != 0) {
    cat(sprintf("\n>>> %s exited with status %d after %.1f min.\n", nm, status, el))
    cat(">>> Stopping here so the failure is not buried. Fix it, then source\n")
    cat(">>> this script again: the runs that already finished will be skipped.\n")
    failed <- c(failed, nm)
    break
  }
  cat(sprintf("\n[done] %s in %.1f min\n", nm, el))
  done <- c(done, nm)
}

cat(sprintf("\nfinished %d, skipped %d, failed %d, total %.1f min\n",
            length(done), length(skipped), length(failed),
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))
if (length(failed))
  stop("rna_map.R failed for: ", paste(failed, collapse = ", "), call. = FALSE)

## --------------------------------------------------------------------------
## The three steps after the scans, each in its own process, each fatal if it
## fails. Families are re-derived from whatever is now on disk, because the
## figure groups and selects its rows by motif family and the family tables
## must never be older than the summary tables they describe. The intronic
## step computes the reported FDR and writes the bundle; the figure step draws
## the four fig7_rna_map panels from it.
## --------------------------------------------------------------------------
run_step <- function(script) {
  f <- file.path(SCRIPT_DIR, script)
  stopifnot_msg(file.exists(f), paste0(script, " is missing from ", SCRIPT_DIR))
  cat(sprintf("\n[run] %s\n", script))
  st <- system2(rscript, shQuote(f))
  stopifnot_msg(st == 0L, sprintf("%s exited with status %d", script, st))
  cat(sprintf("[done] %s\n", script))
}
run_step("rna_map_families.R")
run_step("rna_map_intronic.R")
run_step("rna_map_figures.R")

cat("\nall ", length(configs), " runs are present, families, intronic tests and figures",
    " are written.\n",
    "Next: the supplementary tables script reads sources/rna_map_rbp.rds for",
    " Table S10,\nand the compile scripts read the fig7_rna_map_* panels.\n", sep = "")
