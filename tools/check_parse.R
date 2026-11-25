# check_parse.R
#
# Parses every .R file and every R chunk of every .Rmd under scripts_public/ and
# reports syntax errors, duplicate chunk labels and unlabelled chunks. Run it from
# the project root or from scripts_public/ after any edit, before knitting.
#
#   Rscript scripts_public/tools/check_parse.R

suppressPackageStartupMessages(library(knitr))

root <- if (dir.exists("scripts_public")) "scripts_public" else "."
files <- list.files(root, pattern = "\\.(R|Rmd)$", recursive = TRUE, full.names = TRUE,
                    ignore.case = TRUE)
files <- files[!grepl("/exploratory/", files)]

problems <- 0L
for (f in files) {
  if (grepl("\\.Rmd$", f, ignore.case = TRUE)) {
    tmp <- tempfile(fileext = ".R")
    res <- tryCatch({
      knitr::purl(f, output = tmp, quiet = TRUE, documentation = 1L)
      parse(tmp)
      "ok"
    }, error = function(e) conditionMessage(e))
    txt <- readLines(f, warn = FALSE)
    labs <- sub("^```\\{r[ ,]*([^,}]*).*$", "\\1", grep("^```\\{r", txt, value = TRUE))
    labs <- trimws(labs)
    labs <- labs[!grepl("=", labs)]
    dups <- unique(labs[duplicated(labs) & nzchar(labs)])
    n_unlab <- sum(!nzchar(labs))
    if (!identical(res, "ok")) { problems <- problems + 1L; cat("PARSE ERROR", f, "\n  ", res, "\n") }
    if (length(dups)) { problems <- problems + 1L; cat("DUPLICATE LABELS", f, ":", paste(dups, collapse = ", "), "\n") }
    if (n_unlab) { problems <- problems + 1L; cat("UNLABELLED CHUNKS", f, ":", n_unlab, "\n") }
  } else {
    res <- tryCatch({ parse(f); "ok" }, error = function(e) conditionMessage(e))
    if (!identical(res, "ok")) { problems <- problems + 1L; cat("PARSE ERROR", f, "\n  ", res, "\n") }
  }
}
cat(length(files), "files checked,", problems, "problems.\n")
# Non-zero exit for Rscript. When sourced from the RStudio console the session stays open.
if (problems > 0 && !interactive()) quit(status = 1)
