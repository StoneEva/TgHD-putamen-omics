# Marker gene sets, as built for the manuscript

Three files, copied unchanged from `markers_sources/data/final/` as they were when the
figures and tables were made (built 2026-02-09 by `markers_to_GSEA_lists.Rmd`, immune
and compartment sets refreshed 2026-09-18 by the add-on scripts).

- `260209_marker_genesets.rds`, a named list of 73 character vectors of gene symbols
- `260209_marker_genesets_metadata.rds`, one row per set (set_name, category, tier,
  n_genes, description)
- `260209_marker_genesets.gmt`, the same sets in GMT format

`config.R` points `MARKER_SETS_RDS` and `MARKER_META_RDS` here. The scripts in
`03_markers/` rebuild the sets from the literature tables. Why a rebuild is not
byte-identical, and which genes move, is in the main README, section 4.5.
