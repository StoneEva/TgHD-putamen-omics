# Extended GSEA, the run the manuscript used

Two files, copied unchanged from `saved_objects/` as they were when the figures and
tables were made (run 2026-07-20 by `04_gsea/gsea_extended.Rmd`, flattened
2026-08-31).

- `260210_GSEA_new3_all_gsea_results.rds`, a nested list keyed by database (`hallmark`,
  `mitocarta`, `wikipathways`) and then by dataset id, one clusterProfiler gseaResult
  per entry, every tested set kept (`pvalueCutoff = 1`)
- `260210_GSEA_new3_all_results_master_v21.rds`, the same results as one table of
  8,849 rows and 13 columns (Database, Omics, Normalization, Comparison, Dataset, ID,
  Description, NES, pvalue, p.adjust, setSize, enrichmentScore, leading_edge)

`config.R` points `EXTENDED_GSEA_NESTED` and `EXTENDED_GSEA_FLAT` here, and the
pathway metadata, Figures 2 to 5 and the supplementary tables read these copies.
`04_gsea/gsea_extended.Rmd` and `rebuild_extended_gsea_master_v21.R` rebuild the pair
into `saved_objects/`. Why a rebuild is not identical (fgsea's permutation estimates,
the manuscript run unseeded) and how far it moves (104 of 8,849 results cross FDR 0.05)
is in the main README, section 4.6.
