## TgHD vs WT at 8 years, CisBP-RNA Sus scrofa motifs. The same analysis as 8yo.R
## with the motif database swapped; files carry a _cisbp suffix beside the ATtRACT twin.
cfg <- list(
  comparison       = "wt8yo_vs_tg8yo",
  group1           = "WT 8y",
  group2           = "TgHD 8y",
  motif_source     = "cisbp",
  cisbp_dir        = CISBP_DIR,
  cisbp_allow_jple = TRUE,
  genome_mode      = "faidx",
  outdir           = "splicing/rna_map_out"
)
