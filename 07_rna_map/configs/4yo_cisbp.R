## TgHD vs WT at 4 years, CisBP-RNA Sus scrofa motifs. The same analysis as 4yo.R
## with the motif database swapped; files carry a _cisbp suffix beside the ATtRACT twin.
cfg <- list(
  comparison       = "wt4yo_vs_tg4yo",
  group1           = "WT 4y",
  group2           = "TgHD 4y",
  motif_source     = "cisbp",
  cisbp_dir        = CISBP_DIR,
  cisbp_allow_jple = TRUE,
  genome_mode      = "faidx",
  outdir           = "splicing/rna_map_out_4yo"
)
