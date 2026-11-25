## Disease progression: TgHD 4 y vs TgHD 8 y, CisBP-RNA Sus scrofa motifs. The same
## analysis as tg_aging.R with the motif database swapped; files carry a _cisbp suffix.
cfg <- list(
  comparison       = "tg4yo_vs_tg8yo",
  group1           = "TgHD 4y",
  group2           = "TgHD 8y",
  motif_source     = "cisbp",
  cisbp_dir        = CISBP_DIR,
  cisbp_allow_jple = TRUE,
  genome_mode      = "faidx",
  outdir           = "splicing/rna_map_out_tg_aging"
)
