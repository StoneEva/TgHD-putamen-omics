## Disease progression: TgHD 4 y vs TgHD 8 y, ATtRACT motifs.
## --b1 is the first-named group, so a POSITIVE IncLevelDifference means higher
## inclusion in TgHD 4y; the "up" group is the exons losing inclusion in TgHD 8y.
cfg <- list(
  comparison   = "tg4yo_vs_tg8yo",
  group1       = "TgHD 4y",
  group2       = "TgHD 8y",
  motif_source = "attract",
  genome_mode  = "faidx",
  outdir       = "splicing/rna_map_out_tg_aging"
)
