## TgHD vs WT at 4 years, ATtRACT motifs.
## --b1 is the first-named group, so a POSITIVE IncLevelDifference means higher
## inclusion in WT 4y; the "up" group is the exons losing inclusion in TgHD 4y.
cfg <- list(
  comparison   = "wt4yo_vs_tg4yo",
  group1       = "WT 4y",
  group2       = "TgHD 4y",
  motif_source = "attract",
  genome_mode  = "faidx",
  outdir       = "splicing/rna_map_out_4yo"
)
