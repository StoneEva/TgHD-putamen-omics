## TgHD vs WT at 8 years, ATtRACT motifs. The reference run.
## --b1 = 8yo_wt_1..3, --b2 = 8yo_tg_1..3, so a POSITIVE IncLevelDifference
## means higher inclusion in WT, i.e. the exon is more often SKIPPED in TgHD.
cfg <- list(
  comparison   = "wt8yo_vs_tg8yo",
  group1       = "WT 8y",
  group2       = "TgHD 8y",
  motif_source = "attract",
  genome_mode  = "faidx",
  outdir       = "splicing/rna_map_out"
)
