## Ageing control: WT 4 y vs WT 8 y, ATtRACT motifs.
## --b1 is the first-named group, so a POSITIVE IncLevelDifference means higher
## inclusion in WT 4y; the "up" group is the exons losing inclusion in WT 8y.
cfg <- list(
  comparison   = "wt4yo_vs_wt8yo",
  group1       = "WT 4y",
  group2       = "WT 8y",
  motif_source = "attract",
  genome_mode  = "faidx",
  outdir       = "splicing/rna_map_out_wt_aging"
)
