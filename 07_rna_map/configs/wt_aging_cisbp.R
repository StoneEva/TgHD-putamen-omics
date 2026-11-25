## Ageing control: WT 4 y vs WT 8 y, CisBP-RNA Sus scrofa motifs. The same analysis
## as wt_aging.R with the motif database swapped; files carry a _cisbp suffix.
cfg <- list(
  comparison       = "wt4yo_vs_wt8yo",
  group1           = "WT 4y",
  group2           = "WT 8y",
  motif_source     = "cisbp",
  cisbp_dir        = CISBP_DIR,
  cisbp_allow_jple = TRUE,
  genome_mode      = "faidx",
  outdir           = "splicing/rna_map_out_wt_aging"
)
