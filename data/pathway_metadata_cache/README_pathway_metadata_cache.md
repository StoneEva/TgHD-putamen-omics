# Pathway metadata cache, as fetched for the manuscript

Five files, copied unchanged from `prot_RNA_multiomics_final/pathway_metadata/cache/`
as `05_pathway_metadata/pathway_metadata.Rmd` wrote them on 2026-02-18, for the
pathway IDs the GSEA held at that time. The manuscript metadata
(`master_pathway_metadata_260211_pathway_metadata_unified.rds`, built 2026-04-08) was
made from them.

- `kegg_metadata_raw.rds`, pig and human KEGG pathways, name, description and BRITE
  class from the KEGG REST API
- `go_bp_metadata_raw.rds` and `go_cc_metadata_raw.rds`, GO term names and
  definitions from GO.db
- `reactome_metadata_raw.rds`, Reactome pathway names from reactome.db
- `extended_metadata_raw.rds`, a list of three tables for the Hallmark, WikiPathways
  and MitoCarta sets, names derived from the set IDs

Each table also carries `Tested_In_Datasets` and a first-pass `Master_Theme` as of
February 2026. The script re-assigns the theme from the keyword table on every run.
`config.R` points `PATHWAY_META_CACHE_DIR` here. Why the cache is shipped rather than
fetched, and which pathways tested after February have no row in it, is in the main
README, section 4.7.
