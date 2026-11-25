# 03_markers, the literature marker database

The scripts in this folder build the striatal cell-type and pathway marker database
behind the custom marker gene sets (Fig 2A1, 2E, 3D, Fig 4 marker panels, Table S6)
and the Table S8 provenance sheets. Each literature source has its own short script
that writes one table per source into `markers_sources/data/individual_tables/`. The
merge reads those CSVs, standardises the taxonomy, and the omics step adds the pig
detection flags. Every script sources `config.R` first and then `00_marker_schema.R`.
Paths are built from `MARKERS_DIR` (`<project root>/markers_sources`), so the scripts
run from the project root or from `scripts_public/`.

## Run order

1. `00_marker_schema.R` is sourced by every other script, it is not run on its own.
2. `01_gokce2016.R` to `13_soto2023.R`, in any order. Each writes its own
   `data/individual_tables/<stem>.rds` and `.csv`.
3. `90_merge_marker_tables.R`. Checks the folder against `MARKER_TABLE_MANIFEST`
   (21 tables) and stops if a table is missing or an extra CSV is present, then writes
   `data/merged/260205_markers_merged_comprehensive.rds` and `260205_gene_summary.rds`.
4. `91_add_omics_and_summaries.R`. Needs `saved_objects/results_8yo_annotated.rds`
   and `saved_objects/prot_8yo_results_age_normalized.rds`. Writes
   `data/merged/260205_markers_with_omics.rds` and `260205_gene_summary_with_omics.rds`.
5. `markers_to_GSEA_lists.Rmd` turns the database into the marker gene sets in
   `data/final/`.

The gene sets the manuscript used are shipped in `scripts_public/data/marker_genesets/`
and that is the copy GSEA, the figures and the tables read (`MARKER_SETS_RDS` in
config.R). Step 4 matches gene symbols against the RNA-seq annotation, so a rebuild on
a different Ensembl release than the one the database was built with (115) moves a
handful of genes. The main README, section 4.5, lists them.

The `260205_` prefix in the merged file names is the day the database was first built,
not a version. Six other scripts read these names, so they are kept.

## Raw inputs each source script reads

| script | raw input (under `markers_sources/data/raw/`) |
|---|---|
| 01_gokce2016.R | `articles/Gokce2016/mmc7.xlsx` (Table S6), `articles/Gokce2016/Gokce_2016_S7_TFs.xlsx` (Table S7, 14 sheets), `articles/Gokce2016/Gokce_2016_S2.xlsx` (Table S2) |
| 02_stanley2020.R | none, hand-typed from the main text |
| 03_martin2019.R | none, hand-typed |
| 04_anderson2023.R | none, hand-typed |
| 05_matsushima2023.R | `articles/Matsushima2023/Matsushima2023_S1.xlsx` (sheets "Curated markers" and "O-D2 markers") |
| 06_malaiya2021.R | `articles/Malaya2021/Malaiya2021_S1.xlsx` (sheet "Marker Genes"), `articles/Malaya2021/Malaiya2021_S2.xlsx` (sheet "GENIE3"). The folder is spelt `Malaya2021` on disk. |
| 07_khakh2025.R | none, hand-typed |
| 08_jurga2020.R | none, hand-typed |
| 09_liddelow2017.R | none, hand-typed |
| 10_saunders2018.R | none, hand-typed |
| 11_pathway_sets.R | none, hand-typed (three tables) |
| 12_cellmarker2.R | `databases/Cell_marker_Mouse.xlsx` (sheet "mouse"), the CellMarker 2.0 download used in January 2026. Writes an intermediate `databases/cellmarker_striatal_comprehensive.csv` that it reads back itself. |
| 13_soto2023.R | none, hand-typed |

The literature supplements are not produced by any script. They are shipped in
`data/external/` or re-downloaded from the papers, see the top-level README.

## Tables in the database (MARKER_TABLE_MANIFEST)

gokce2016_main, gokce2016_S6_MSN_subtypes, gokce2016_S7_transcription_factors,
gokce2016_S2_top50_celltype_markers, stanley2020_main, martin2019_main,
anderson2023_main, matsushima2023_main_text_manual, matsushima2023_supplementary,
malaiya2021_main_text_manual, malaiya2021_s1_marker_genes, malaiya2021_s2_genie3_tfs,
khakh2025_main, jurga2020_main_corrected, Liddelow2017_reactive_astrocytes,
saunders2018_main, handley2017_urea_metabolism, hsp_stress_response_proteostasis,
dna_repair_somatic_expansion, cellmarker2_striatal_comprehensive, soto2023_main.

Three of them (malaiya2021_s2_genie3_tfs, khakh2025_main, soto2023_main) are loaded
into the database and counted in `n_source_tables` but excluded again from the gene
sets by `markers_to_GSEA_lists.Rmd`.

## Notes

* `date_added` and `merge_date` are `Sys.Date()` stamps, so no two runs are byte
  identical. Compare outputs after dropping `date_added`, `date_modified`, `merge_date`.
* Three PMID constants are marked `PMID_TO_CONFIRM` in `03_martin2019.R`,
  `05_matsushima2023.R` and `07_khakh2025.R`. The values were looked up during the
  cleanup (Martin, Matsushima) or left NA (Khakh) and need a check against the papers.
* `13_soto2023.R` was recovered from a saved copy of the source file, see its header.
