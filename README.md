# TgHD minipig putamen, RNA-seq and proteomics analysis scripts

Analysis code behind the manuscript on the transgenic Huntington's disease minipig
(TgHD) putamen, RNA-seq and label-free proteomics at 4 and 7 to 8 years, with
alternative splicing (rMATS) and positional RNA-binding-protein motif maps.

This folder is the cleaned, runnable copy of the scripts that produced the figures and
supplementary tables. Every script sources `config.R` first, which finds the project
root and defines every folder. No script contains an absolute path, a person's name or
a date in its code. The pipeline is R (RMarkdown) from the count matrix to the panels and
tables, and Python for assembling the panels into figures.

Article: Age-dependent changes in the putamen transcriptome and proteome of a transgenic
minipig model of Huntington's disease (bioRxiv preprint 2026, journal version in review).
The data deposits are listed in the Data availability statement of the article.

To run the scripts, clone this repository into a folder named `scripts_public` inside
the project folder, because `config.R` looks for `scripts_public/` there.

```
git clone https://github.com/StoneEva/TgHD-putamen-omics scripts_public
```

## 1. Layout

```
scripts_public/
  config.R                  project root, folders, read_required(), save_panel()
  .here                     marker for here::here()
  requirements.txt          Python packages of the figure compilers
  tools/check_parse.R       parses every script, reports syntax errors and chunk labels
  tools/compare_outputs.R   snapshots the pipeline outputs and compares a re-run against them
  data/external/            external inputs that no script produces (see section 4)
  data/marker_genesets/     the marker gene sets as built for the manuscript (section 4.5)
  data/genesets/            KEGG and MSigDB gene-set tables as used for the manuscript (section 5)
  data/gsea_extended/       the extended GSEA run the manuscript used (section 4.6)
  data/pathway_metadata_cache/  the pathway names and classes as fetched for the manuscript (section 4.7)
  01_rnaseq_DE/             DESeq2 differential expression and gene annotation
  02_proteomics_DE/         limma differential abundance (Spectronaut v21 exports)
  03_markers/               literature marker database and the marker gene sets
  04_gsea/                  GSEA on every comparison, standard and extended collections
  05_pathway_metadata/      pathway names, classes and curated biology themes
  06_validation/            qPCR validation and RNA vs protein correlations
  07_rna_map/               positional RBP motif maps on rMATS events
  08_figures/               the five figure scripts and their shared helpers
  09_supp_tables/           Supplementary Tables S1 to S17
  10_compile/               Python compilers that assemble panels into figures
  exploratory/              chunks parked from the scripts, nothing downstream reads them
poster/                     (next to scripts_public/) poster and slim variants, not public
```

The scripts write into the project folder they live in, next to `scripts_public/`.
That folder is the project root. It holds `saved_objects/` (every intermediate R
object), `prot_RNA_multiomics_final/` (GSEA results and pathway metadata),
`markers_sources/` (the marker database), `manuscript_figures/` (every panel, figure and
table), `sources/` (raw inputs) and `results/` (validation csvs). `config.R` finds the
root through the environment variable `TGHD_ROOT`, or by walking up from the working
directory to the nearest `.here` marker. Set `TGHD_ROOT` when the scripts are run from
anywhere else.

## 2. Requirements

R 4.3 or newer with the packages below. Bioconductor packages are marked (B).

- Differential expression. DESeq2 (B), limma (B), biomaRt (B)
- Enrichment. clusterProfiler (B), ReactomePA (B), DOSE (B), enrichplot (B), pathview
  (B), msigdbr, org.Hs.eg.db (B), org.Ss.eg.db (B), GO.db (B), reactome.db (B),
  AnnotationDbi (B), KEGGREST (B)
- Sequence work (07_rna_map). Biostrings (B), GenomicRanges (B), Rsamtools (B), matrixStats
- Data handling. dplyr, tidyr, tibble, stringr, readr, readxl, purrr, openxlsx, writexl,
  here, knitr, rmarkdown
- Graphics. ggplot2, ggrepel, patchwork, scales, RColorBrewer, gridExtra, circlize,
  ComplexHeatmap (B), png

The versions used for the manuscript are in `results/session_info.txt` (written by
`01_rnaseq_DE/rnaseq_DE.Rmd`) and in Supplementary Table S14 (written by
`09_supp_tables/supp_tables.Rmd`).

Python 3.10 or newer for `10_compile/`, with the packages in `requirements.txt` (pypdf,
reportlab, Pillow) and a system Ghostscript 10.x (`gs` on Linux and macOS, `gswin64c.exe`
on Windows) for the submission PDFs. The panel-letter font Liberation Sans Bold ships in
`10_compile/fonts/` with its licence.

Network. Four scripts query a live service on their first run and save the result with
its download date, see section 5. Everything else runs offline.

## 3. Run order

Run from the project root (the folder that holds `scripts_public/`) or from
`scripts_public/` itself. Knit an Rmd with `rmarkdown::render("<path>")` or the Knit
button, run an R script with `Rscript <path>`. Every script stops with the name of the
producing script when an input is missing, so the order below is enforced.

| step | script | reads | writes |
|---|---|---|---|
| 1 | `01_rnaseq_DE/rnaseq_DE.Rmd` | `count_matrix_for_R_fixed.csv` (project root), Ensembl biomaRt | `saved_objects/results_*_annotated.rds` (six contrasts), `gene_annotations.rds`, `gene_lookup.rds`, `sample_metadata.rds`, `dds_*.rds`, `count_data_filtered.rds`, `results/session_info.txt` |
| 2 | `02_proteomics_DE/proteomics_DE.Rmd` | Spectronaut v21 reports in `sources/`, candidate tables in `spectronaut_graphs/` | `saved_objects/prot_*_results_*.rds`, `prot_log2_filtered_*.rds`, `prot_protein_annotation.rds`, `metadata_proteomics_complete.rds`, `outputs/csv`, `outputs/qc` |
| 3 | `03_markers/01_*.R` to `13_*.R`, then `90_merge_marker_tables.R`, `91_add_omics_and_summaries.R`, `markers_to_GSEA_lists.Rmd` | literature supplements in `markers_sources/data/raw/`, step 1 and 2 objects | `markers_sources/data/individual_tables/`, `data/merged/260205_*.rds`, `data/final/260209_marker_genesets.rds` and its metadata. The later steps read the shipped copy of the gene sets, not this rebuild (section 4.5). Details in `03_markers/README_markers.md` |
| 4a | `04_gsea/gsea_main.Rmd` | steps 1 to 3, Ensembl biomaRt (orthologs), KEGG REST, msigdbr | `prot_RNA_multiomics_final/saved_objects/gsea_results/` (`GSEA_master_results.rds`, `GSEA_master_results_ALL.rds`, `gsea_*_all.rds`, `gsea_custom_all.rds`), `ranked_lists/all_ranked_lists_human.rds` |
| 4b | `04_gsea/gsea_extended.Rmd` | the human ranked lists, `Human.MitoCarta3.0.xls`, msigdbr | `saved_objects/260210_GSEA_new3_all_gsea_results.rds` (`EXTENDED_GSEA_NESTED_BUILD`). The later steps read the shipped copy of the manuscript run, not this rebuild (section 4.6) |
| 4c | `Rscript scripts_public/04_gsea/rebuild_extended_gsea_master_v21.R` | `EXTENDED_GSEA_NESTED_BUILD` | `saved_objects/260210_GSEA_new3_all_results_master_v21.rds` (`EXTENDED_GSEA_FLAT_BUILD`). Compare against the shipped table with `compare_extended_flat.R`, see section 6. `recover_kegg_genesets_from_results.R` in the same folder is a one-off tool, section 5 |
| 5 | `05_pathway_metadata/pathway_metadata.Rmd` | `GSEA_master_results.rds`, `EXTENDED_GSEA_FLAT`, the shipped cache of section 4.7 (KEGG REST, GO.db and reactome.db only on a forced fetch) | `prot_RNA_multiomics_final/pathway_metadata/master_pathway_metadata_*.rds` (`PATHWAY_META_RDS`), per-database rds, the keyword table, one xlsx |
| 6 | `06_validation/validation_correlations.Rmd` | steps 1, 2, 4a, qPCR csvs in `sources/` and `2412_12pigs_7yo/` | `saved_objects/qpcr_validation_results.rds`, `qpcr_7yo_validation_results.rds`, `rna_prot_genelevel_correlation.rds`, `rna_prot_samplelevel_correlation.rds`, `rna_prot_pathway_nes_correlation.rds`, seven csvs in `results/` |
| 7 | `Rscript scripts_public/07_rna_map/run_all.R` | rMATS results, genome FASTA, motif databases in `sources/` | per-run folders under `splicing/`, `sources/rna_map_rbp.rds`, the Figure 7E, S17 and S18 panels |
| 8 | `08_figures/fig1_model_script.Rmd`, `fig2_MSN_synaptic.Rmd`, `fig3_mitochondrial_script.Rmd`, `fig4_immune_script.Rmd`, `fig5_splicing_DNArepair.Rmd`, in any order | steps 1 to 7, the external inputs of section 4 | panels under `manuscript_figures/<script>/output/`, main panels also in `manuscript_figures/final_figures/figures_main_v1/` |
| 9 | `09_supp_tables/supp_tables.Rmd` | everything above | `manuscript_figures/supp_tables/output/TableS1.xlsx` to `TableS17.xlsx` |
| 10 | `python scripts_public/10_compile/compile_manuscript_figures.py`, `compile_supplementary_figures.py`, then `compile_figures_NBD.py`, then `make_knit_figures_NBD.py` | the panel PNGs and PDFs | draft figures in `final_figures/main_figures_compilated_v2_draft/` and `supp_figures_compilated_v1_draft/`, submission PDFs in `main_figures_NBD/` and `supp_figures_NBD/`, the knit copies and size manifests |

Which manuscript figure each figure script draws is stated in the header of the
script, chunk by chunk. In short, `fig1` draws Figure 2 and S1 to S4 and S6, `fig2`
Figures 3 and 4 and S7 and S8, `fig3` Figure 5 and S9 to S11 and S13, `fig4` Figure 6
and S14, S15 and S20, `fig5` Figures 7 and 8 and S16 and S19 (Figure 7E, S17 and S18
come from `07_rna_map`). The panel set and panel order of every compiled figure live in
one place, `10_compile/compile_manuscript_figures.py` and
`compile_supplementary_figures.py`, and the submission route imports them from there.

`tools/check_parse.R` parses every script and reports syntax errors, duplicate chunk
labels and unlabelled chunks. Run it after any edit, before knitting.

```
Rscript scripts_public/tools/check_parse.R
```

The `exploratory/` folder holds chunks that were parked from the scripts (quality
control plots, overlap sets, data questions). Each file runs alone after the pipeline
stage it belongs to. Nothing in the manuscript reads them.

## 4. External inputs

Files that no script in the pipeline produces. The raw data of the study, downloads
from public databases, exports of web tools and tables prepared by hand. The scripts
read them from the folders below. `EXTERNAL_DIR` is `scripts_public/data/external/`
unless the environment variable `TGHD_EXTERNAL_DIR` points elsewhere. The step numbers
refer to section 3.

### 4.1 Raw data of the study

| file | folder | read by | what it is |
|---|---|---|---|
| `count_matrix_for_R_fixed.csv` | project root | 1 | gene by sample raw count matrix (Ensembl gene IDs). Sample names encode age, genotype and replicate (`X4yo_tg_1`) and are parsed by the script |
| `20260720_184838_Striatum_all_Report_v21.tsv` | `sources/` | 2 | Spectronaut v21 report, all samples (the `normall` run) |
| `20260720_191825_Striatum_8_years_Report_v21.tsv`, `20260718_171511_Pig_striatum_4yo_Report_v21.tsv` | `sources/` | 2 | Spectronaut v21 reports per age (the `agenorm` run) |
| `Pig_striatum_4yo_candidates.tsv`, `Striatum_8_years_candidates.tsv` | `spectronaut_graphs/` | 2 | Spectronaut candidate tables, used for the protein annotation |
| `240830_meansnoNA.csv` | `sources/` | 6 | qPCR means, 8-year cohort |
| `250124_7yo_rawdata_prelim.csv` | `2412_12pigs_7yo/` | 6 | qPCR raw data, 7-year validation cohort (final data despite the file name) |
| `Overview_of_project_samples_with_analyses_pig_database.xlsx` | `EXTERNAL_DIR` | 9 (S1) | sample overview exported from the pig database. Not shipped in this repository (internal database export); the published sample overview is Supplementary Table S1 of the article |
| `qPCR_primers_audit_filled.xlsx` | `EXTERNAL_DIR` | 9 (S17) | primer sequences, sheet `primers` |

### 4.2 Splicing (rMATS) results, produced by a separate pipeline

| file | folder | read by |
|---|---|---|
| `all_rmats_results.rds` | `sources/` (step 7) and `EXTERNAL_DIR/splicing/` (step 9, S9) | one object, two copies, keep them identical |
| `Sus_scrofa.Sscrofa11.1.dna.toplevel.fa` | `sources/` | 7 (the `.fai` index is built on first use) |
| `rmats_summary_table.csv` | `EXTERNAL_DIR/splicing/` | 9 (S9) |
| `250523_all_significant_events_by_splice_type.xlsx`, sheet `All_Significant_Events` | `EXTERNAL_DIR/splicing/` | fig5 (Figure 7A, 7B, S16), 9 (S9) |

### 4.3 Public databases, downloaded files

| file | folder | read by | source |
|---|---|---|---|
| `Human.MitoCarta3.0.xls` | `EXTERNAL_DIR` | 4b, fig3 | MitoCarta 3.0 (Broad Institute). Not shipped in this repository, download `Human.MitoCarta3.0.xls` from the MitoCarta 3.0 page of the Broad Institute into `data/external/` |
| `ATtRACT_db.txt` | `sources/` | 7 | ATtRACT RBP motif database |
| `motifs.meme` | `sources/` | 7 | MEME-format motif file used for the ATtRACT motifs |
| `cisbp_rna_sus_scrofa/` | `sources/` | 7 | CisBP-RNA, Sus scrofa archive. The archive unpacks into a folder named after the download time, rename it to `sources/cisbp_rna_sus_scrofa` (`CISBP_DIR` in `07_rna_map/rna_map_common.R`) |
| `ensembl_gene_id_to_name.tsv` | `sources/` | 7 | two columns, Ensembl gene ID and symbol, no header, required for every CisBP run |
| `Cell_marker_Mouse.xlsx` | `markers_sources/data/raw/databases/` | 3 (`12_cellmarker2.R`) | CellMarker 2.0 mouse table |
| `articles/Gokce2016/mmc7.xlsx`, `Gokce_2016_S7_TFs.xlsx`, `Gokce_2016_S2.xlsx` | `markers_sources/data/raw/` | 3 (`01_gokce2016.R`) | supplementary tables of Gokce et al. 2016 |
| `articles/Matsushima2023/Matsushima2023_S1.xlsx` | `markers_sources/data/raw/` | 3 (`05_matsushima2023.R`) | supplementary table S1 of Matsushima et al. 2023 |
| `articles/Malaya2021/Malaiya2021_S1.xlsx`, `Malaiya2021_S2.xlsx` | `markers_sources/data/raw/` | 3 (`06_malaiya2021.R`) | supplementary tables of Malaiya et al. 2021 (the folder is spelt `Malaya2021` on disk) |
| `hsa05016.xml`, `hsa05016.png` | `manuscript_figures/fig1_model/output/pathview_hd/` | fig1 (S6) | KEGG map files that pathview downloads on first use and reads from the folder afterwards |

### 4.4 Web-tool exports and hand-prepared tables

| file | folder | read by | what it is |
|---|---|---|---|
| `ChEA3_UP_DEGs_tgvswt8y_Integrated_meanRank.tsv`, `ChEA3_DOWN_DEGs_tgvswt8y_Integrated_meanRank.tsv` | `EXTERNAL_DIR` | fig4 (Figure 6 TF table, S20), 9 (S13) | ChEA3 web tool, integrated mean rank, run on the 8-year up- and down-regulated DEGs |
| `DUPLICATE_GENE_SYMBOLS_261003.csv` | `EXTERNAL_DIR` (shipped with this folder) | every figure script through `helpers/gene_symbol_dedup.R` | the preferred Ensembl ID for every gene symbol that maps to more than one ID, built from the annotation script's duplicate report and a manual review |

The literature marker tables that were typed from the main text of a paper (Stanley
2020, Martin 2019, Anderson 2023, Khakh 2025, Jurga 2020, Liddelow 2017, Saunders 2018,
Soto 2023, and the three pathway sets) live in the `03_markers/` scripts themselves, with
the PMID of the source.

### 4.5 The marker gene sets, shipped as built

`data/marker_genesets/` holds the 73 marker gene sets the manuscript used
(`260209_marker_genesets.rds`, its metadata and the GMT), and `MARKER_SETS_RDS` in
`config.R` points there. The GSEA (step 4a), the figure scripts and the tables read
this copy. The `03_markers/` scripts are the route that built it and still rebuild it
into `markers_sources/data/final/`.

The two are not byte-identical, and the reason is the Ensembl release. The marker
database was built in February 2026 against release 115. Whether a literature marker
counts as detected in the pig putamen, and how high it is expressed, comes from
matching gene symbols against the RNA-seq annotation, and that annotation was rebuilt
in June 2026 against release 116, where a few dozen pig genes carry a different symbol.
A rebuild of the sets on release 116 moves one gene in each of ten sets: FTH1 leaves
`Microglia_core`, `Microglia_standard`, `Homeostatic_Microglia_core` and
`Homeostatic_Microglia_standard` (PTPRC enters the two standard sets), TMEM88B leaves
`Oligodendrocyte_standard` and `_extended` (STMN4 and TCF12 enter), HOPX leaves
`Interneuron_all_extended` and `Chat_Interneuron_extended` (NT5DC3 enters the first),
TYW1 enters `D2_MSN_standard` and `_extended`, and CALN1 leaves `D2_MSN_extended`. Five
further sets keep their genes in a different order. Because four of the changed sets
feed Figures 3 and 6 and Supplementary Fig. S5, the sets are shipped as built rather
than rebuilt, and the `baseline_check` chunk of `markers_to_GSEA_lists.Rmd` prints
exactly this comparison after a rebuild.

Two details of the shipped copy are kept as published. The three Handley 2017 sets are
named `Urea_metabolism_*` in the shipped sets, while the source table in
`11_pathway_sets.R` now calls the panel `OVT73_sheep_panel` (its genes are the ones
assayed in the OVT73 sheep striatum, not urea cycle enzymes). And `n_genes` in the
metadata is the count before the base-set corrections for 20 sets, the gene count of
the set itself is the authority.

### 4.6 The extended GSEA run, shipped as run

`data/gsea_extended/` holds the extended GSEA (Hallmark, MitoCarta 3.0, WikiPathways)
the manuscript used, as the nested object `260210_GSEA_new3_all_gsea_results.rds`
(`EXTENDED_GSEA_NESTED`, one gseaResult per database and dataset, 7 MB) and the flat
table `260210_GSEA_new3_all_results_master_v21.rds` (`EXTENDED_GSEA_FLAT`, 8,849 rows).
The pathway metadata (step 5), Figures 2 to 5 and the supplementary tables read these
copies. `04_gsea/gsea_extended.Rmd` and `rebuild_extended_gsea_master_v21.R` are the
route that produced them and still build a new pair into `saved_objects/`
(`EXTENDED_GSEA_NESTED_BUILD`, `EXTENDED_GSEA_FLAT_BUILD`).

The reason for shipping the run is fgsea. Its permutation p values and the NES are
Monte Carlo estimates, and the manuscript run set no seed, so no re-run reproduces it
exactly even on identical inputs. The inputs are identical: the Hallmark and
WikiPathways gene sets stored inside the manuscript objects equal the msigdbr tables in
`data/genesets/` gene for gene, and MitoCarta is a shipped file. A re-run on 2026-11-24
matched the manuscript run row for row (same 8,849 pathways, same gene sets, same
leading edges in direction) with no NES identical to the last digit, p values moving by
up to a factor of 3.6 at the small end, and 104 pathways crossing FDR 0.05 in one
direction or the other (Hallmark 7, MitoCarta 14, WikiPathways 83), all of them with
adjusted p between 0.02 and 0.10 in both runs. The flat table rebuilt from the
manuscript's nested object equals the manuscript's flat table with no difference.
`gsea_extended.Rmd` now calls `set.seed(42)` before every `GSEA()` call, so its own
runs repeat exactly. To carry a new run through the pipeline, point
`EXTENDED_GSEA_NESTED` and `EXTENDED_GSEA_FLAT` in `config.R` at the `_BUILD` files.

### 4.7 The pathway metadata cache, shipped as fetched

`data/pathway_metadata_cache/` holds the five `*_raw.rds` tables of pathway names,
descriptions and classes that `05_pathway_metadata/pathway_metadata.Rmd` fetched from
the KEGG REST API, GO.db and reactome.db on 2026-02-18, for the pathway IDs the GSEA
held at that time. `PATHWAY_META_CACHE_DIR` in `config.R` points there and the script
reads these copies first. A fetch is made only when no copy exists or
`FORCE_REDOWNLOAD` is `TRUE` in the script's setup chunk, and it writes to
`PATHWAY_META_DIR/cache/`, never to the shipped folder.

Two things follow from the date. KEGG names and the GO and Reactome builds move on, so
a fresh fetch can give slightly different names and therefore a different
`Master_Theme` for a few pathways, which is why the fetch is shipped. And the GSEA was
re-run in July 2026 (Spectronaut v21 proteomics) while the manuscript metadata, built
on 2026-04-08 from this cache, was never refreshed for it. A pathway that entered the
results after February has no row in the metadata and is drawn as `Other` by the
figure scripts, and a few cached pathways are no longer tested. On every cache hit the
script compares the cached IDs with the current ones and prints the differences as a
warning that names the IDs. On the re-run of 2026-11-24 the pig KEGG table had 10
current IDs without metadata and 8 cached IDs no longer tested, in GSEA slots that no
figure reads.

## 5. Live queries and their dates

Four scripts reach a server. Each query is made once and saved, every later run reads
the saved copy, so the gene sets behind the figures are fixed files.

- Ensembl biomaRt (gene annotation in step 1, pig to human orthologs in step 4a). The
  release is `ENSEMBL_RELEASE` in the setup chunk of `01_rnaseq_DE/rnaseq_DE.Rmd` and
  `04_gsea/gsea_main.Rmd`, set to 116 (released 11 June 2026), the release the
  manuscript annotation was built against. With it the scripts connect to that
  release's archive host, and a re-run of step 1 reproduces the saved annotation and
  the six result tables exactly. `NA` would query the current release instead.
- KEGG REST (`clusterProfiler::download_KEGG`) and msigdbr (Hallmark, WikiPathways).
  `get_or_download()` in `config.R` reads a table named `genesets_<name>_<date>.rds`
  from `data/genesets/` (the shipped copies) or `saved_objects/` (downloads made on
  the machine), newest date first, and fetches it only when neither folder has one,
  saving the result in `saved_objects/` with the fetch date in its name and in the
  attribute `download_date`. The shipped copies are the tables the manuscript GSEA
  ran on. KEGG (`KEGG_hsa`, `KEGG_ssc`, 372 and 368 pathways) was fetched on
  2026-08-19 and is recovered from the `@geneSets` slot of the saved result objects
  by `04_gsea/recover_kegg_genesets_from_results.R`, since a fetch today has one
  pathway more and updated memberships. The msigdbr Hallmark and WikiPathways tables
  were fetched on 2026-11-24 with msigdbr 25.1.1 and reproduce the manuscript results
  exactly. To run on current KEGG or MSigDB, remove the file of that name from both
  folders.
- KEGG REST, GO.db and reactome.db pathway names in
  `05_pathway_metadata/pathway_metadata.Rmd`. The February 2026 fetch is shipped in
  `data/pathway_metadata_cache/` and read first (section 4.7). A forced fetch writes
  `*_raw.rds` to `PATHWAY_META_DIR/cache/`.
- pathview (Figure S6) downloads the hsa05016 map files on first use into
  `manuscript_figures/fig1_model/output/pathview_hd/` and reads them from there afterwards.

## 6. Reproducing the submitted figures and tables

Seeds. `04_gsea/gsea_main.Rmd` calls `set.seed(42)` before every GSEA call, so its
permutation p values repeat from run to run for the same inputs and package versions.
`04_gsea/gsea_extended.Rmd` now does the same. The manuscript's extended run was made
without a seed and is shipped as run (section 4.6). `07_rna_map` seeds each
run from its config (`seed = 42`). Every ranking in the figure scripts is a full sort
with ties broken by a second key.

Two things differ between runs by construction.

- The marker database stamps `date_added` and `merge_date` with `Sys.Date()`. Compare
  marker tables after dropping `date_added`, `date_modified` and `merge_date`.
- PDF and PNG files carry a creation timestamp. Compare rendered content, not bytes.
- ggrepel labels and jittered points are seeded since 2026-11-25 (section 6, known
  changes), so they no longer move between runs. Panels drawn before that date can
  differ from a re-run in label placement only.

Known changes against the figures and tables as first drawn. The cleanup fixed a
handful of defects. Each is listed, with the decision that accepted it, in the cleanup
log kept with the project (`Claude_cowork/script_audit_261026/CLEANUP_LOG.md`, not part
of this folder).

- Figure 2 pathview maps (S6) drop duplicated gene symbols before colouring (one
  Ensembl ID per symbol), and the volcano label pools are deduplicated the same way.
- No panel title or subtitle carries a typed count any more (Figure 2C, Figure 7C,
  Figure 8B). The S2 and S3 volcano titles carry a count because their captions say
  so, computed in the plotting chunk from the same objects that feed Tables S2 and S4
  (`deg_title()`, `prot_title()` in `fig1_model_script.Rmd`), never typed.
- Figure 3A labels its last row `DAM`.
- Figure 5A puts PPIF in the Import and Apoptosis category, and the glycolysis gene
  match is tighter.
- Figure 6 draws the DAM gene set from the code (18 genes), the comment and the vector
  agree.
- Table S5 lists every tested pathway with an explicit inclusion list of databases and
  gains a tested-versus-significant sheet. Table S6 treats a missing adjusted p as not
  significant. Table S12 grades curated genes by their curation confidence. Table S14
  no longer lists WGCNA. Table S15 is rebuilt from one GSEA object at one cutoff.
- The old `fig1_Kuba_top_pathways` stem is `fig1_panelE_top_KEGG_pathways`, and the
  three S6 pathview PNGs carry TgHD in their names.
- The RNA map reports the enrichment ratio from the counts,
  (n_sig_with / n_sig_total) / (n_bg_with / n_bg_total), where the original divided
  the two percentages after rounding them to two decimals. The ratio column of the
  bundle, of `rna_map_intronic_tests.tsv` and of the Table S10 Tests sheet moves in the
  third decimal, the markers and tiers of the panels do not. The all-positions BH
  column of the run summaries is `fdr_all_positions`.
- The four RNA-map panels (Figure 7E, S17, S18) are drawn with the manuscript theme
  of `08_figures/helpers/_common_theme.R`, like every other panel, where the
  submitted versions used `theme_classic`. Curves, markers and legends are the same,
  strips and panel borders differ.
- Figures 4A and 4B (and every other redundancy-reduced pathway panel) now prune
  GO ancestor terms as the rule in `08_figures/helpers/pathway_redundancy_utils.R`
  states. The submitted panels were drawn from pathway tables that held most GO
  terms twice per contrast (a dated table of a non-public script for Figures 4, 6,
  7 and 8, a metadata join on Pathway_ID alone for Figure 5), which defeated the
  rule's one-row test, so ancestor terms such as synapse organization or
  postsynaptic density stayed next to their significant children. Every figure
  script now builds its table from the GSEA objects with one row per pathway and
  contrast and joins the metadata on Pathway_ID and Organism, the ancestors go and
  the rows fill with more specific terms. NES and FDR of every shared row are the
  same. The double counting also inflated the GO share of the top-N rankings of
  S9 and S13.
- Figure 8A labels the Reactome term R-HSA-5693567 "HDR through HRR or single-strand
  annealing (SSA)" instead of its 74-character database name, which wrapped to two
  lines and doubled the panel height. The ID and the gene set are unchanged.
- Method subtitles are gone from the pathway panels and the two splicing panels
  (decision B1): "All databases, non-redundant", "KEGG + GO:BP, non-redundant",
  "Selected pathways, non-redundant", "KEGG + GO:BP + Reactome, non-redundant",
  "MitoCarta 3.0", "(FDR < 0.05)", "Top 10 by significant events",
  "over-representation, directionless". The captions carry the method. Subtitles
  that explain an axis or a colour stay.
- The S1 PCA and the two qPCR validation panels no longer print sample sizes in
  their subtitles (B3), the captions state them.
- Supplementary table sheet names and legends say TgHD where they said TG (B2):
  S2 sheets `4yo_TgHDvsWT`, `8yo_TgHDvsWT`, `All_TgHDvsWT`, `TgHD_Progression`, S4
  sheets `4yo_TgHDvsWT`, `8yo_TgHDvsWT`, `Old_TgHDvsWT`, the S13 ChEA3 legend, the S16
  overview. Genotype values in data columns stay `TG` and `WT`.
- Table S8 Set_Overview reports the size of each shipped set (`lengths()` of the
  gene-set list) instead of the metadata's n_genes, which was stale for 20 sets.
- S9 and S19 are compiled from the redundancy-reduced (`_clustered`) all-database
  and splicing panels, like S14 (Eva, 2026-11-25). `compile_supplementary_figures.py`
  keys `mito_alldb`, `splice_all` and `splice_main` point at the `_clustered.png`
  twins, the plain panels are still written as by-products. S9 keeps the five
  database tags; the two S19 panels print no tag, the duplicated names were GO
  ancestors and are pruned.
- ggrepel labels (fig1) and the jittered points of the marker box plots (fig2) are
  seeded (`seed = 42`), so two runs place them identically. The submitted placements
  came from unseeded runs and are not reproduced.
- The pathway metadata applies two manual overrides added to the script on
  2026-05-07 and never run before the submission: KEGG 04261 Adrenergic signaling in
  cardiomyocytes is Cardiovascular_Muscle (was Synaptic_Transmission) and GO:0008630
  intrinsic apoptotic signaling pathway in response to DNA damage is
  Cell_Cycle_DNA_Repair (was Cell_Death_Stress), in pig and human. Neither counts as
  HD relevant any more, so they leave the theme panels of the figures that showed
  them.

The extended GSEA flat table is rebuilt by
`04_gsea/rebuild_extended_gsea_master_v21.R` from a nested object
(`EXTENDED_GSEA_NESTED_BUILD` to `EXTENDED_GSEA_FLAT_BUILD`). The file the figures were
first made from came from a non-public script. Run on the manuscript's nested object,
the rebuild reproduces that file with no difference (checked 2026-11-24). Compare any
two flat tables with

```
Rscript scripts_public/04_gsea/compare_extended_flat.R <old.rds> <new.rds>
```

which prints every difference and exits non-zero if there is one.

Checking a re-run. `tools/compare_outputs.R` does the comparison described above.
Before the first re-knit from `scripts_public/`, snapshot every output folder of the
pipeline into one baseline folder outside the project (or with `_baseline` in its name).

```
Rscript scripts_public/tools/compare_outputs.R snapshot <baseline_dir>
```

After the re-knits, compare the project against the baseline. PNGs are compared pixel
by pixel, csv and tsv byte by byte, xlsx sheet by sheet, PDFs rendered (with pdftools),
rds objects with `identical()` and then element by element with the date-stamp columns
dropped. The report is a TSV, one row per file, and the exit status is 1 when any file
differs. `--only <regex>` restricts the run to one script's outputs, the header of the
script lists the folders of each.

```
Rscript scripts_public/tools/compare_outputs.R compare <baseline_dir>
Rscript scripts_public/tools/compare_outputs.R compare <baseline_dir> --only "manuscript_figures/fig3"
```

Files the baseline has and the re-run did not write are reported as MISSING. Most of
them are the by-products the cleanup stopped writing (they are listed in the cleanup
log), so MISSING is checked against that list, not treated as a failure.

Stale files. The cleaned scripts write fewer files than the originals did. Files in
`manuscript_figures/final_figures/figures_main_v1/` that no cleaned script writes any
more are listed in the cleanup log and are removed by hand. The compilers read the
panels they need by name, so a stale file does no harm until it is deleted.

## 7. Conventions in the code

- Every input is read with `read_required(path, producer = "<script>")`. A missing
  file stops the run and names the script that writes it. There are no silent skips,
  no `tryCatch` that returns `NULL`, no `if (file.exists())` with an empty branch.
- `config.R` pins `intersect`, `setdiff` and `union` to base R and the six common verbs
  to dplyr, so the scripts behave the same whether or not `conflicted` or Biostrings
  is attached.
- One Ensembl ID per gene symbol. Wherever a figure selects genes by symbol,
  `drop_duplicate_symbol_copies()` (`08_figures/helpers/gene_symbol_dedup.R`) is applied
  first, using `DUPLICATE_GENE_SYMBOLS_261003.csv`.
- GSEA runs with `pvalueCutoff = 1`, so the denominators (every tested set) exist. The
  0.05 cutoff is applied afterwards, and the figure scripts restate it where it matters.
- Dated file names (`260205_`, `260209_`, `260210_`, `260211_`, `261003_`) are the day
  an object was first built, not a version. Several scripts share each name, so they
  stay.
- The figure scripts keep their working names (`fig1` to `fig5`) and panel letters
  (A to F). The manuscript figure and panel each one draws is given in the header of
  the script and in the chunk that draws it.
- Shared plotting code lives in `08_figures/helpers/`, sourced in this order.
  `_common_theme.R`, `dot_heatmap_aesthetics.R`, `gsea_dot_heatmap_utils.R`,
  `heatmap_save_utils.R`, `gene_symbol_dedup.R`, `pathway_redundancy_utils.R`.

## 8. What is not in this folder

- The rMATS splicing pipeline, the Spectronaut processing and the RNA-seq read
  alignment and counting. Their outputs are the external inputs of section 4.
- The multi-omics visualisation script that wrote the first annotated GSEA master.
  The figure scripts rebuild that table from the public objects
  (`GSEA_master_results.rds`, `EXTENDED_GSEA_FLAT`, `PATHWAY_META_RDS`).
- The poster script (`poster/`, next to this folder), which draws top-10 and slim
  variants of the manuscript panels for a conference poster.
- Working scripts that were superseded before submission.

## 9. Licence

The code is released under the MIT licence, see `LICENSE`. The fonts in `10_compile/fonts/`
keep their own licence (SIL Open Font License 1.1).
