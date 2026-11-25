#!/usr/bin/env python3
"""
compile_supplementary_figures.py

Draft compilation of the supplementary figures. Companion to
compile_manuscript_figures.py, which builds the main ones. The two are separate
on purpose, so re-running one never touches the other. compile_figures_NBD.py
imports SP, FIGURES and NO_LETTERS from this file for the submission PDFs, so
the panel set and the panel order of every supplementary figure live here and
only here.

WHY THE LAYOUT MODEL DIFFERS FROM THE MAIN COMPILER
The main figures use a COLUMNS model with a fixed height, because their panels
are meant to be compared side by side and the columns must align. Supplementary
panels are scattered in shape, from wide external image strips to a 1680x4635 px
dot heatmap. Scaling those to a fixed height produced 34-inch-wide figures. So here
a figure is a list of ROWS, and the whole assembly is scaled once to fit inside
a page-shaped box. A wide figure is limited by width, a tall one by height.

Panel letters are drawn only when a figure has more than one panel, in one size
for every figure, in a white band above each row.

Sources are NOT copied into one folder. Each panel is looked up where its script
wrote it, so a re-run of any figure script is picked up automatically.

Outputs. Figure_Sn.png and Figure_Sn.pdf at 300 dpi in
manuscript_figures/final_figures/supp_figures_compilated_v1_draft/, plus
supp_figure_sizes.csv, which the supplementary Rmd reads to size each figure.
Figures no longer built are moved into _superseded/ there.

Run:  python compile_supplementary_figures.py    (on Windows also: py compile_supplementary_figures.py)
The project root is found from this file's location, or from the environment
variable TGHD_ROOT. A missing panel skips its figure, and the run ends with a
non-zero exit after every figure has been tried.
"""

import os

from PIL import Image, ImageDraw

from compile_common import (BASE, FINAL, GUTTER, MARGIN, FONT_PATH, PanelError,
                            load_font, draw_letter, load_png, prune_stale,
                            report_stale, write_sizes, finish)

OUT = os.path.join(FINAL, "supp_figures_compilated_v1_draft")

MAX_W = 3000       # px, about 10 in at 300 dpi
MAX_H = 3600       # px, about 12 in at 300 dpi
LETTER_PT = 90     # panel letter size, px, one size for every supplementary figure
LETTER_BAND = int(LETTER_PT * 1.15)   # px, height of the white band above each row

# Every built figure records its pixel size here, written out as the manifest.
SIZES = []

# --- source folders, relative to the project root -----------------------------
M   = "manuscript_figures"
F1O = M + "/fig1_model/output"
F1F = M + "/fig1_model/final_graphs1"
F2O = M + "/fig2_MSN_synaptic/output"
F3O = M + "/fig3_mitochondrial/output"
F3D = M + "/fig3_mitochondrial/from_David"      # external input, see dna_status below
F4O = M + "/fig4_neuroinflammation/output"
F5  = M + "/fig5_splicing_DNArepair"            # the RNA map PNGs sit here, not in output/
F5O = F5 + "/output"

# --- which file for each supplementary panel ----------------------------------
# Values are paths relative to the project root, with extension. The PNG is read
# here, compile_figures_NBD.py prefers the PDF twin next to it where one exists.
SP = {
    "pca":         F1O + "/fig1_supp_PCA_combined.png",
    "volc_rna":    F1F + "/fig1_supp_volcano_all_comparisons.png",
    "volc_prot":   F1F + "/fig1_supp_prot_volcano_agenorm.png",
    "qpcr8":       F1O + "/fig1_supp_validation_qPCR.png",
    "qpcr7":       F1O + "/fig1_supp_validation_qPCR_7yo.png",
    "nescorr":     F1O + "/fig1_supp_validation_NES.png",
    # Pathview maps of the KEGG Huntington disease pathway, raster only
    "pv_rna4":     F1O + "/fig1_supp_S6_RNA_seq_4yo_TgHD_vs_WT.png",
    "pv_rna8":     F1O + "/fig1_supp_S6_RNA_seq_8yo_TgHD_vs_WT.png",
    "pv_prot":     F1O + "/fig1_supp_S6_Proteomics_7_8yo_TgHD_vs_WT.png",
    # HTRF: external, supplied by a collaborator, not produced by a script in this
    # folder. Two assays, 2B7 with MW1 and MAB2166 with MAB5490, each image
    # flattened on white at 300 dpi.
    "htrf_2b7_mw1":   F1O + "/fig1_supp_HTRF_2B7_MW1_CL261030.png",
    "htrf_2166_5490": F1O + "/fig1_supp_HTRF_MAB2166_MAB5490_CL261030.png",
    "mk_box":      F2O + "/fig2_A2_marker_boxplots_fig2_MSN_synaptic.png",
    "d1_rna":      F2O + "/fig2_B_concordant_D1_MSN_RNA_fig2_MSN_synaptic.png",
    "d1_prot":     F2O + "/fig2_B_concordant_D1_MSN_Prot_fig2_MSN_synaptic.png",
    "mito_alldb":  F3O + "/fig3_A1_mito_all_databases_fig3_mitochondrial_clustered.png",   # non-redundant since 2026-11-25
    "mitocarta":   F3O + "/fig3_A3_mito_MitoCarta_fig3_mitochondrial.png",
    "oxphos_gen":  F3O + "/fig3_B_OXPHOS_MitoCarta_fig3_mitochondrial.png",
    "glyco":       F3O + "/fig3_E1_glycolysis_fig3_mitochondrial.png",
    "calcium":     F3O + "/fig3_E2_calcium_fig3_mitochondrial.png",
    # DNA status: external, supplied by a collaborator, not produced by a script
    # in this folder. One combined image with its letters A to C drawn in
    # (nuclear DNA damage, mtDNA damage, mtDNA copy number, each for cortex and
    # putamen), so its figure is listed in NO_LETTERS.
    "dna_status":  F3D + "/DNA status_7YO_TgHD_brain_pic.png",
    "splice_dir":  F5O + "/fig5_A2_splicing_direction_fig5_splicing_DNArepair.png",
    # the RNA maps, written by the RNA map script (07_rna_map) into the fig5 folder
    "rna_sf1":     F5 + "/fig7_rna_map_sf1_8yo.png",
    "rna_qki":     F5 + "/fig7_rna_map_qki_8yo.png",
    "rna_grid":    F5 + "/fig7_rna_map_grid_8yo.png",
    "splice_all":  F5O + "/fig5_F1_splicing_all_fig5_splicing_DNArepair_clustered.png",   # non-redundant since 2026-11-25
    "splice_main": F5O + "/fig5_F2_splicing_main_fig5_splicing_DNArepair_clustered.png",  # non-redundant since 2026-11-25
    # the full all-database immune panel, redundancy-reduced, the reference
    # behind the curated main Figure 6A
    "imm_alldb":   F4O + "/fig4_A1_immune_pathways_all_fig4_neuroinflammation_clustered.png",
    "tlr_nfkb":    F4O + "/fig4_S3_tlr_nfkb_fig4_neuroinflammation.png",
}

# --- layouts, as ROWS of panels -----------------------------------------------
# S1 to S19 in the order the manuscript first cites them. Letters run row by row,
# left to right. Keep this in step with TgHD_supplementary.Rmd (cap_figureSn,
# show_supp(n)) and with the figure calls in TgHD_manuscript_BACKBONE.Rmd.
FIGURES = {
    "Figure_S1":  [["pca"]],                                    # sample structure
    "Figure_S2":  [["volc_rna"]],                               # the RNA comparisons
    "Figure_S3":  [["volc_prot"]],                              # proteomics volcanoes
    "Figure_S4":  [["qpcr8", "qpcr7"], ["nescorr"]],            # validation
    "Figure_S5":  [["htrf_2b7_mw1"], ["htrf_2166_5490"]],       # HTRF, soluble mHTT
    "Figure_S6":  [["pv_rna4", "pv_rna8"], ["pv_prot"]],        # Pathview HD pathway
    "Figure_S7":  [["mk_box"]],                                 # marker distributions
    "Figure_S8":  [["d1_rna", "d1_prot"]],                      # D1 MSN trajectories
    "Figure_S9":  [["mito_alldb"]],                             # mito, all databases
    "Figure_S10": [["mitocarta"]],                              # mito, MitoCarta
    "Figure_S11": [["oxphos_gen"]],                             # OXPHOS subunit genes
    "Figure_S12": [["dna_status"]],                             # DNA status, external, letters already drawn
    "Figure_S13": [["glyco", "calcium"]],                       # glycolysis and calcium
    "Figure_S14": [["imm_alldb"]],                              # immune pathways, all databases
    "Figure_S15": [["tlr_nfkb"]],                               # TLR / NF-kB genes
    "Figure_S16": [["splice_dir"]],                             # splicing direction
    "Figure_S17": [["rna_grid"]],                               # all-protein RNA map grid
    "Figure_S18": [["rna_sf1"], ["rna_qki"]],                   # SF1 and QKI motif maps
    "Figure_S19": [["splice_all", "splice_main"]],              # splicing pathways
}

# Figures whose panel letters are already part of the source image, so the
# compiler must not draw its own on top. Figure_S12 is the DNA status image,
# supplied with its letters A to C drawn in.
NO_LETTERS = {"Figure_S12"}


def load(key):
    """The panel PNG for a key, looked up relative to the project root and
    flattened on white."""
    return load_png(key, os.path.join(BASE, SP[key]), SP[key])


def build(name, rows):
    imgs = {k: load(k) for row in rows for k in row}

    n_panels = sum(len(r) for r in rows)
    draw_letters = n_panels > 1 and name not in NO_LETTERS
    # white band above every row that holds the panel letters
    band = LETTER_BAND if draw_letters else 0

    # One row height h for every row, the largest that fits the page box. A wide
    # figure is limited by its widest row, a tall one by the page height.
    h_by_width = min((MAX_W - 2 * MARGIN - GUTTER * (len(row) - 1))
                     / sum(imgs[k].width / imgs[k].height for k in row) for row in rows)
    h_by_height = (MAX_H - 2 * MARGIN - GUTTER * (len(rows) - 1) - band * len(rows)) / len(rows)
    h = int(min(h_by_width, h_by_height))

    def pw(k):
        return max(1, int(round(imgs[k].width / imgs[k].height * h)))

    row_w = [sum(pw(k) for k in row) + GUTTER * (len(row) - 1) for row in rows]
    canvas = Image.new("RGB",
                       (max(row_w) + 2 * MARGIN,
                        len(rows) * (h + band) + GUTTER * (len(rows) - 1) + 2 * MARGIN),
                       "white")
    draw = ImageDraw.Draw(canvas)
    font = load_font(LETTER_PT)

    letters = iter("ABCDEFGHIJKLMNOP")
    y = MARGIN
    for row in rows:
        x = MARGIN
        for k in row:
            w = pw(k)
            canvas.paste(imgs[k].resize((w, h), Image.LANCZOS), (x, y + band))
            if draw_letters:
                draw_letter(draw, font, next(letters), x, y, band, LETTER_PT)
            x += w + GUTTER
        y += band + h + GUTTER

    SIZES.append((name, canvas.width, canvas.height))
    os.makedirs(OUT, exist_ok=True)
    canvas.save(os.path.join(OUT, name + ".png"), dpi=(300, 300))
    canvas.save(os.path.join(OUT, name + ".pdf"), "PDF", resolution=300.0)
    print(f"  {name:<12} {n_panels} panel(s)  {canvas.width:>5} x {canvas.height:<5} px   "
          f"{canvas.width/300:.1f} x {canvas.height/300:.1f} in at 300 dpi")


if __name__ == "__main__":
    print(f"Writing supplementary figures to {OUT}\n")
    load_font(LETTER_PT)   # ends the run before anything is written if the font is missing
    built, skipped = 0, []
    for name, rows in FIGURES.items():
        try:
            build(name, rows)
            built += 1
        except PanelError as e:
            skipped.append((name, str(e)))
            print(f"  {name:<12} SKIPPED, {e}")
    # a figure skipped in this run is stale too, so its old output moves as well
    keep = set(FIGURES) - {name for name, _ in skipped}
    report_stale(prune_stale(OUT, keep, prefix="Figure_S"))

    if SIZES:
        write_sizes(OUT, "supp_figure_sizes.csv", SIZES)

    print(f"\n{built} built, {len(skipped)} skipped.")
    print("Panel letter font:", FONT_PATH)
    finish(skipped)
