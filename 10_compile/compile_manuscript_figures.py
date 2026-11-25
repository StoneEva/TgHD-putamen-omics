#!/usr/bin/env python3
"""
compile_manuscript_figures.py

Draft compilation of the main manuscript figures from the panel PNGs in
manuscript_figures/final_figures/figures_main_v1/.

This is the quick raster route, for circulating drafts. It stitches PNGs, so it
is not submission artwork. compile_figures_NBD.py builds the submission PDFs
from the panel PDFs, and it imports P, FIGURES, NO_LETTERS and SRC from this
file, so the panel set and the panel order of every main figure live here and
only here.

Layout model. Each figure is a list of COLUMNS, each column a list of panels
stacked top to bottom. Panels keep their aspect ratio. Every column is scaled to
the same final height, so columns always align. Nothing is cropped. Every panel
letter sits in a white band above its own panel, at the same offset, so the
letters line up down a column and across a row by construction.

Outputs. Figure_N.png and Figure_N.pdf at 300 dpi in
manuscript_figures/final_figures/main_figures_compilated_v2_draft/, plus
main_figure_sizes.csv, which TgHD_manuscript_BACKBONE.Rmd reads to size each
figure on the page. Figures no longer built are moved into _superseded/ there.

Run:  python compile_manuscript_figures.py    (on Windows also: py compile_manuscript_figures.py)
The project root is found from this file's location, or from the environment
variable TGHD_ROOT. A missing panel skips its figure, and the run ends with a
non-zero exit after every figure has been tried.
"""

import os

from PIL import Image, ImageDraw

from compile_common import (FINAL, GUTTER, MARGIN, FONT_PATH, PanelError,
                            load_font, draw_letter, load_png, prune_stale,
                            report_stale, write_sizes, finish)

SRC = os.path.join(FINAL, "figures_main_v1")
OUT = os.path.join(FINAL, "main_figures_compilated_v2_draft")

TARGET_H = 3000      # px, height of the tallest column before margins
LETTER_PT = 110      # panel letter size, px
LETTER_BAND = int(LETTER_PT * 1.15)   # px, height of the white band above each panel

# Every built figure records its pixel size here, written out as the manifest.
SIZES = []

# --- which file for each panel ------------------------------------------------
# Keys are named after the R figure script that writes the panel and the panel's
# letter inside that script ("1B" is panel B of the fig1 script). Manuscript
# figure numbers are one higher than the script numbers, because manuscript
# Figure 1 is the study scheme: the fig1 script builds Figure 2, the fig2 script
# Figures 3 and 4, and so on. The letter a panel finally carries comes from its
# position in FIGURES below, not from the key. Values are file stems inside SRC.
# The PNG is read here, compile_figures_NBD.py reads the PDF twin. "_clustered"
# is the redundancy-reduced version of a pathway panel. To swap a panel version,
# edit the stem here.
P = {
    # manuscript Fig 2, from the fig 1 script
    "1B":        "fig1_panelB_DEG_barplot_fig1_model_script",
    "1C":        "fig1_panelC_volcano_combined",
    "1D":        "fig1_panelD_KEGG_neurodegen",
    "1E":        "fig1_panelE_top_KEGG_pathways",
    # manuscript Fig 3, from the fig 2 script
    "2A1":       "fig2_A1_marker_GSEA_fig2_MSN_synaptic",
    "2E_D2":     "fig2_E_heatmap_D2_MSN_fig2_MSN_synaptic",
    "2E_oligo":  "fig2_E_heatmap_Oligodendrocyte_fig2_MSN_synaptic",
    # the four single-trajectory panels, one letter each (D to G)
    "2traj_D2_RNA":    "fig2_B_concordant_D2_MSN_RNA_fig2_MSN_synaptic",
    "2traj_D2_prot":   "fig2_B_concordant_D2_MSN_Prot_fig2_MSN_synaptic",
    "2traj_oli_RNA":   "fig2_B_concordant_Oligodendrocyte_RNA_fig2_MSN_synaptic",
    "2traj_oli_prot":  "fig2_B_concordant_Oligodendrocyte_Prot_fig2_MSN_synaptic",
    # manuscript Fig 4, from the fig 2 script
    "2C1":       "fig2_C1_synaptic_function_all_fig2_MSN_synaptic_clustered",
    "2D1":       "fig2_D1_synaptic_structure_all_fig2_MSN_synaptic_clustered",
    # manuscript Fig 5, from the fig 3 script
    "3A2":       "fig3_A2_mito_KEGG_GOBP_fig3_mitochondrial_clustered",
    "3C":        "fig3_C_OXPHOS_complex_GSEA_v2_fig3_mitochondrial",
    "3D":        "fig3_D_mito_regulatory_fig3_mitochondrial",
    # manuscript Fig 6, from the fig 4 script
    "4A1":       "fig4_A1_filtered_clustered",
    "4C2":       "fig4_C2_complement_grouped_fig4_neuroinflammation",
    "4TF":       "fig4_TF_UP_table_top15",
    "4S5":       "fig4_S5_astrocytes_fig4_neuroinflammation",
    "4C4":       "fig4_C4_microglia_state_fig4_neuroinflammation",
    # manuscript Fig 7, from the fig 5 script and the RNA map script
    "5A1":       "fig5_A1_splicing_by_type_fig5_splicing_DNArepair",
    "5B":        "fig5_B_top_genes_grouped_fig5_splicing_DNArepair",
    "5C2":       "fig5_C2_RBP_splicing_factor_heatmap_fig5_splicing_DNArepair",
    "5ORA":      "fig5_ORA_spliced_GO_combined",
    # manuscript Fig 8, from the fig 5 script
    "5E2":       "fig5_E2_DNA_repair_main_facelift_fig5_splicing_DNArepair_clustered",
    "5D":        "fig5_D_DNA_repair_heatmap_fig5_splicing_DNArepair",
    # the positional motif map of every protein carrying UGCAUG, written by the
    # RNA map script (07_rna_map) into figures_main_v1
    "5E_rnamap": "fig7_rna_map_rbfox1_rbfox2_8yo",
    # manuscript Fig 1, the study scheme. External artwork exported from Canva,
    # not produced by any script in this folder. It lives one level above SRC,
    # in final_figures/ itself, so the stem starts with "..". A re-export over
    # the same file needs no change here.
    "scheme":    os.path.join("..", "TgHD_Fig1_canva"),
}

# Single-panel figures get no panel letter.
NO_LETTERS = {"Figure_1"}

# --- figure layouts, as columns of stacked panels -----------------------------
# Panel letters follow the order of first mention in the Results text. Letters
# run column by column, top to bottom, so the grouping into columns fixes the
# lettering: the panels of the first column are A, B, ..., and the next column
# continues the count. The grouping also fixes the width, because a lone panel
# in a column is scaled up to the full TARGET_H. In Figure_3 the four
# trajectories share one column, which keeps the figure at about 10.8 in wide,
# where a column each for A, B and C would letter the same but come out 21 in
# wide. A wide, short panel stacked into a column pulls that column in, so
# adding a panel to a column can narrow a figure.
# Letters of the multi-panel figures, as this table produces them:
#   Figure_2  A 1B DEG barplot   B 1C volcanoes   C 1E top KEGG pathways
#             D 1D KEGG neurodegeneration
#   Figure_3  A 2A1 marker GSEA   B 2E_D2 D2 MSN heatmap   C 2E_oligo oligodendrocyte
#             heatmap   D to G the four trajectories
#   Figure_4  A 2C1 synaptic function   B 2D1 synaptic structure
#   Figure_5  A 3A2 mito pathways   B 3C OXPHOS complexes   C 3D mito regulators
#   Figure_6  A 4A1 immune pathways   B 4C4 microglial state   C 4C2 complement
#             D 4TF ChEA3 table   E 4S5 astrocytes
#   Figure_7  A 5A1 events   B 5B genes   C 5ORA   D 5E_rnamap RBFOX motif map
#             E 5C2 splicing factor heatmap
#   Figure_8  A 5D DNA repair genes   B 5E2 DNA repair pathways
FIGURES = {
    "Figure_1": [["scheme"]],
    "Figure_2": [["1B", "1C"], ["1E", "1D"]],
    "Figure_3": [["2A1", "2E_D2"],
                 ["2E_oligo"],
                 ["2traj_D2_RNA", "2traj_D2_prot",
                  "2traj_oli_RNA", "2traj_oli_prot"]],
    "Figure_4": [["2C1"], ["2D1"]],
    "Figure_5": [["3A2"], ["3C", "3D"]],
    "Figure_6": [["4A1"], ["4C4", "4C2"], ["4TF", "4S5"]],
    "Figure_7": [["5A1", "5B"], ["5ORA", "5E_rnamap"], ["5C2"]],
    "Figure_8": [["5D"], ["5E2"]],
}


def load(key):
    """The panel PNG for a key, looked up in SRC and flattened on white."""
    return load_png(key, os.path.join(SRC, P[key] + ".png"), P[key] + ".png")


def build(name, columns, letters_on=True):
    imgs = {k: load(k) for col in columns for k in col}
    # white band above every panel that holds the panel letter
    band = LETTER_BAND if letters_on else 0

    # scale every column to TARGET_H, so column tops and bottoms always align
    col_render, col_w = [], []
    for col in columns:
        fixed = GUTTER * (len(col) - 1) + band * len(col)
        # solve for a width w such that the stacked panel heights plus the
        # gutters and the letter bands == TARGET_H
        w = (TARGET_H - fixed) / sum(imgs[k].height / imgs[k].width for k in col)
        panels = []
        for k in col:
            ar = imgs[k].width / imgs[k].height
            h = int(round(w / ar))
            panels.append((k, imgs[k].resize((int(round(w)), h), Image.LANCZOS)))
        col_render.append(panels)
        col_w.append(int(round(w)))

    total_w = sum(col_w) + GUTTER * (len(columns) - 1) + 2 * MARGIN
    total_h = TARGET_H + 2 * MARGIN
    canvas = Image.new("RGB", (total_w, total_h), "white")
    draw = ImageDraw.Draw(canvas)
    font = load_font(LETTER_PT)

    letters = iter("ABCDEFGHIJKLMNOP")
    x = MARGIN
    for panels, w in zip(col_render, col_w):
        y = MARGIN
        for k, im in panels:
            canvas.paste(im, (x, y + band))
            if letters_on:
                draw_letter(draw, font, next(letters), x, y, band, LETTER_PT)
            y += band + im.height + GUTTER
        x += w + GUTTER

    SIZES.append((name, canvas.width, canvas.height))
    os.makedirs(OUT, exist_ok=True)
    png = os.path.join(OUT, name + ".png")
    pdf = os.path.join(OUT, name + ".pdf")
    canvas.save(png, dpi=(300, 300))
    canvas.save(pdf, "PDF", resolution=300.0)
    print(f"  {name:<10} {canvas.width:>5} x {canvas.height:<5} px   "
          f"{canvas.width/300:.1f} x {canvas.height/300:.1f} in at 300 dpi")
    return png


if __name__ == "__main__":
    print(f"Reading panels from {SRC}")
    print(f"Writing figures to  {OUT}\n")
    load_font(LETTER_PT)   # ends the run before anything is written if the font is missing
    skipped = []
    for name, cols in FIGURES.items():
        try:
            build(name, cols, letters_on=(name not in NO_LETTERS))
        except PanelError as e:
            skipped.append((name, str(e)))
            print(f"  {name:<10} SKIPPED, {e}")
    # a figure skipped in this run is stale too, so its old output moves as well
    keep = set(FIGURES) - {name for name, _ in skipped}
    report_stale(prune_stale(OUT, keep, prefix="Figure_"))

    if SIZES:
        write_sizes(OUT, "main_figure_sizes.csv", SIZES)

    print(f"\n{len(FIGURES) - len(skipped)} built, {len(skipped)} skipped.")
    print("Panel letter font:", FONT_PATH)
    finish(skipped)
