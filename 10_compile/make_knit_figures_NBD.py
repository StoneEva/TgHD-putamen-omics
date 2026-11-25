#!/usr/bin/env python3
"""
make_knit_figures_NBD.py

Lets the manuscript Rmd knit with the journal versions of the main figures
(main_figures_NBD/, 190 mm wide, built by compile_figures_NBD.py) instead of the
draft versions (main_figures_compilated_v2_draft/). In the draft layout of
Figure 7 the RBFOX motif map (panel D) is a strip under panel C and too small to
read. The journal layout gives it its own row at about three times the size,
with no change to any R script.

What it does. Copies Figure_<n>_NBD.png to Figure_<n>.png in
manuscript_figures/final_figures/main_figures_NBD_knit/ and writes the
main_figure_sizes.csv manifest there in the format the draft compiler writes, so
TgHD_manuscript_BACKBONE.Rmd needs one change, the fig_compiled path in its
set-up chunk. Nothing in main_figures_NBD/ is touched. The figure list is the
draft compiler's FIGURES, so the two stay in step. Figures no longer in it are
moved into _superseded/ here.

Run after compile_figures_NBD.py main:
    python make_knit_figures_NBD.py    (on Windows also: py make_knit_figures_NBD.py)
A missing figure ends the run with a non-zero exit before anything is copied.
"""

import os
import shutil
import sys

from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from compile_common import FINAL, prune_stale, report_stale, write_sizes, die   # noqa: E402
from compile_manuscript_figures import FIGURES                                   # noqa: E402
from compile_figures_NBD import OUT_MAIN, SUFFIX                                 # noqa: E402

OUT = os.path.join(FINAL, "main_figures_NBD_knit")

missing = [n for n in FIGURES
           if not os.path.exists(os.path.join(OUT_MAIN, n + SUFFIX + ".png"))]
if missing:
    die("not found in " + OUT_MAIN + ": " + ", ".join(n + SUFFIX + ".png" for n in missing)
        + "\n  Run  python compile_figures_NBD.py main  first.")

os.makedirs(OUT, exist_ok=True)
rows = []
for n in FIGURES:
    src = os.path.join(OUT_MAIN, n + SUFFIX + ".png")
    dst = os.path.join(OUT, n + ".png")
    shutil.copy2(src, dst)
    w, h = Image.open(dst).size
    rows.append((n, w, h))
    print(f"  {n:<10} {w} x {h} px")
report_stale(prune_stale(OUT, set(FIGURES), prefix="Figure_"))
write_sizes(OUT, "main_figure_sizes.csv", rows)
print(f"\n{len(rows)} figures copied to {OUT}")
