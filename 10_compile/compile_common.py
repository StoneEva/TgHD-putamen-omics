#!/usr/bin/env python3
"""
compile_common.py

Shared pieces of the three figure compilers in this folder. Nothing here runs on
its own.

- HERE, the folder of the compile scripts, and BASE, the project root.
- The draft-route geometry constants and the panel-letter font.
- draw_letter(), load_png(), prune_stale(), write_sizes().
- PanelError, die() and finish(), which make every failure end the run with a
  non-zero exit instead of a warning.

compile_manuscript_figures.py and compile_supplementary_figures.py (the raster
draft route) import the lot. compile_figures_NBD.py (the vector submission
route) imports the folders, the pruning and the exit helpers.
"""

import os
import sys

from PIL import Image, ImageFont


def die(msg):
    """Print an error and end the run with a non-zero exit."""
    print("ERROR: " + msg, file=sys.stderr)
    sys.exit(1)


# --- folders --------------------------------------------------------------------
# HERE is the folder that holds the compile scripts. BASE is the project root, the
# folder that holds manuscript_figures/. Mirroring config.R, it is found in this
# order: the environment variable TGHD_ROOT if set, then HERE and each of its
# parents in turn, the first one that holds manuscript_figures/.
HERE = os.path.dirname(os.path.abspath(__file__))


def find_root():
    candidates = []
    env = os.environ.get("TGHD_ROOT", "")
    if env:
        candidates.append(env)
    d = HERE
    while True:
        candidates.append(d)
        parent = os.path.dirname(d)
        if parent == d:
            break
        d = parent
    for c in candidates:
        if os.path.isdir(os.path.join(c, "manuscript_figures")):
            return os.path.abspath(c)
    die("project root not found. Set the environment variable TGHD_ROOT to the "
        "folder that contains manuscript_figures/. Tried: " + ", ".join(candidates))


BASE = find_root()
FINAL = os.path.join(BASE, "manuscript_figures", "final_figures")

# --- draft route geometry, px at 300 dpi ----------------------------------------
GUTTER = 70          # px between panels and columns
MARGIN = 60          # px around the whole figure
SUPERSEDED = "_superseded"   # subfolder of an output folder that receives stale figures

# --- panel letters, draft route -------------------------------------------------
# Panel letters are set in an Arial-type bold. Arial or Helvetica is on the
# Elsevier list of figure fonts (with Times, Courier and Symbol). Liberation Sans
# Bold has the metrics of Arial Bold and a free licence (SIL OFL), so a copy ships
# in fonts/ next to this file and the letters are identical on every computer.
# No other font is tried. A missing file is a broken checkout and ends the run,
# because a substitute font changes every compiled figure.
FONT_PATH = os.path.join(HERE, "fonts", "LiberationSans-Bold.ttf")


def load_font(px):
    """The panel-letter font at px size."""
    if not os.path.exists(FONT_PATH):
        die("panel letter font not found: " + FONT_PATH +
            "\n  Put LiberationSans-Bold.ttf into the fonts/ folder next to the compile scripts.")
    return ImageFont.truetype(FONT_PATH, px)


def draw_letter(draw, font, letter, x, y_band_top, band, letter_pt):
    """Draw one panel letter in the white band above its panel, left edge on the
    panel edge, so the letter can never cover panel content."""
    bb = font.getbbox(letter) if hasattr(font, "getbbox") else (0, 0, letter_pt, letter_pt)
    draw.text((x - bb[0], y_band_top + band - int(letter_pt * 0.12) - bb[3]),
              letter, font=font, fill="black")


# --- panels ---------------------------------------------------------------------
class PanelError(Exception):
    """A panel file is missing or unusable. The figure is skipped, every other
    figure is still tried, and the run ends with a non-zero exit (see finish)."""


def load_png(key, path, label):
    """Open a panel PNG and flatten its alpha channel on white."""
    if not os.path.exists(path):
        raise PanelError(f"panel '{key}' -> {label} not found")
    im = Image.open(path).convert("RGBA")
    bg = Image.new("RGBA", im.size, (255, 255, 255, 255))
    return Image.alpha_composite(bg, im).convert("RGB")


# --- housekeeping ---------------------------------------------------------------
def prune_stale(out_dir, keep, prefix):
    """Move compiled figures that are no longer built into out_dir/_superseded/.

    A figure dropped from FIGURES, left behind by a renumbering, or skipped in
    this run because a panel is missing, would otherwise stay in the output
    folder and be picked up by anyone assembling the manuscript from it. Moving
    instead of deleting means a wrong edit of FIGURES loses nothing. A file of
    the same name already in _superseded/ is replaced by the newer one.
    keep holds the file stems to leave in place. Returns the file names moved."""
    if not os.path.isdir(out_dir):
        return []
    dest = os.path.join(out_dir, SUPERSEDED)
    moved = []
    for fn in sorted(os.listdir(out_dir)):
        stem, ext = os.path.splitext(fn)
        if ext.lower() not in (".png", ".pdf"):
            continue
        if not stem.startswith(prefix):
            continue
        if stem not in keep:
            os.makedirs(dest, exist_ok=True)
            os.replace(os.path.join(out_dir, fn), os.path.join(dest, fn))
            moved.append(fn)
    return moved


def report_stale(moved):
    if moved:
        print("\nMoved %d stale file(s) of figures not built into %s/:" % (len(moved), SUPERSEDED))
        for f in moved:
            print("   ", f)


def write_sizes(out_dir, fname, sizes):
    """Write the size manifest, one row per built figure: figure,width_px,height_px."""
    path = os.path.join(out_dir, fname)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("figure,width_px,height_px\n")
        for nm, w, h in sizes:
            fh.write("%s,%d,%d\n" % (nm, w, h))
    print("\nWrote size manifest:", os.path.basename(path))
    return path


def finish(skipped):
    """End of a run. skipped is a list of (figure, reason). If it is not empty the
    figures are listed and the run exits non-zero, so a half-built figure set is
    never mistaken for a complete one."""
    if not skipped:
        return
    print("\n%d figure(s) NOT built:" % len(skipped), file=sys.stderr)
    for name, why in skipped:
        print(f"    {name}: {why}", file=sys.stderr)
    sys.exit(1)
