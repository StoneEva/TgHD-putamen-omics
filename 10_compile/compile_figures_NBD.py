#!/usr/bin/env python3
"""
compile_figures_NBD.py

Submission artwork for Neurobiology of Disease (Elsevier). Builds every main and
supplementary figure as ONE VECTOR PDF from the panel PDFs that the R scripts
write next to their PNGs. Companion to compile_manuscript_figures.py and
compile_supplementary_figures.py, which stay the quick raster route for
circulating drafts. Those two scripts are not changed and not run by this one.

What it does
- Takes the panel files, the layouts and the letter order (P, SP, FIGURES,
  NO_LETTERS) from the two draft compilers by IMPORTING them. So the panel order
  of a figure lives in one place only. Change it there, both routes follow.
- Uses the PDF twin of a panel wherever one exists (every R panel has one). Only
  panels without a PDF are placed as raster: the Fig. 1 scheme (a Canva export),
  the Pathview maps, the HTRF images and the DNA status image.
- Main figures come out 190 mm wide (NBD double column). Supplementary figures are
  fitted into a 190 x 250 mm box (the supplement is published as received, the
  190 mm rule does not bind it, this just keeps every figure page-shaped).
- Panel letters are 12 pt Helvetica Bold in a white band above each panel, so a
  letter can never cover panel content. The letter of a panel follows the panel's
  position in the draft compiler's FIGURES entry (column by column, top to
  bottom), exactly as the draft route draws it.
- Ghostscript then embeds the fonts. The R pdf device writes Helvetica without
  embedding it, which Elsevier rejects. Ghostscript embeds a subset and keeps the
  name Helvetica. Raster panels are left untouched (no downsampling, lossless
  Flate compression).
- Writes <Figure>_NBD.pdf, a 300 dpi PNG preview of the same PDF, and a csv
  (NBD_panel_sizes.csv) that gives for every panel its printed box in mm, the
  scale against its R canvas and what 11 pt panel text prints at. 7 pt is the
  journal floor. Raster panels also get their effective dpi.
- Moves figures no longer built, or skipped in this run, into _superseded/ in
  the output folder, as the draft route does.

Optional per-figure layouts for the NBD route: NBD_LAYOUT_MAIN and
NBD_LAYOUT_SUPP below. A figure listed there is laid out as given, but the
LETTERS still follow the draft compiler's order, so a panel keeps its letter
wherever it is placed. Figures not listed use the draft compiler's layout
unchanged.

Run (from any folder, the project root is found from this file's location or
from the environment variable TGHD_ROOT; on Windows py works in place of python):
    python compile_figures_NBD.py                  main and supplementary
    python compile_figures_NBD.py main             main only
    python compile_figures_NBD.py supp             supplementary only
    python compile_figures_NBD.py main Figure_6    one figure

Requirements: pypdf 3 or newer (Transformation and merge_transformed_page; pypdf 7
needs the page attached to its writer before merging, which build() does),
reportlab, Pillow, and Ghostscript 10.x. Versions are listed in
scripts_public/requirements.txt. Ghostscript is looked for on PATH first (gs on
Linux and macOS, gswin64c on Windows), then in the usual Windows Program Files
install. The three compile scripts must stay in one folder, because this one
imports the other two.

The run is strict. A missing Ghostscript ends it before anything is written,
because a PDF without embedded fonts is not submission artwork and must not
appear under the submission name. A missing panel file, or a panel PDF with more
than one page, skips that figure, and the run ends with a non-zero exit after
every figure has been tried, listing what was skipped.

Outputs:
    manuscript_figures/final_figures/main_figures_NBD/
    manuscript_figures/final_figures/supp_figures_NBD/
"""

import os
import sys
import io
import csv
import glob
import shutil
import subprocess
import datetime
import tempfile

from PIL import Image
from pypdf import PdfReader, PdfWriter, Transformation
import pypdf

# pypdf 7 caps the parsing work per content stream (stream_parsing_work_maximum_count,
# default 2,000,000 tokens) and stops merge_transformed_page with "Reached maximum
# number of tokens per stream" on large ggplot2 vector panels such as volcano plots.
# The panels are our own trusted files, so the cap is raised far beyond any real
# panel. Older pypdf has no such cap and no overwrite_configuration, so the guard
# skips it there. The output PDF content is unchanged.
if hasattr(pypdf, "overwrite_configuration") and hasattr(
        getattr(pypdf, "Configuration", None), "stream_parsing_work_maximum_count"):
    pypdf.overwrite_configuration(stream_parsing_work_maximum_count=1_000_000_000)
from reportlab.pdfgen import canvas as rl_canvas
from reportlab.lib.utils import ImageReader

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from compile_common import (BASE, FINAL, PanelError, prune_stale,   # noqa: E402
                            report_stale, finish, die)
import compile_manuscript_figures as CM        # noqa: E402  (P, FIGURES, NO_LETTERS, SRC)
import compile_supplementary_figures as CS     # noqa: E402  (SP, FIGURES, NO_LETTERS)

OUT_MAIN = os.path.join(FINAL, "main_figures_NBD")
OUT_SUPP = os.path.join(FINAL, "supp_figures_NBD")
SUFFIX = "_NBD"

MM = 72 / 25.4                      # points per mm

# --- journal geometry ----------------------------------------------------------
MAIN_WIDTH_MM = 190.0               # NBD double column
SUPP_BOX_MM = (190.0, 250.0)        # supplementary figures fit inside this box
GUTTER_MM = 3.0                     # between panels and between columns
MARGIN_MM = 0.0                     # around the whole figure (panels carry their own)

# --- panel letters --------------------------------------------------------------
LETTER_PT = 12                      # Helvetica Bold, 12 pt
LETTER_FONT = "Helvetica-Bold"      # reportlab built-in, embedded by Ghostscript
LETTER_BAND_PT = 14                 # white band above every panel that holds the letter
LETTER_RAISE_PT = 2.5               # baseline sits this far above the panel's top edge
# The R panels set axis and legend text at TEXT_PT = 11 in
# 08_figures/helpers/_common_theme.R. This mirror feeds only the printed-size
# report. If TEXT_PT changes there, change it here too, nothing checks that the
# two agree.
TEXT_PT_IN_PANELS = 11
TYPE_FLOOR_PT = 7                   # NBD minimum at print size

# --- optional NBD-only layouts --------------------------------------------------
# Main figures: a list of ROWS, each row a list of COLUMNS, each column a list of
# panel keys stacked top to bottom. Every row is laid out at the full 190 mm with
# the draft compiler's column rule (all columns of a row share one height), the
# rows are stacked. The draft compiler's FIGURES entry is one such row. Letters
# are NOT positional here, they come from the draft compiler's FIGURES order, so
# moving a panel does not rename it.
# Supplementary figures: rows of panel keys, as in compile_supplementary_figures.py.
NBD_LAYOUT_MAIN = {
    # In the draft layout the RBFOX motif map (D, 11 in wide) shares a column
    # with the ORA panel and prints at 0.15 of its canvas, 1.6 pt text. Here A,
    # B and C fill the first row, the map and the regulator heatmap the second.
    # Reading order A B C, D E is kept.
    "Figure_7": [[["5A1", "5B"], ["5ORA"]],
                 [["5E_rnamap"], ["5C2"]]],
}
# No supplementary figure needs an override at present. The raster figure to
# watch is Figure_S5, the two HTRF images: each is 2900 px wide at 300 dpi, so
# the draft compiler's two-row layout prints them at or above 300 dpi inside the
# 190 mm box. The raster_dpi column of NBD_panel_sizes.csv shows the result.
NBD_LAYOUT_SUPP = {}


# --- helpers ---------------------------------------------------------------------
def find_gs():
    """Ghostscript executable, or None. PATH first (gs on Linux and macOS,
    gswin64c on Windows). The Program Files glob is a fallback for a Windows
    install that is not on PATH, it is skipped where those variables are unset."""
    for name in ("gs", "gswin64c", "gswin32c"):
        p = shutil.which(name)
        if p:
            return p
    for var, exe in (("ProgramFiles", "gswin64c.exe"), ("ProgramFiles(x86)", "gswin32c.exe")):
        root = os.environ.get(var)
        if root:
            hits = sorted(glob.glob(os.path.join(root, "gs", "gs*", "bin", exe)))
            if hits:
                return hits[-1]
    return None


GS = find_gs()


def panel_source(key, table, src_dir=None):
    """Return (path, kind) for a panel key. kind is 'pdf' or 'png'.
    Main panels: table is CM.P and values are stems inside src_dir.
    Supplementary panels: table is CS.SP and values are paths relative to BASE."""
    if src_dir is not None:
        stem = os.path.join(src_dir, table[key])
        pdf, png = stem + ".pdf", stem + ".png"
    else:
        png = os.path.join(BASE, table[key])
        pdf = os.path.splitext(png)[0] + ".pdf"
    if os.path.exists(pdf):
        return pdf, "pdf"
    if os.path.exists(png):
        return png, "png"
    raise PanelError(f"panel '{key}' -> neither {pdf} nor {png} exists")


class Panel:
    """One panel with its natural size in points."""

    def __init__(self, key, path, kind):
        self.key, self.path, self.kind = key, path, kind
        if kind == "pdf":
            reader = PdfReader(path)
            if len(reader.pages) != 1:
                # R's pdf device appends a page whenever a chunk prints twice,
                # and page 1 may then be the wrong plot, so the panel is refused
                raise PanelError(f"panel '{key}' -> {os.path.basename(path)} has "
                                 f"{len(reader.pages)} pages, exactly one is required")
            self.page = reader.pages[0]
            box = self.page.mediabox
            self.w_pt = float(box.width)
            self.h_pt = float(box.height)
            self.ox, self.oy = float(box.left), float(box.bottom)
            self.px = None
        else:
            im = Image.open(path)
            self.px = im.size
            # a PNG without a dpi tag is taken as 300 dpi, which affects only the
            # canvas_in column of the report, not the layout
            dpi = im.info.get("dpi", (300, 300))[0] or 300
            self.w_pt = im.size[0] / dpi * 72
            self.h_pt = im.size[1] / dpi * 72
            self.ox = self.oy = 0.0
            self.page = None

    @property
    def aspect(self):
        return self.w_pt / self.h_pt


def letters_for(draft_layout):
    """Letter of every panel key, in the draft compiler's order."""
    keys = [k for col in draft_layout for k in col]
    return {k: "ABCDEFGHIJKLMNOP"[i] for i, k in enumerate(keys)}


def solve_columns(columns, panels, width_pt, gutter_pt, band_pt, margin_pt):
    """Column layout at a fixed total width. Every column is scaled to one common
    height H, which is what makes column tops and bottoms align. Returns
    (H, [column widths])."""
    inner = width_pt - 2 * margin_pt - gutter_pt * (len(columns) - 1)
    S = [sum(1 / panels[k].aspect for k in col) for col in columns]
    fixed = [gutter_pt * (len(col) - 1) + band_pt * len(col) for col in columns]
    H = (inner + sum(f / s for f, s in zip(fixed, S))) / sum(1 / s for s in S)
    widths = [(H - f) / s for f, s in zip(fixed, S)]
    return H, widths


def place_columns(columns, panels, width_pt, gutter_pt, band_pt, margin_pt):
    """COLUMNS model (main figures). Boxes (x, y_top, w, h) in points, y measured
    from the TOP of the page. Page width is the given width."""
    H, widths = solve_columns(columns, panels, width_pt, gutter_pt, band_pt, margin_pt)
    boxes = {}
    x = margin_pt
    for col, w in zip(columns, widths):
        y = margin_pt
        for k in col:
            h = w / panels[k].aspect
            boxes[k] = (x, y + band_pt, w, h)
            y += band_pt + h + gutter_pt
        x += w + gutter_pt
    total_h = H + 2 * margin_pt
    return boxes, width_pt, total_h


def place_rows_of_columns(rows, panels, width_pt, gutter_pt, band_pt, margin_pt):
    """Main-figure NBD model. Each row is a column layout at the full width, the
    rows are stacked with one gutter between them."""
    boxes = {}
    y = margin_pt
    for row in rows:
        b, _, h = place_columns(row, panels, width_pt, gutter_pt, band_pt, 0.0)
        for k, (x, ytop, w, hh) in b.items():
            boxes[k] = (x + margin_pt, ytop + y, w, hh)
        y += h + gutter_pt
    total_h = y - gutter_pt + margin_pt
    return boxes, width_pt, total_h


def place_rows(rows, panels, box_w, box_h, gutter_pt, band_pt, margin_pt):
    """ROWS model (supplementary figures), the same rule as the draft compiler.
    One row height h for every row, the largest that keeps the assembly inside
    the box. A wide figure is limited by its widest row, a tall one by the box
    height. Page width is the widest row, so it can be narrower than the box."""
    h_by_width = min((box_w - 2 * margin_pt - gutter_pt * (len(row) - 1))
                     / sum(panels[k].aspect for k in row) for row in rows)
    h_by_height = (box_h - 2 * margin_pt - gutter_pt * (len(rows) - 1)
                   - band_pt * len(rows)) / len(rows)
    h = min(h_by_width, h_by_height)
    row_w = [sum(panels[k].aspect * h for k in row) + gutter_pt * (len(row) - 1)
             for row in rows]
    W = max(row_w) + 2 * margin_pt
    boxes = {}
    y = margin_pt
    for row in rows:
        x = margin_pt
        for k in row:
            w = panels[k].aspect * h
            boxes[k] = (x, y + band_pt, w, h)
            x += w + gutter_pt
        y += band_pt + h + gutter_pt
    total_h = len(rows) * (h + band_pt) + gutter_pt * (len(rows) - 1) + 2 * margin_pt
    return boxes, W, total_h


def run_gs_embed(src, dst):
    """Embed fonts, prepress profile, rasters untouched. The explicit Downsample
    and Filter switches come after the preset, so they override it."""
    cmd = [GS, "-q", "-dNOPAUSE", "-dBATCH", "-dSAFER", "-sDEVICE=pdfwrite",
           "-dPDFSETTINGS=/prepress", "-dEmbedAllFonts=true", "-dSubsetFonts=true",
           "-dCompatibilityLevel=1.5", "-dAutoRotatePages=/None",
           "-dDownsampleColorImages=false", "-dDownsampleGrayImages=false",
           "-dDownsampleMonoImages=false",
           "-dAutoFilterColorImages=false", "-dAutoFilterGrayImages=false",
           "-dColorImageFilter=/FlateEncode", "-dGrayImageFilter=/FlateEncode",
           "-sOutputFile=" + dst, src]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError("Ghostscript failed:\n" + r.stderr)


def run_gs_png(src, dst, dpi=300):
    cmd = [GS, "-q", "-dNOPAUSE", "-dBATCH", "-dSAFER", "-sDEVICE=png16m",
           "-r%d" % dpi, "-dTextAlphaBits=4", "-dGraphicsAlphaBits=4",
           "-sOutputFile=" + dst, src]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError("Ghostscript PNG failed:\n" + r.stderr)


REPORT = []     # rows of NBD_panel_sizes.csv
FIGSIZES = []   # (figure, width_mm, height_mm, min_pt, min_dpi)


def build(name, draft_layout, table, src_dir, out_dir, letters_on, model,
          width_mm=None, box_mm=None, layout_override=None,
          letters_only_if_multi=False):
    """Build one figure.
    model 'columns' with width_mm: the main-figure rule, fixed width.
    model 'rows' with box_mm: the supplementary rule, fit inside a box."""
    if model == "columns":
        # rows of columns; the draft layout (columns) is one row
        layout = layout_override or [draft_layout]
        keys = [k for row in layout for col in row for k in col]
    elif model == "rows":
        layout = layout_override or draft_layout
        keys = [k for row in layout for k in row]
    else:
        raise ValueError(model)
    # an NBD override must place exactly the draft layout's panels, so a panel
    # can never be dropped silently by a layout edit
    draft_keys = [k for group in draft_layout for k in group]
    if sorted(keys) != sorted(draft_keys):
        raise ValueError(f"{name}: NBD layout panels {sorted(keys)} differ from the "
                         f"draft compiler's {sorted(draft_keys)}")
    panels = {}
    for k in keys:
        path, kind = panel_source(k, table, src_dir)
        panels[k] = Panel(k, path, kind)
    letters = letters_for(draft_layout)
    n_panels = len(keys)
    draw_letters = letters_on and (n_panels > 1 or not letters_only_if_multi)

    gutter, margin = GUTTER_MM * MM, MARGIN_MM * MM
    band = LETTER_BAND_PT if draw_letters else 0.0

    if model == "columns":
        boxes, W, Hpage = place_rows_of_columns(layout, panels, width_mm * MM,
                                                gutter, band, margin)
    else:
        boxes, W, Hpage = place_rows(layout, panels, box_mm[0] * MM, box_mm[1] * MM,
                                     gutter, band, margin)

    # --- base layer with reportlab: raster panels and the letters ---------------
    buf = io.BytesIO()
    c = rl_canvas.Canvas(buf, pagesize=(W, Hpage))
    c.setTitle(name + SUFFIX)
    min_pt = None          # smallest printed size of 11 pt text, vector panels only
    min_dpi = None         # lowest effective resolution, raster panels only
    for k, (x, ytop, w, h) in boxes.items():
        p = panels[k]
        y_pdf = Hpage - ytop - h                       # PDF y grows upward
        scale = w / p.w_pt
        printed = dpi_eff = below = ""
        if p.kind == "png":
            # a raster panel carries no 11 pt R text, its measure is the dpi
            c.drawImage(ImageReader(p.path), x, y_pdf, width=w, height=h,
                        preserveAspectRatio=False, mask=None)
            d = p.px[0] / (w / 72)
            dpi_eff = "%.0f" % d
            min_dpi = d if min_dpi is None else min(min_dpi, d)
        else:
            pt = TEXT_PT_IN_PANELS * scale
            printed = "%.1f" % pt
            below = "yes" if pt < TYPE_FLOOR_PT else ""
            min_pt = pt if min_pt is None else min(min_pt, pt)
        if draw_letters:
            c.setFont(LETTER_FONT, LETTER_PT)
            c.setFillColorRGB(0, 0, 0)
            c.drawString(x, y_pdf + h + LETTER_RAISE_PT, letters[k])
        REPORT.append(dict(
            figure=name, letter=letters[k] if draw_letters else "",
            key=k, file=os.path.basename(p.path), kind=p.kind,
            canvas_in="%.2f x %.2f" % (p.w_pt / 72, p.h_pt / 72),
            box_mm="%.1f x %.1f" % (w / MM, h / MM),
            scale="%.3f" % scale,
            text_11pt_prints_at=printed,
            below_floor=below,
            raster_dpi=dpi_eff))
    c.showPage()
    c.save()
    buf.seek(0)
    # The page is attached to its writer BEFORE anything is merged onto it.
    # pypdf 7 removed merging into a free-standing page (replace_contents() on a
    # page without a writer), pypdf 3 to 6 allow both. writer.pages[0] is the
    # attached copy.
    writer = PdfWriter()
    writer.add_page(PdfReader(buf).pages[0])
    base_page = writer.pages[0]

    # --- vector panels merged on top --------------------------------------------
    # the translate by (-ox, -oy) first handles panel PDFs whose mediabox does
    # not start at the origin
    for k, (x, ytop, w, h) in boxes.items():
        p = panels[k]
        if p.kind != "pdf":
            continue
        s = w / p.w_pt
        y_pdf = Hpage - ytop - h
        t = (Transformation()
             .translate(-p.ox, -p.oy)
             .scale(s, s)
             .translate(x, y_pdf))
        base_page.merge_transformed_page(p.page, t, expand=False)

    os.makedirs(out_dir, exist_ok=True)
    final = os.path.join(out_dir, name + SUFFIX + ".pdf")
    png = os.path.join(out_dir, name + SUFFIX + ".png")
    # the Producer date and Ghostscript's own stamp make two runs on different
    # days differ in bytes, compare the PDFs rendered
    writer.add_metadata({"/Title": name + SUFFIX,
                         "/Producer": "compile_figures_NBD.py " +
                                      datetime.date.today().isoformat()})

    # the unembedded intermediate goes to the system temp folder, not into the
    # project, and is removed once Ghostscript has written the final file
    fd, raw = tempfile.mkstemp(prefix=name + "_", suffix=".pdf")
    with os.fdopen(fd, "wb") as fh:
        writer.write(fh)
    try:
        run_gs_embed(raw, final)
        run_gs_png(final, png, dpi=300)
    finally:
        try:
            os.remove(raw)
        except OSError:
            pass
    status = "fonts embedded, preview written"

    FIGSIZES.append((name, W / MM, Hpage / MM, min_pt, min_dpi))
    measure = []
    if min_pt is not None:
        measure.append(f"11 pt prints at >= {min_pt:.1f} pt")
    if min_dpi is not None:
        measure.append(f"raster at {min_dpi:.0f} dpi")
    print(f"  {name:<11} {W/MM:6.1f} x {Hpage/MM:6.1f} mm   {n_panels} panel(s)   "
          f"{', '.join(measure)}   {status}")


def write_report(out_dir, fname="NBD_panel_sizes.csv"):
    cols = ["figure", "letter", "key", "file", "kind", "canvas_in", "box_mm", "scale",
            "text_11pt_prints_at", "below_floor", "raster_dpi"]
    path = os.path.join(out_dir, fname)
    with open(path, "w", encoding="utf-8", newline="") as fh:
        fh.write(",".join(cols) + "\n")
        w = csv.DictWriter(fh, fieldnames=cols, quoting=csv.QUOTE_ALL, lineterminator="\n")
        for r in REPORT:
            w.writerow(r)
    return path


def run_main(only=None):
    """Build the main figures. Returns the list of (figure, reason) skipped."""
    print(f"Main figures, 190 mm wide, from {CM.SRC}")
    print(f"  -> {OUT_MAIN}\n")
    skipped = []
    for name, cols in CM.FIGURES.items():
        if only and name != only:
            continue
        try:
            build(name, cols, CM.P, CM.SRC, OUT_MAIN,
                  letters_on=(name not in CM.NO_LETTERS), model="columns",
                  width_mm=MAIN_WIDTH_MM,
                  layout_override=NBD_LAYOUT_MAIN.get(name))
        except PanelError as e:
            skipped.append((name, str(e)))
            print(f"  {name:<11} SKIPPED, {e}")
    # figures no longer in FIGURES, and figures skipped in this run, move to
    # _superseded/ so the submission folder never holds a stale file unmarked
    keep = {n + SUFFIX for n in CM.FIGURES} - {n + SUFFIX for n, _ in skipped}
    report_stale(prune_stale(OUT_MAIN, keep, prefix="Figure_"))
    return skipped


def run_supp(only=None):
    """Build the supplementary figures. Returns the list of (figure, reason) skipped."""
    print(f"\nSupplementary figures, fitted into {SUPP_BOX_MM[0]:.0f} x {SUPP_BOX_MM[1]:.0f} mm")
    print(f"  -> {OUT_SUPP}\n")
    skipped = []
    for name, rows in CS.FIGURES.items():
        if only and name != only:
            continue
        # the supplementary compiler lists ROWS of panels, letters row by row
        try:
            build(name, rows, CS.SP, None, OUT_SUPP,
                  letters_on=(name not in CS.NO_LETTERS), model="rows",
                  box_mm=SUPP_BOX_MM, letters_only_if_multi=True,
                  layout_override=NBD_LAYOUT_SUPP.get(name))
        except PanelError as e:
            skipped.append((name, str(e)))
            print(f"  {name:<11} SKIPPED, {e}")
    keep = {n + SUFFIX for n in CS.FIGURES} - {n + SUFFIX for n, _ in skipped}
    report_stale(prune_stale(OUT_SUPP, keep, prefix="Figure_S"))
    return skipped


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    only = sys.argv[2] if len(sys.argv) > 2 else None
    if which not in ("all", "main", "supp"):
        die(f"unknown argument '{which}'. Use all, main or supp, optionally followed by one figure name.")
    if GS is None:
        die("Ghostscript not found. It embeds the fonts and renders the previews, "
            "without it nothing written here is submission artwork. Install it "
            "(gs on PATH, or gswin64c.exe from ghostscript.com on Windows) and re-run.")
    print("Ghostscript:", GS)
    skipped = []
    if which in ("all", "main"):
        skipped += run_main(only)
        p = write_report(OUT_MAIN)
        REPORT.clear()
        print("\n  panel size report:", p)
    if which in ("all", "supp"):
        skipped += run_supp(only)
        p = write_report(OUT_SUPP)
        REPORT.clear()
        print("\n  panel size report:", p)
    if FIGSIZES:
        print("\nFigure sizes (mm), the smallest printed size of 11 pt panel text "
              "(vector panels) and the lowest resolution (raster panels):")
        for nm, w, h, m, d in FIGSIZES:
            pt = f"{m:4.1f} pt" + ("   <- below 7 pt" if m < TYPE_FLOOR_PT else "") \
                if m is not None else ""
            dp = f"{d:4.0f} dpi raster" if d is not None else ""
            print(f"  {nm:<11} {w:6.1f} x {h:6.1f}   {pt}{dp}")
    finish(skipped)
