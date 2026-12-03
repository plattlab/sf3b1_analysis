#!/usr/bin/env python
"""Fig 2 assembly: the final-size panel PDFs of the figure folder (SF3B1_PANELS_SUBDIR) placed on a 180-mm-wide page at
their natural size (vector, no scaling), with bold panel letters a-h (8 pt):
  row 1  a LDA of the Mixscape cells, one colour per variant | b overview schematic | c W, top genes per program
  row 2  d β heatmap | e apoptosis vs fitness over f cell cycle (stacked)
  row 3  g consensus clusters | h signature heatmap
Each panel is cropped by the 0.1-in padding of save_pdf's tight bounding box and placed under a letter band, 2.5 mm
right of its letter; a is centred in its slot and row, and the heatmap matrices of d and g are left-aligned. A panel
wider than its slot is outlined red and reported.
-> assembly/Fig2.pdf, and assembly/Fig2_a-centered.pdf whose a draws the far cells closer to the control centroid and
is centred on it (+ 200-dpi PNGs). Light (PyMuPDF only): python code/figures/fig2_layout_preview.py
"""
import glob
import os
import sys
import fitz

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from panel_style import output_base, PANELS_SUBDIR

V = f"{output_base()}/{PANELS_SUBDIR}"
OUT = f"{V}/assembly"
os.makedirs(OUT, exist_ok=True)
PT = 72 / 25.4                                        # points per mm
PAD = 7.2                                             # save_pdf tight-bbox padding (0.1 in) on every side
PAGE_W, ROW_GAP = 180.0, 3.0                          # mm
BAND, LETTER_PT = 2.8, 8.0                            # mm letter band above each row / stacked panel; 8-pt bold letters
CLEAR = 2.5                                           # mm between a letter and its panel (8-pt bold letters <= 1.8 mm)
INK = (35 / 255, 31 / 255, 32 / 255)                  # #231F20


def one(pattern):
    """The one panel matching a glob in the figure folder, relative to it."""
    hits = sorted(glob.glob(f"{V}/{pattern}"))
    if len(hits) != 1:
        sys.exit(f"expected one file for {pattern}: {hits}")
    return os.path.relpath(hits[0], V)


SCHEM = "fig2b_overview_schematic/fig2b_overview_schematic.pdf"
WCUT = "fig2c_W_blocks/fig2c_W_blocks_rows_cut_top50_79.5x50mm.pdf"
BETA = "fig2d_beta/fig2d_beta_varmajor_pos_gated.pdf"
SCAT = ["fig2e_apoptosis_fitness/fig2e_fit_v1_p9_vs_ntcratio_d6.pdf", "fig2f_cell_cycle/fig2f_cc_v4_module_vs_G1.pdf"]
G = "fig2g_data_clusters/fig2g_dataclusters_gated_consensus0.9_70pct_square_mono_compact_daystrip_btop.pdf"
H = one("fig2h_signature_heatmap/*_p9setlvl_p8setlvl_p10setlvl_s5x10_*.pdf")   # (the name carries the cluster ids)


def rows_for(a):
    """[(x_mm, slot_w_mm, [panel paths stacked top->bottom], [letters]), ...] per row."""
    return [[(0, 48, [a], ["a"]), (48, 50, [SCHEM], ["b"]), (98, 82, [WCUT], ["c"])],
            [(0, 110, [BETA], ["d"]), (110, 70, SCAT, ["e", "f"])],
            [(0, 108.0, [G], ["g"]), (108.0, 72.0, [H], ["h"])]]


def matrix_x(path):
    """(left, right) of the panel's largest embedded raster (the heatmap matrix), in mm from the cropped panel's
    left edge."""
    doc = fitz.open(f"{V}/{path}")
    info = [i for i in doc[0].get_image_info() if i["bbox"]]
    if not info:
        return None
    b = max(info, key=lambda i: (i["bbox"][2] - i["bbox"][0]) * (i["bbox"][3] - i["bbox"][1]))["bbox"]
    return ((b[0] - PAD) / PT, (b[2] - PAD) / PT)


def cropped(path):
    doc = fitz.open(f"{V}/{path}")
    r = doc[0].rect
    return doc, fitz.Rect(r.x0 + PAD, r.y0 + PAD, r.x1 - PAD, r.y1 - PAD)


ALIGN = [(1, 0), (2, 0)]                              # (row, slot) pairs whose matrices are left-aligned: d, g

for name, a in (("Fig2", "fig2a_combined_lda/fig2a_combined_lda_per_variant.pdf"),
                ("Fig2_a-centered", "fig2a_combined_lda/fig2a_combined_lda_per_variant_centered.pdf")):
    rows = rows_for(a)
    mx = {rs: matrix_x(rows[rs[0]][rs[1]][2][0]) for rs in ALIGN}
    left = max(v[0] for v in mx.values() if v)
    shift = {rs: (left - v[0]) if v else 0.0 for rs, v in mx.items()}   # mm added to the slot x
    print(f"{name}: matrices " + ", ".join(f"row {r + 1}: {v[0]:.1f}-{v[1]:.1f} mm (width {v[1] - v[0]:.1f})"
                                           for (r, _), v in mx.items() if v), flush=True)
    # row height = tallest slot (a stack adds its panels plus a letter band between them)
    heights = [max(sum(cropped(p)[1].height for p in paths) / PT + BAND * (len(paths) - 1) for _, _, paths, _ in row)
               for row in rows]
    page_h = sum(heights) + BAND * len(rows) + ROW_GAP * (len(rows) - 1)
    out = fitz.open()
    page = out.new_page(width=PAGE_W * PT, height=page_h * PT)
    print(f"{name}: page 180 x {page_h:.1f} mm (rows {', '.join(f'{h:.1f}' for h in heights)} mm "
          f"+ {BAND:g}-mm letter bands + gaps)", flush=True)
    y = 0.0
    for ri, (row, h) in enumerate(zip(rows, heights)):
        for si, (x, w, paths, letters) in enumerate(row):
            dx = shift.get((ri, si), 0.0)
            yy = y
            for p, letter in zip(paths, letters):
                page.insert_text(fitz.Point(x * PT, (yy + 2.5) * PT), letter, fontname="hebo", fontsize=LETTER_PT,
                                 color=INK)
                doc, clip = cropped(p)
                top = (yy + BAND) * PT
                ox = dx + CLEAR                                       # mm right of the slot x
                if letter == "a":                                     # centred in its slot (after the clearance)
                    ox += max(0.0, (w - ox - clip.width / PT) / 2)    # and in the row height
                    top += max(0.0, (h - clip.height / PT) / 2) * PT
                tgt = fitz.Rect((x + ox) * PT, top, (x + ox) * PT + clip.width, top + clip.height)
                page.show_pdf_page(tgt, doc, 0, clip=clip)
                if clip.width + ox * PT > w * PT + 0.5:
                    page.draw_rect(tgt, color=(1, 0, 0), width=0.6)
                    print(f"  ! {p}: {clip.width / PT:.1f} mm wide > slot {w} mm", flush=True)
                print(f"  {letter}: {p}: {clip.width / PT:.1f} x {clip.height / PT:.1f} mm (slot {w} mm)", flush=True)
                yy += BAND + clip.height / PT
        y += BAND + h + ROW_GAP
    out.save(f"{OUT}/{name}.pdf", no_new_id=True)     # no fresh random file ID: identical bytes on every run
    out[0].get_pixmap(dpi=200).save(f"{OUT}/{name}.png")
    print(f"  wrote {OUT}/{name}.pdf (+ .png)", flush=True)
print("DONE ->", OUT, flush=True)
