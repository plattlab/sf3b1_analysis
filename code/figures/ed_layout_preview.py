#!/usr/bin/env python
"""Extended Data Figs 2-4 assembly: the final-size panel PDFs of the figure folder (SF3B1_PANELS_SUBDIR) placed on a
180-mm-wide page at their natural size (vector, no scaling), with bold lower-case panel letters (8 pt):
  ED2  b reads assigned per library | c genes per cell
       d mitochondrial fraction | e counts per cell | f assigned pegRNAs per cell
       g cells per pegRNA
  ED3  a cNMF stability vs k | b consensus clustering of the replicate components | c local-density filter
       d W: top-50 genes per program | e H: program usage per KO cell
       f cell-cycle phase composition
  ED4  a, b held-out d9 replicate: β scatter, per-program replication | c co-clustering of the Fig 2g profiles
       d profiles in clusters vs threshold over e variant similarity, d9 vs replicate | f top genes | g usage shifts
Rows are packed: every panel is clipped to its content (horizontally and vertically; a row's exact-size panels of one
page height to the union of their content, so their axes stay aligned), its content starts CLEAR mm right of its
letter, and a row's spare width is spread over the gaps between its items (the last ends at the right edge, gaps >=
NEXT_GAP). A ("stack", [panels]) item is a column of panels, each under its own letter band; a row is as tall as its
tallest item.
-> assembly/ED2.pdf, ED3.pdf, ED4.pdf (+ 200-dpi PNGs). Light (PyMuPDF only): python code/figures/ed_layout_preview.py
"""
import glob
import os
import sys
import fitz
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from panel_style import output_base, PANELS_SUBDIR

V = f"{output_base()}/{PANELS_SUBDIR}"
OUT = f"{V}/assembly"
os.makedirs(OUT, exist_ok=True)
PT = 72 / 25.4                                        # points per mm
PAD = 7.2                                             # save_pdf tight-bbox padding (0.1 in) on every side
PAGE_W, LETTER_PT = 180.0, 8.0                        # mm; 8-pt bold letters
CLEAR, NEXT_GAP = 2.5, 1.0                            # mm: content right of its letter | before the next one
INK = (35 / 255, 31 / 255, 32 / 255)                  # #231F20


def one(pattern):
    """The one panel matching a glob in the figure folder, relative to it."""
    hits = sorted(glob.glob(f"{V}/{pattern}"))
    if len(hits) != 1:
        sys.exit(f"expected one file for {pattern}: {hits}")
    return os.path.relpath(hits[0], V)


# per figure: rows of items (letter, panel); letter band and row gap (mm)
_Q, _D9, _CO = "ed2c-e_qc_dist/ed2c-e_qc_dist", "ed4abe_d9old/ed4abe_d9old", "ed4c-d_cluster_cutoff/ed4c-d_cluster_cutoff"
FIGS = {
    "ED2": ([[("b", "ed2b_mapping_rate/ed2b_mapping_rate.pdf"),
              ("c", f"{_Q}_n_genes.pdf")],
             [("d", f"{_Q}_pct_mt.pdf"),
              ("e", f"{_Q}_total_counts.pdf"),
              ("f", "ed2f_moi_distribution/ed2f_moi_distribution.pdf")],
             [("g", "ed2g_cells_per_guide/ed2g_cells_per_guide.pdf")]], 3.2, 3.0),
    "ED3": ([[("a", "ed3a_kselection/ed3a_kselection_stability.pdf"),
              ("b", "ed3b-c_module_stability/ed3b-c_module_stability_heatmap_third_plabels.pdf"),
              ("c", "ed3b-c_module_stability/ed3b-c_module_stability_density.pdf")],
             [("d", "ed3d_W_heatmap/ed3d_W_heatmap_score_noz_top50_short.pdf")],
             [("e", "ed3e_usage_matrix/ed3e_usage_matrix_raw_ko_ed.pdf")],
             [("f", "ed3f_cellcycle_composition/ed3f_cellcycle_composition_ko_3up.pdf")]], 2.8, 2.0),
    "ED4": ([[("a", f"{_D9}_scatter.pdf"), ("b", f"{_D9}_per_program.pdf"),
              ("c", f"{_CO}_coclustering.pdf")],
             [("stack", [("d", f"{_CO}_threshold.pdf"), ("e", f"{_D9}_similarity.pdf")]),
              ("f", one("ed4f_top_genes/*_p9top_p8top_p10top_top12_*.pdf")),
              ("g", one("ed4g_usage_shift/*usage_shift_clusters_1_5_2_linear_J.pdf"))]], 2.8, 2.0)}


def cropped(path):
    """The panel's page minus the tight-bbox padding; panels saved at exact size on a row grid (save_pdf exact=True,
    Keywords 'exact-size') are used whole, so their axes line up across the row."""
    doc = fitz.open(f"{V}/{path}")
    r = doc[0].rect
    if (doc.metadata or {}).get("keywords", "") == "exact-size":
        return doc, fitz.Rect(r)
    return doc, fitz.Rect(r.x0 + PAD, r.y0 + PAD, r.x1 - PAD, r.y1 - PAD)


def ink_box(path):
    """(left, top, right, bottom) of a panel's content (non-white pixels at 300 dpi) in mm within cropped()'s clip."""
    doc, clip = cropped(path)
    pix = doc[0].get_pixmap(dpi=300, clip=clip, alpha=False)
    a = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n)[..., :3]
    m = (a < 245).any(axis=2)
    cols, rows_ = np.flatnonzero(m.any(axis=0)), np.flatnonzero(m.any(axis=1))
    s = clip.width / PT / pix.width
    return cols[0] * s, rows_[0] * s, (cols[-1] + 1) * s, (rows_[-1] + 1) * s


def build(name, rows, band, row_gap):
    """One figure, its rows packed and justified; returns the number of problems."""
    nprob = 0
    flat = [it for row in rows for item in row for it in (item[1] if item[0] == "stack" else [item])]
    missing = [p for _, p in flat if not os.path.exists(f"{V}/{p}")]
    if missing:
        print(f"{name}: missing panels -> skipped: {missing}", flush=True)
        return 1
    info = {}                                         # path -> (doc, clip clipped to the content, w, h)
    box = {p: ink_box(p) for _, p in flat}
    for row in rows:                                  # a row's exact-size panels of one page height: union of content
        grp = {}
        for it in row:
            if it[0] != "stack" and (fitz.open(f"{V}/{it[1]}").metadata or {}).get("keywords", "") == "exact-size":
                grp.setdefault(round(cropped(it[1])[1].height, 1), []).append(it[1])
        for ps in grp.values():
            t, b = min(box[p][1] for p in ps), max(box[p][3] for p in ps)
            for p in ps:
                box[p] = (box[p][0], t, box[p][2], b)
    for _, p in flat:
        doc, clip = cropped(p)
        il, it_, ir, ib = box[p]
        y0, y1 = clip.y0 + it_ * PT, clip.y0 + ib * PT
        c = fitz.Rect(clip.x0 + il * PT, y0, clip.x0 + ir * PT, y1)
        info[p] = (doc, c, (ir - il), (y1 - y0) / PT)

    def size(item):                                   # (width, height) of an item, a stack's members one under another
        if item[0] == "stack":
            ws, hs = zip(*(size(m) for m in item[1]))
            return max(ws), sum(hs) + (len(hs) - 1) * (band + row_gap)
        return CLEAR + info[item[1]][2], info[item[1]][3]

    heights = [max(size(it)[1] for it in row) for row in rows]
    page_h = sum(heights) + len(rows) * band + row_gap * (len(rows) - 1)
    out = fitz.open()
    page = out.new_page(width=PAGE_W * PT, height=page_h * PT)
    print(f"{name}: page 180 x {page_h:.1f} mm (rows {', '.join(f'{h:.1f}' for h in heights)} mm + {band:g}-mm letter "
          f"bands + {row_gap:g}-mm gaps)", flush=True)

    def put(letter, p, x, y):                         # letter at (x, y); the panel's content CLEAR mm right of it
        page.insert_text(fitz.Point(x * PT, (y + band - 0.4) * PT), letter, fontname="hebo", fontsize=LETTER_PT,
                         color=INK)
        doc, c, w, h = info[p]
        tgt = fitz.Rect((x + CLEAR) * PT, (y + band) * PT, (x + CLEAR) * PT + c.width, (y + band) * PT + c.height)
        page.show_pdf_page(tgt, doc, 0, clip=c)
        print(f"  {letter}: {p}: content {w:.1f} x {h:.1f} mm at x {x + CLEAR:.1f}-{x + CLEAR + w:.1f} mm", flush=True)

    y = 0.0
    for row, h in zip(rows, heights):
        ws = [size(it)[0] for it in row]
        spare = PAGE_W - NEXT_GAP - sum(ws) - NEXT_GAP * (len(row) - 1)
        if spare < -1e-6:
            print(f"  ! row {''.join(it[0] if it[0] != 'stack' else ''.join(m[0] for m in it[1]) for it in row)}: "
                  f"{-spare:.1f} mm too wide", flush=True)
            nprob += 1
        gap = NEXT_GAP + (max(spare, 0.0) / (len(row) - 1) if len(row) > 1 else 0.0)
        x = 0.0
        for it, w in zip(row, ws):
            if it[0] == "stack":
                yy = y
                for m in it[1]:
                    put(m[0], m[1], x, yy)
                    yy += info[m[1]][3] + band + row_gap
            else:
                put(it[0], it[1], x, y)
            x += w + gap
        print(f"  row spare {spare:.1f} mm -> gaps {gap:.1f} mm", flush=True)
        y += h + band + row_gap
    out.save(f"{OUT}/{name}.pdf", no_new_id=True)     # no fresh random file ID: identical bytes on every run
    out[0].get_pixmap(dpi=200).save(f"{OUT}/{name}.png")
    print(f"  wrote {OUT}/{name}.pdf (+ .png)", flush=True)
    return nprob


problems = sum(build(n, *spec) for n, spec in FIGS.items())
print(f"DONE -> {OUT}; {problems} problem(s)", flush=True)
