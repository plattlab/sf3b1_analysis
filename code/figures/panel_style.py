"""Shared style of the manuscript panels (Fig 2, Extended Data Figs 2-4).

Every figure script imports from here and calls `apply_manuscript_style()`, so all panels share one look: Helvetica
7 pt, 0.2-pt axes and ticks in the ink #231F20, the five-hue palette below with one colour scale per kind of quantity,
and editable vector PDFs (Type-42 text). Change a convention here, not per script.
"""
import glob
import os as _os
import re as _re
import sys as _sys

import matplotlib as mpl

# Make `code/` importable so panel scripts (and this module) can `from sc_paths import ...`.
_CODE_DIR = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # .../code
if _CODE_DIR not in _sys.path:
    _sys.path.insert(0, _CODE_DIR)

MM = 1 / 25.4  # mm -> inches

# Linux clusters often have no Helvetica (only DejaVu Sans): SF3B1_FONT_DIR (slurm/config.sh) may point at a folder of
# Helvetica*.ttf faces (family name "Helvetica"; the manuscript figures used faces extracted from macOS Helvetica.ttc)
# and/or Arial*.ttf as a fallback, which are registered before plotting. Unset: the system fonts (macOS has both).
_FONT_DIR = _os.environ.get("SF3B1_FONT_DIR", "")


def _register_fonts():
    """Register real Helvetica (then Arial) faces so cluster renders embed Helvetica, not DejaVu.

    Helvetica*.ttf are the regular/bold/oblique/bold-oblique faces (family "Helvetica"); with them
    present matplotlib resolves the "Helvetica"-first sans-serif stack to genuine Helvetica.
    """
    try:
        import matplotlib.font_manager as fm
        if not _FONT_DIR:
            return
        for ttf in sorted(glob.glob(f"{_FONT_DIR}/Helvetica*.ttf")) + sorted(glob.glob(f"{_FONT_DIR}/Arial*.ttf")):
            try:
                fm.fontManager.addfont(ttf)
            except Exception:
                pass
    except Exception:
        pass


FONT_SIZE = 7.0          # every text (the figures' 7-pt floor; bold text, where used, is 8 pt)
INK = "#231F20"          # text and line colour: the rich black of Fig 1
CONTROL_NAME = "control"  # display name of the NTC / intergenic control


def cap(s):
    """Display form of an axis title / legend entry / colour-bar label: first character upper-cased, the rest left
    alone, so gene, program and day identifiers (p8, d9, mRNA, pegRNA) keep their case."""
    s = str(s)
    return s[:1].upper() + s[1:]


def disp(v):
    """Display label: the NTC / intergenic control is shown as CONTROL_NAME; everything else unchanged."""
    return CONTROL_NAME if str(v) in ("NTC", "intergenic") else v


def apply_manuscript_style():
    """Global panel style: Helvetica 7 pt (titles, labels, legends), 0.2-pt axes / ticks in INK, no top / right spine,
    white background, editable vector PDF."""
    _register_fonts()
    mpl.rcParams.update({
        # editable text in Illustrator (Type-42 TrueType, never Type-3 / outlines)
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
        "font.size": FONT_SIZE, "axes.titlesize": FONT_SIZE, "axes.labelsize": FONT_SIZE,
        "xtick.labelsize": FONT_SIZE, "ytick.labelsize": FONT_SIZE,
        "legend.fontsize": FONT_SIZE, "legend.title_fontsize": FONT_SIZE,
        "text.color": INK, "axes.labelcolor": INK,
        "xtick.color": INK, "ytick.color": INK, "axes.edgecolor": INK,
        "axes.linewidth": 0.2, "patch.linewidth": 0.2, "lines.linewidth": 0.75,
        "xtick.major.width": 0.2, "ytick.major.width": 0.2,
        "xtick.minor.width": 0.2, "ytick.minor.width": 0.2,
        "xtick.major.size": 2, "ytick.major.size": 2,
        "xtick.direction": "out", "ytick.direction": "out",
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": False, "figure.dpi": 300, "savefig.dpi": 600,
        "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
        "savefig.bbox": "tight", "savefig.transparent": False,
        # any mathtext ($...$) also in Helvetica, so no DejaVu glyphs end up in the PDFs
        "mathtext.fontset": "custom", "mathtext.rm": "Helvetica", "mathtext.it": "Helvetica:italic",
        "mathtext.bf": "Helvetica:bold", "mathtext.sf": "Helvetica", "mathtext.default": "regular",
    })


# The figure folder in the output tree: SF3B1_PANELS_SUBDIR (slurm/submit_figures.sh sets it to FIG_ROOT).
PANELS_SUBDIR = _os.environ.get("SF3B1_PANELS_SUBDIR", "manuscript_figures")

# ── panel folder / file names ──────────────────────────────────────────────────────────────────────────────────────
# Each panel has one folder named by its figure slot, and its files carry the same slot prefix (panel_file renames
# them). Keys are the names of the scripts that render the panels.
_PANEL_DIR = {
    "fig2b_combined_lda": "fig2a_combined_lda",                    # Fig 2
    "fig2_overview_schematic": "fig2b_overview_schematic",
    "fig2_W_blocks": "fig2c_W_blocks",
    "fig2c_module_beta_heatmap": "fig2d_beta",
    "fig2d_apoptosis_fitness": "fig2e_apoptosis_fitness",
    "fig2d_cell_cycle": "fig2f_cell_cycle",
    "fig2e_data_clusters": "fig2g_data_clusters",
    "fig2_signature_heatmap": "fig2h_signature_heatmap",
    "ed2_mapping_rate": "ed2b_mapping_rate",                       # Extended Data Fig 2
    "ed2_qc_dist": "ed2c-e_qc_dist",
    "ed2_moi_distribution": "ed2f_moi_distribution",
    "ed2_cells_per_guide": "ed2g_cells_per_guide",
    "ed3_kselection": "ed3a_kselection",                           # Extended Data Fig 3
    "ed3_module_stability": "ed3b-c_module_stability",
    "fig2_W_heatmap": "ed3d_W_heatmap",
    "fig2_usage_matrix": "ed3e_usage_matrix",
    "ed2_cellcycle_composition": "ed3f_cellcycle_composition",
    "ed3_d9old": "ed4abe_d9old",                                   # Extended Data Fig 4
    "ed_cluster_cutoff": "ed4c-d_cluster_cutoff",
    "fig2_signature_heatmap_ed4f": "ed4f_top_genes",               # (fig2_signature_heatmap.py, ED4 f)
    "fig2h_usage_scatter": "ed4g_usage_shift",
    "ed_cluster_stability_table": "EDx_cluster_table",             # per-cluster robustness table (no figure slot)
}
_FIGTOK = _re.compile(r"^(?:fig2[a-z]?|ed2[a-z]?|ed3[a-z]?|ed)_")   # a script's working figure prefix in a file name
_SLOT = _re.compile(r"^((?:fig2|ed[2-4])[a-z]+(?:-[a-z])?|EDx)_")    # slot of a panel folder (fig2c, ed2c-e, ed4abe, EDx)


def panel_dir(name):
    """Folder of a panel (named by its figure slot), by the name of the script that renders it."""
    return _PANEL_DIR[name]


def panel_file(path):
    """File name matching its panel folder: the folder's slot replaces the script's working figure prefix
    (fig2b_combined_lda_... -> fig2a_combined_lda_...) or, if the name has none, is put in front of it."""
    d, f = _os.path.split(path)
    m = _SLOT.match(_os.path.basename(d))
    if not m:
        raise ValueError(f"{d} is not a panel folder")
    return _os.path.join(d, _FIGTOK.sub(m.group(1) + "_", f) if _FIGTOK.match(f) else f"{m.group(1)}_{f}")


# ── pipeline base paths (code/sc_paths.py, code/conf/nb_paths.yaml) ───────────
# Panels resolve their bases through these helpers instead of hard-coded paths: output_base()/panels_base() = the
# output tree of the run (SF3B1_OUT), cnmf_base()/raw_root() = the inputs (SF3B1_CNMF / SF3B1_DATA).
def _paths():
    from sc_paths import load_paths
    return load_paths()


def output_base():
    """Base holding the SC notebook outputs that panels read (the output tree of the run)."""
    return str(_paths().output_notebooks)


def cnmf_base():
    """Base holding the reused cNMF factorization dirs (never redirected)."""
    return str(_paths().cnmf_base)


def raw_root():
    """Project root holding output/ (cyto mapper) and metadata/ (never redirected)."""
    return str(_paths().raw_root)


def panels_base():
    """Base under which the figure folder SF3B1_PANELS_SUBDIR (with its _qc_cache) is written."""
    return str(_paths().panels_base)


def score_annot_base():
    """Program annotation (nb6 §8-12): genes ranked by gene_spectra_score,
    GO / Hallmark / Reactome by preranked GSEA ({go,hallmark,reactome}_fgsea/); GO and Reactome also as
    non-redundant sets (*_score_pruned.tsv)."""
    return f"{output_base()}/6_cnmf_module_analysis_d4d6d9_15_score_annotation_gsea"


# ── cNMF program labels ────────────────────────────────────────────────────────
# Abbreviated from the rule-based annotation (gene_spectra_score, preranked GSEA on GO / Hallmark / Reactome, labels
# read from each program's top-10 positive-NES terms; nb6, program annotation).
# The ONE source for every panel that names programs: change a label here, not per script.
PROGRAM_LABEL = {
    0: "Ribosome biogenesis", 1: "Proteostasis", 2: "Lipid metabolism",
    3: "Chromosomal organization", 4: "Biosynthesis", 5: "S phase/replication",
    6: "G2/M mitosis", 7: "ISR/aa metabolism", 8: "Chromatin/mRNA process.", 9: "Morphogenesis",
    10: "Vesicle trafficking", 11: "(Neuro)development", 12: "ECM/surfaceome",
    13: "MT transcripts", 14: "HSR/chaperones",
}

# Acronyms restored after MSigDB names are lower-cased for display ("DNA replication", not "Dna replication").
_ACRONYM = {"dna": "DNA", "rna": "RNA", "mrna": "mRNA", "ncrna": "ncRNA", "trna": "tRNA", "rrna": "rRNA",
            "mirna": "miRNA", "snrna": "snRNA", "snorna": "snoRNA", "snrnp": "snRNP", "atp": "ATP",
            "nadh": "NADH", "nadph": "NADPH", "uv": "UV", "er": "ER", "myc": "MYC", "e2f": "E2F",
            "g2m": "G2M", "g1": "G1", "g2": "G2", "mtorc1": "mTORC1", "torc2": "TORC2", "tnfa": "TNFA",
            "nfkb": "NF-kB", "hsf1": "HSF1", "hsp90": "HSP90", "srebf": "SREBF", "srebp": "SREBP",
            "atf4": "ATF4", "atf6": "ATF6", "atr": "ATR", "rho": "RHO", "gtpases": "GTPases", "gtpase": "GTPase",
            "ifn": "IFN", "emt": "EMT", "upr": "UPR", "ros": "ROS", "tca": "TCA", "hcmv": "HCMV",
            "cenpa": "CENPA", "kras": "KRAS", "tgf": "TGF", "wnt": "WNT", "il2": "IL2", "stat5": "STAT5",
            "il6": "IL6", "jak": "JAK", "stat3": "STAT3", "pi3k": "PI3K", "akt": "AKT", "mtor": "mTOR",
            "p53": "p53", "bmp": "BMP", "nfe2l2": "NFE2L2", "srp": "SRP", "ecm": "ECM", "hdr": "HDR",
            "wdr5": "WDR5", "atpases": "ATPases"}


_ACRONYM_FORMS = set(_ACRONYM.values())


def cap_first(s):
    """Capitalize the first letter unless the label starts with an acronym (mRNA, p53, ...)."""
    if not s or s.split(" ", 1)[0] in _ACRONYM_FORMS or not s[0].islower():
        return s
    return s[0].upper() + s[1:]


def term_label(t, cap=True):
    """Display name of an MSigDB term: prefix stripped, lower-cased, acronyms restored, first letter
    capitalized (cap=True) unless it starts with an acronym."""
    import re
    s = re.sub(r"^(HALLMARK|REACTOME|GOBP|GOCC|GOMF)_", "", str(t)).replace("_", " ").lower()
    s = (" ".join(_ACRONYM.get(w, w) for w in s.split(" ")).replace("UV a", "UV-A").replace("UV b", "UV-B")
         .replace(" p type ", " P-type "))
    return cap_first(s) if cap else s


# ── palette ──────────────────────────────────────────────────────────────────────────────────────────────────────
# Only these five hues (the variant and pathway colours of Fig 1), their white tints / ink shades, and greys appear
# in a panel. Everything below derives from them.
BLUE, ORANGE, GREEN, RED, PURPLE = "#467DB8", "#F5B452", "#019E73", "#E1475E", "#882D77"
GREY_L, GREY, GREY_D = "#D6D7D7", "#A8A9AA", "#606163"     # Fig 1 greys (+ a light tint of them)
WHITE = "#FFFFFF"


def tint(c, f):
    """Palette colour c mixed with white: f = 1 -> c, f = 0 -> white (a lighter shade of the same hue)."""
    c = c.lstrip("#")
    rgb = [int(c[i:i + 2], 16) for i in (0, 2, 4)]
    return "#" + "".join(f"{round(255 - f * (255 - v)):02X}" for v in rgb)


def shade(c, f):
    """Palette colour c mixed with the ink #231F20: f = 1 -> c, f = 0 -> ink (a darker shade of the same hue)."""
    c, k = c.lstrip("#"), "231F20"
    rgb, ink = [int(c[i:i + 2], 16) for i in (0, 2, 4)], [int(k[i:i + 2], 16) for i in (0, 2, 4)]
    return "#" + "".join(f"{round(n + f * (v - n)):02X}" for v, n in zip(rgb, ink))


def _lab(hexcol):
    """sRGB hex -> CIELAB (D65), for colour distances."""
    import numpy as np
    c = np.array([int(hexcol.lstrip("#")[i:i + 2], 16) for i in (0, 2, 4)]) / 255.0
    c = np.where(c > 0.04045, ((c + 0.055) / 1.055) ** 2.4, c / 12.92)
    xyz = np.array([[0.4124, 0.3576, 0.1805], [0.2126, 0.7152, 0.0722], [0.0193, 0.1192, 0.9505]]) @ c
    xyz = xyz / np.array([0.95047, 1.0, 1.08883])
    fx = np.where(xyz > 0.008856, np.cbrt(xyz), 7.787 * xyz + 16 / 116)
    return np.array([116 * fx[1] - 16, 500 * (fx[0] - fx[1]), 200 * (fx[1] - fx[2])])


# per-variant colours: the five palette hues at five lightness levels (shades towards the ink, tints towards white)
VARIANT_LEVELS = [lambda c: shade(c, 0.55), lambda c: shade(c, 0.78), lambda c: c, lambda c: tint(c, 0.72),
                  lambda c: tint(c, 0.48)]


def variant_colors(variants, centroids, reds=()):
    """{variant: colour}, one per variant, from the palette hues at different lightness. Variants in `reds` (the
    nonsense variants) take the purple family (their class colour), all others blue / yellow / green / red.
    Colours are handed out so that variants whose centroids are close get the most different colours:
    variants in order of crowding (nearest-neighbour distance, smallest first), each taking the free colour of its
    pool that maximises the smallest CIELAB distance to the colours of its 4 nearest already-coloured neighbours."""
    import numpy as np
    variants = list(variants)
    pools = {"red": [lv(PURPLE) for lv in VARIANT_LEVELS],
             "other": [lv(h) for h in (BLUE, ORANGE, GREEN, RED) for lv in VARIANT_LEVELS]}
    P = np.array([centroids[v] for v in variants], float)
    D = np.sqrt(((P[:, None] - P[None]) ** 2).sum(-1)); np.fill_diagonal(D, np.inf)
    out, used = {}, set()
    for i in np.argsort(D.min(1), kind="stable"):
        v = variants[i]
        pool = [c for c in pools["red" if v in set(reds) else "other"] if c not in used]
        if not pool:                                   # more variants than colours: reuse, still spread
            pool = pools["red" if v in set(reds) else "other"]
        nb = [variants[j] for j in np.argsort(D[i]) if variants[j] in out][:4]
        ref = [_lab(out[n]) for n in nb] or [_lab(c) for c in out.values()]
        score = [min((np.linalg.norm(_lab(c) - r) for r in ref), default=0.0) for c in pool]
        out[v] = pool[int(np.argmax(score))]
        used.add(out[v])
    return out


# Variant consequence class. Data labels use 'nonsynonymous' (= missense); both keys map to the same colour.
# 'intergenic' is the NTC control. Nonsense is dark purple, so no class colour repeats the red of the beta / LFC scale.
CLASS_COLORS = {"nonsense": PURPLE,
                "missense": ORANGE, "nonsynonymous": ORANGE,
                "synonymous": GREEN,
                "intergenic": BLUE, "NTC": BLUE}


def variant_class(v):
    """Consequence class from the protein-change name (as fig2b_combined_lda): 'G241*' nonsense, 'L538L' synonymous,
    other X<n>Y missense; the control (NTC / intergenic / control) is 'intergenic'."""
    import re
    if str(v) in ("NTC", "intergenic", CONTROL_NAME):
        return "intergenic"
    m = re.match(r"^([A-Za-z])(\d+)([A-Za-z*])$", str(v))
    if not m:
        return "missense"
    return "nonsense" if m.group(3) == "*" else ("synonymous" if m.group(1).upper() == m.group(3).upper() else "missense")


# days: tints of the Fig 1 dark grey, a neutral ramp that is on no data scale (strips / keys)
DAY_SAT = {"d4": 0.35, "d6": 0.65, "d9": 1.0}
DAYCOL = {d: tint(GREY_D, f) for d, f in DAY_SAT.items()}


def on_color(c):
    """Text colour (INK or white) with the higher contrast on a filled patch of colour c (WCAG: relative luminance
    above ~0.18 -> ink)."""
    c = c.lstrip("#")
    lin = [(v / 12.92) if v <= 0.04045 else ((v + 0.055) / 1.055) ** 2.4 for v in (int(c[i:i + 2], 16) / 255
                                                                                    for i in (0, 2, 4))]
    return INK if 0.2126 * lin[0] + 0.7152 * lin[1] + 0.0722 * lin[2] > 0.179 else "white"


# cell-cycle phases: tints of the palette purple (G1 light -> G2M full), on no scale the phase strips sit beside
PHASECOL = {"G1": tint(PURPLE, 0.3), "S": tint(PURPLE, 0.62), "G2M": PURPLE}

# Colour SCALES — one per kind of quantity, so the same colours never mean two different things:
#   effect vs control (beta, usage delta, expression vs control)  blue - white - red      CMAP_EFFECT
#   similarity (Pearson r between profiles; distances reversed)    purple - white - green  CMAP_SIM
#   cNMF factor content (usage H, gene scores W; >= 0)              blue -> green -> yellow CMAP_CONTENT
from matplotlib.colors import LinearSegmentedColormap as _LSC
CMAP_EFFECT = _LSC.from_list("sf3b1_effect", [BLUE, WHITE, RED], N=256)
CMAP_SIM = _LSC.from_list("sf3b1_similarity", [PURPLE, WHITE, GREEN], N=256)
CMAP_CONTENT = _LSC.from_list("sf3b1_content", [BLUE, GREEN, ORANGE], N=256)
CMAP_GREY = _LSC.from_list("sf3b1_grey", [WHITE, GREY_D], N=256)

BETA_CMAP, BETA_LIM = CMAP_EFFECT, 3   # cNMF regression beta, clamped at +-3

# β = the depth-adjusted KO - control difference in program usage. Colour bars that correlate whole β profiles (the
# vectors (β_1, ..., β_15) of variant-day pairs; Fig 2g, ED4 e) say so in words: mathtext subscripts would render at
# 70 % of the font size. ED4 b correlates one program's β across variants.
LAB_R_BETA = "r (β profiles)"
LAB_R_BETA_REP = "r (β), d9 vs replicate"


def pname(p):
    """Display name of a cNMF program: 1-based. Data keep cNMF's 0-based ids (program_0 .. program_14); every panel
    shows p1 .. p15. Accepts an int or 'program_N'."""
    p = int(str(p).replace("program_", "").lstrip("p")) if not isinstance(p, (int,)) else p
    return f"p{p + 1}"


def orient_up(order):
    """A tree (leaf) order of programs read so that the numbers run from low at the top / left to high at the bottom /
    right. A dendrogram can be flipped at its root without changing the clustering, so the order is reversed when it
    starts with the higher numbers."""
    import numpy as np
    o = [int(x) for x in order]
    return o[::-1] if (len(o) > 1 and np.corrcoef(np.arange(len(o)), o)[0, 1] < 0) else o


def prog_order():
    """Programs on a program axis, top -> bottom (left -> right): p1 .. p15 (0-based ids 0 .. 14)."""
    return list(range(15))


def variant_pos(v):
    """Residue number of a variant name ('A1076V' -> 1076, 'G241*' -> 241); the control sorts first (-1)."""
    import re
    if str(v) in ("NTC", "intergenic", CONTROL_NAME):
        return -1
    m = re.search(r"(\d+)", str(v))
    return int(m.group(1)) if m else 10 ** 9


# ── Fig 2 variant clustering: the variant|day profiles of these days are clustered (code/variant_clusters/) ─────────
CLUSTER_DAYS = ["d4", "d6", "d9"]


def order_variants(variants):
    """Variant names in display order: the control first, then by residue position."""
    variants = list(dict.fromkeys(variants))
    ctrl = [v for v in variants if variant_pos(v) == -1]
    return ctrl + sorted([v for v in variants if variant_pos(v) != -1], key=lambda v: (variant_pos(v), str(v)))


def spread(targets, gap):
    """1-D label de-overlap: positions closest (least squares) to the sorted targets with consecutive gaps
    >= gap — isotonic regression (pool-adjacent-violators) of targets - i*gap."""
    import numpy as np
    t = np.asarray(targets, float) - gap * np.arange(len(targets))
    vals, cnt = [], []
    for v in t:
        vals.append(v); cnt.append(1)
        while len(vals) > 1 and vals[-2] > vals[-1]:
            v2, c2 = vals.pop(), cnt.pop()
            v1, c1 = vals.pop(), cnt.pop()
            vals.append((v1 * c1 + v2 * c2) / (c1 + c2)); cnt.append(c1 + c2)
    return np.repeat(vals, cnt) + gap * np.arange(len(targets))


def diag_block_labels(ax, x_lo, x_hi, y_c, texts, ux, uy, n_y, split=None, gap_mm=2.85, stub_mm=1.2,
                      run_mm=2.4, pad_mm=0.5, clear_mm=0.8, fontsize=None, lw=0.5, box_alpha=0.7,
                      align="stair", x_bounds=None, edge_mm=0.6, ls="-"):
    """In-panel labels for blocks on a heatmap diagonal (module-stability / W panels), blocks given top -> bottom.
    Blocks whose centre is in the top half (y_c < split, default n_y / 2; y axis pointing down) are labelled to the
    RIGHT of their right edge x_hi, the rest to the LEFT of their left edge x_lo, with a leader (bent only if labels
    had to be spread >= gap_mm apart). Labels sit on a semi-transparent white box (readable on red, background still
    visible). align="stair": each text right next to its block, clear (clear_mm) of the neighbouring diagonal block.
    align="columns" (needs x_bounds = the panel's x limits): right-hand labels left-aligned in one column whose
    longest label ends edge_mm inside the right boundary, left-hand labels left-aligned edge_mm inside the left
    boundary (falls back to "stair" if a column would cover a block). ux / uy = data units per mm along x / y."""
    import numpy as np
    fontsize = FONT_SIZE if fontsize is None else fontsize
    x_lo, x_hi, y_c = (np.asarray(a, float) for a in (x_lo, x_hi, y_c))
    split = n_y / 2 if split is None else split
    groups = ((np.flatnonzero(y_c < split), 1), (np.flatnonzero(y_c >= split), -1))
    box = dict(boxstyle="square,pad=0.08", facecolor="white", edgecolor="none", alpha=box_alpha)
    wid = None
    if align == "columns" and x_bounds is not None:   # label widths in data units
        fig = ax.figure
        r = fig.canvas.get_renderer()
        wid = []
        for s_ in texts:
            t = ax.text(0, 0, s_, fontsize=fontsize)
            wid.append(t.get_window_extent(r).width / fig.dpi * 25.4 * ux); t.remove()
        wid = np.array(wid)
        top, bot = groups[0][0], groups[1][0]
        xcol = x_bounds[1] - edge_mm * ux - (wid[top].max() if len(top) else 0.0)
        xl = x_bounds[0] + edge_mm * ux
        if (len(top) and xcol - pad_mm * ux <= x_hi[top].max()) or \
           (len(bot) and np.any(xl + wid[bot] + pad_mm * ux >= x_lo[bot])):
            wid = None                                # a column would cover a block -> staircase
    out = []
    for grp, d in groups:
        ys = spread(y_c[grp], gap_mm * uy)
        for k, y in zip(grp, ys):
            x0 = x_hi[k] if d > 0 else x_lo[k]
            if wid is not None:                       # columns: left-aligned text at a common x
                xt = xcol if d > 0 else xl
                x2 = xt - pad_mm * ux if d > 0 else xt + wid[k] + pad_mm * ux
                ha = "left"
            else:
                reach = (stub_mm + run_mm + pad_mm) * ux
                if d > 0:
                    xt = max(x0 + reach, x_hi[k + 1] + clear_mm * ux) if k + 1 < len(x_hi) else x0 + reach
                else:
                    xt = min(x0 - reach, x_lo[k - 1] - clear_mm * ux) if k > 0 else x0 - reach
                x2, ha = xt - d * pad_mm * ux, ("left" if d > 0 else "right")
            x1 = x0 + d * min(stub_mm * ux, abs(x2 - x0) / 2)
            ax.plot([x0, x1, x2], [y_c[k], y_c[k], y], color=INK, linewidth=lw, linestyle=ls, clip_on=False, zorder=6)
            out.append(ax.text(xt, y, texts[k], ha=ha, va="center", fontsize=fontsize, color=INK, clip_on=False,
                               zorder=7, bbox=box))
    return out


def ylabel_left_of(fig, ax, artists, text, gap_mm=1.0):
    """Set ax's y label so it sits left of the axes AND of every artist that runs past its left edge
    (e.g. in-panel labels overflowing the frame)."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    ax_x0 = ax.get_window_extent(r).x0
    x0 = min([ax_x0] + [a.get_window_extent(r).x0 for a in artists])
    ax.set_ylabel(text)
    ax.yaxis.set_label_coords((x0 - ax_x0) / ax.get_window_extent(r).width - gap_mm * MM * fig.dpi
                              / ax.get_window_extent(r).width, 0.5)


def scatter_frame(fig, ax, label, wmm, hmm):
    """Margins (mm) and y label of the fixed-size Fig 2e / 2f scatters (stacked in the assembly, so they share the
    margins and their y axes stay aligned): the label is rotated beside the axis, one line per given line ('\\n'),
    centred on the axes and moved down only as far as needed to stay inside the figure. Warns when the label comes
    closer than 0.5 mm to ax's y tick labels. Returns (L, R, B, T) in mm."""
    L, T = 14.0, 1.5
    R, B = 1.5, 7.5
    fig.subplots_adjust(left=L / wmm, right=1 - R / wmm, bottom=B / hmm, top=1 - T / hmm)
    yc = (B + (hmm - B - T) / 2) / hmm                       # axes centre (figure fraction)
    t = fig.text(0.3 / wmm, yc, label, rotation=90, ha="left", va="center", multialignment="center",
                 fontsize=FONT_SIZE)
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    bb, px = t.get_window_extent(r), MM * fig.dpi              # px per mm
    over = bb.y1 - (fig.bbox.height - 0.2 * px)
    if over > 0:
        t.set_y(yc - over / fig.bbox.height)
    ticks = [tl.get_window_extent(r).x0 for tl in ax.get_yticklabels() if tl.get_visible() and tl.get_text()]
    if ticks and min(ticks) - bb.x1 < 0.5 * px:
        print(f"  ! y label {label!r} within {(min(ticks) - bb.x1) / px:.1f} mm of the tick labels "
              f"(raise its left margin)", flush=True)
    return L, R, B, T


def subsample_tag(stabdir):
    """Folder / file suffix of a cell-subsampling co-clustering run (cluster_stability.py FRACTION): '' for an 80 %
    run, else '_<pct>pct' (the figures use the 70 % run: '_70pct')."""
    import csv
    with open(f"{stabdir}/run_info.tsv") as fh:
        frac = float(next(csv.DictReader(fh, delimiter="\t"))["fraction"])
    return "" if frac == 0.8 else f"_{round(100 * frac)}pct"


def consensus_clusters(C, t):
    """Consensus clusters of a co-clustering matrix C (DataFrame, profiles x profiles), the rule of Fig 2g
    (fig2e_data_clusters.py): complete linkage on 1 - C cut at 1 - t, so every pair in a cluster shares a cluster in
    >= t of the subsamples. Returns (leaf order, labels per row of C): clusters of two or more numbered 1, 2,
    ... left to right in the leaf order, singletons after them. The same input order gives the same numbers as Fig 2g
    (it passes the profiles sorted, as their beta pivot)."""
    import numpy as np
    from scipy.cluster.hierarchy import linkage, leaves_list, fcluster
    from scipy.spatial.distance import squareform
    d = 1.0 - C.values
    np.fill_diagonal(d, 0.0)
    Z = linkage(squareform(d, checks=False), method="complete")
    order = leaves_list(Z)
    raw = fcluster(Z, 1.0 - t + 1e-9, criterion="distance")
    first = list(dict.fromkeys(raw[order]))                   # cluster ids left to right
    ids = [c for c in first if (raw == c).sum() > 1] + [c for c in first if (raw == c).sum() == 1]
    return order, np.array([ids.index(c) + 1 for c in raw])


def plain_log_ticks(axis):
    """Plain-number labels on a log axis (1, 10, 100, 1,000 ...) instead of 10^n: matplotlib draws the exponent
    smaller than the font floor, and Helvetica has no superscripts beyond 3."""
    from matplotlib.ticker import FuncFormatter, NullFormatter
    axis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,.0f}" if v >= 1 else f"{v:g}"))
    axis.set_minor_formatter(NullFormatter())


def save_pdf(fig, path, exact=False):
    """Save a panel as PDF (editable text, 600-dpi raster layers) under its folder-matched name (panel_file).
    exact=True keeps the exact figure size (no tight crop; tagged Keywords=exact-size), for panels laid out on a
    shared mm grid, so that they line up when assembled."""
    import matplotlib.pyplot as plt
    path = panel_file(path)
    if exact:
        from matplotlib.transforms import Bbox             # explicit full-figure box: rcParams savefig.bbox is 'tight'
        fig.savefig(path, format="pdf", dpi=600, bbox_inches=Bbox([[0, 0], fig.get_size_inches()]),
                    metadata={"Keywords": "exact-size"})
    else:
        fig.savefig(path, format="pdf", bbox_inches="tight", dpi=600)
    plt.close(fig)
    print(f"  wrote {path}", flush=True)


def ax_mm(fig, spec):
    """Axes at an absolute mm position 'L,B,W,H' (left, bottom, width, height) in a figure of known size."""
    fw, fh = fig.get_size_inches() / MM
    l_, b_, w_, h_ = (float(v) for v in spec.split(","))
    return fig.add_axes([l_ / fw, b_ / fh, w_ / fw, h_ / fh])


# ── scatter labels and in-plot keys placed clear of the data ────────────────────────────────────────────────────────
def _bb_hit(a, b):
    return a[0] < b[2] and b[0] < a[2] and a[1] < b[3] and b[1] < a[3]


def _seg_hits_box(p, q, b):
    """Does the segment p-q (display px) cross the box b = (x0, y0, x1, y1)? (Liang-Barsky clip)"""
    t0, t1 = 0.0, 1.0
    dx, dy = q[0] - p[0], q[1] - p[1]
    for pp, qq in ((-dx, p[0] - b[0]), (dx, b[2] - p[0]), (-dy, p[1] - b[1]), (dy, b[3] - p[1])):
        if pp == 0:
            if qq < 0:
                return False
        else:
            t = qq / pp
            if pp < 0:
                t0 = max(t0, t)
            else:
                t1 = min(t1, t)
            if t0 > t1:
                return False
    return True


def place_point_labels(fig, items, points, marker_mm=0.75, gap_mm=0.35, static=(), leader_color=None):
    """Greedy, deterministic label placement for a small scatter. items = [(ax, text, x, y)] in priority order;
    points = [(ax, x, y)] every marker drawn (labelled or not). Each label tries 8 directions at 3 distances from its
    point (nearest first, right / left / above / below before the diagonals) and takes the first position whose box
    overlaps no marker, no label placed before it, no `static` box (display px) and stays inside its axes; the farther
    two distances get a thin leader. Falls back to the candidate with the fewest overlaps (reported). Call after the
    layout is final (margins set). Returns the label boxes (display px)."""
    import numpy as np
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    px = MM * fig.dpi
    pt_disp = [a.transData.transform((x, y)) for a, x, y in points]
    rad = (marker_mm + gap_mm) * px
    pboxes = [(p[0] - rad, p[1] - rad, p[0] + rad, p[1] + rad) for p in pt_disp]
    dirs = [(1, 0, "left", "center"), (-1, 0, "right", "center"), (0, 1, "center", "bottom"),
            (0, -1, "center", "top"), (1, 1, "left", "bottom"), (-1, 1, "right", "bottom"),
            (1, -1, "left", "top"), (-1, -1, "right", "top")]
    dists = (1.1, 2.4, 3.8)                                   # mm from the point to the label's near edge
    placed = []
    for ax, txt, x, y in items:
        P = ax.transData.transform((x, y))
        axbs = [a.get_window_extent(r) for a in fig.axes]  # the plot area: all axes (a broken axis = one plot)
        axbox = (min(b.x0 for b in axbs) + 0.2 * px, min(b.y0 for b in axbs) + 0.2 * px,
                 max(b.x1 for b in axbs) - 0.2 * px, max(b.y1 for b in axbs) - 0.2 * px)
        own = {i for i, p in enumerate(pt_disp) if np.hypot(*(np.asarray(p) - P)) < 0.3 * px}   # its marker(s): a
        #                                                   point drawn twice at the same place is not an obstacle
        best = None
        for k, dist in enumerate(dists):
            for ux, uy, ha, va in dirs:
                n = np.hypot(ux, uy)
                off = np.array([ux, uy]) / n * dist * px
                t = ax.annotate(txt, (x, y), xytext=(off[0] / fig.dpi * 72, off[1] / fig.dpi * 72),
                                textcoords="offset points", ha=ha, va=va, fontsize=FONT_SIZE, color=INK, zorder=4)
                bb = t.get_window_extent(r)
                b = (bb.x0, bb.y0, bb.x1, bb.y1)
                g = gap_mm * px
                bg = (b[0] - g, b[1] - g, b[2] + g, b[3] + g)
                out = not (b[0] >= axbox[0] and b[1] >= axbox[1] and b[2] <= axbox[2] and b[3] <= axbox[3])
                hits = sum(_bb_hit(bg, pb) for i, pb in enumerate(pboxes) if i not in own)
                hits += sum(_bb_hit(bg, pb) for pb in placed) + sum(_bb_hit(bg, sb) for sb in static)
                cost = (out * 100 + hits, k)
                if best is None or cost < best[0]:
                    if best is not None:
                        best[1].remove()
                    best = (cost, t, b, k)
                else:
                    t.remove()
                if cost[0] == 0:
                    break
            if best[0][0] == 0:
                break
        cost, t, b, k = best
        if cost[0]:
            print(f"  ! label {txt}: no free position ({cost[0]} overlap(s)); best kept", flush=True)
        if k > 0:                                            # away from its point: a thin leader
            xyann, ha, va = t.xyann, t.get_ha(), t.get_va()
            t.remove()
            t = ax.annotate(txt, (x, y), xytext=xyann, textcoords="offset points", ha=ha, va=va,
                            fontsize=FONT_SIZE, color=INK, zorder=4,
                            arrowprops=dict(arrowstyle="-", lw=0.4, color=leader_color or GREY_D, shrinkA=0.5,
                                            shrinkB=marker_mm / 25.4 * 72 + 0.5))
        placed.append(b)
    return placed


def place_in_corner(fig, make, ax_corners, points, avoid=(), marker_mm=0.75, inset_mm=0.6):
    """Put an in-plot key / text in the first of `ax_corners` = [(ax, 'upper left' | 'upper right' | 'lower left' |
    'lower right'), ...] where its box (inset inset_mm from that axes' edges) overlaps no marker of `points` =
    [(ax, x, y)] and no box in `avoid` (display px); else in the corner with the fewest overlaps. make(ax, xy, ha, va)
    draws the artist anchored at axes fraction xy with that alignment and returns it (a Text or a Legend). Returns
    (box in display px, corner)."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    px = MM * fig.dpi
    pt_disp = [a.transData.transform((x, y)) for a, x, y in points]
    rad = marker_mm * px

    def put(ax, corner):
        vy, hx = corner.split()
        axb = ax.get_window_extent(r)
        xy = (inset_mm * px / axb.width if hx == "left" else 1 - inset_mm * px / axb.width,
              1 - inset_mm * px / axb.height if vy == "upper" else inset_mm * px / axb.height)
        art = make(ax, xy, hx, "top" if vy == "upper" else "bottom")
        fig.canvas.draw()
        bb = art.get_window_extent(r)
        return art, (bb.x0, bb.y0, bb.x1, bb.y1)

    best = None
    for ax, corner in ax_corners:
        art, b = put(ax, corner)
        hits = sum(_bb_hit(b, (p[0] - rad, p[1] - rad, p[0] + rad, p[1] + rad)) for p in pt_disp)
        hits += sum(_bb_hit(b, a) for a in avoid)
        art.remove()
        if best is None or hits < best[0]:
            best = (hits, ax, corner)
        if hits == 0:
            break
    hits, ax, corner = best
    art, b = put(ax, corner)
    name = art.get_text() if hasattr(art, "get_text") else "key"
    print(f"  {name!r} -> {corner}" + (f"  ! no free corner ({hits} overlap(s))" if hits else ""), flush=True)
    return b, corner


def class_key(ax, xy, ha, va, classes, colors, labels=None, marker_area=16):
    """The variant-class key (marker + class name per line) anchored at axes fraction xy (for place_in_corner)."""
    from matplotlib.lines import Line2D
    loc = {"top": "upper", "bottom": "lower"}[va] + " " + ha
    return ax.legend(handles=[Line2D([0], [0], marker="o", color="none", markerfacecolor=colors[c],
                                     markeredgecolor="white", markeredgewidth=0.4, markersize=marker_area ** 0.5,
                                     label=cap((labels or {}).get(c, c))) for c in classes],
                     loc=loc, bbox_to_anchor=xy, bbox_transform=ax.transAxes, frameon=False, fontsize=FONT_SIZE,
                     handletextpad=0.1, borderpad=0, labelspacing=0.2, handlelength=1.0, borderaxespad=0)
