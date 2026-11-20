"""Overlay the generated values on the published dot-and-bar charts of Fig. 2 and Fig. 5 (article PDF).

For each figure: left, the charts as published; right, the same crop with
  - a red ring around every dot that replay.py reproduces (the rows of compare.csv),
  - a black + at each generated value: the dot's own x position, and the page position of the
    generated value on the y axis (converted with figure_axes.csv, the axis calibration of replay.py),
  - a grey ring around every other extracted dot of the figure,
  - a label per reproduced group (stream positions, bounds) in the right margin.

Writes overlays/figure_2_overlay.png, figure_5_overlay.png and close-ups
overlays/figure_2_zoom_B.png, figure_5_zoom_scotopic.png, figure_5_zoom_photopic.png.

Needs PyMuPDF, NumPy and matplotlib, and the article PDF in sources/.  Run replay.py first: it writes compare.csv.
"""
import csv
from pathlib import Path

import fitz
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "10.1126--sciadv.adv6642.pdf"
OUT = HERE / "overlays"
RED, GREY = "#d62728", "0.5"
GENERATOR = "R set.seed(123); runif()"

# figure -> its panels (names in figure_points.csv); the letter used in labels
FIGURES = {
    "2": {"B": "Fig2B", "C": "Fig2C", "D": "Fig2D", "E": "Fig2E", "F": "Fig2F"},
    "5": {"scotopic": "Fig5B_scotopic", "photopic": "Fig5B_photopic"},
}
# crop of each figure: (left margin, right edge of the chart incl. legend, top margin, bottom margin) in pt
CROP = {"2": (20, 28, 16, 18.5), "5": (28, 28, 16, 13.5)}
LABEL_W = 64          # pt of white margin to the right of the chart for the group labels
ZOOMS = {             # close-ups: name -> (figure, panel letter, pixels per pt, title, margins left/right/bottom in pt)
    "figure_2_zoom_B": ("2", "B", 9, "panel B", (19, 26, 19.5)),
    "figure_5_zoom_scotopic": ("5", "scotopic", 9, "panel B, scotopic", (19, 6, 13.5)),
    "figure_5_zoom_photopic": ("5", "photopic", 9, "panel B, photopic", (19, 26, 24.5)),
}
DPI = 150


def read(name):
    with open(HERE / name, encoding="utf-8") as f:
        return list(csv.DictReader(f))


def load():
    axes = {r["panel"]: r for r in read("figure_axes.csv")}
    comp = {(r["panel"], r["intensity"], r["group"], r["mouse"]): r for r in read("compare.csv")}
    recipe = {(r["panel"], r["intensity"], r["group"]): r for r in read("recipe.csv")}
    pts = []
    for r in read("figure_points.csv"):
        ax = axes[r["panel"]]
        c = comp.get((r["panel"], r["intensity"], r["group"], r["mouse"]))
        p = {"panel": r["panel"], "intensity": r["intensity"], "group": r["group"], "mouse": r["mouse"],
             "page": int(ax["page"]), "x": float(r["x_pt"]), "y": float(r["y_pt"]), "value": float(r["value"]),
             "repro": c is not None}
        if c:
            v0, per_pt = float(ax["value_at_y0"]), float(ax["value_per_pt"])
            p["generated"] = float(c["generated"])
            p["y_gen"] = (p["generated"] - v0) / per_pt          # value = v0 + per_pt * y_pt
            p["diff_pt"] = abs(p["y"] - p["y_gen"])
        pts.append(p)
    return pts, recipe


def group_label(rec, prefix):
    start, n = int(rec["start"]), int(rec["n"])
    lo, hi = float(rec["lo"]), float(rec["hi"])
    txt = f"{prefix}: draws {start + 1}-{start + n}, {lo:g} + {hi - lo:.4g} u"
    if rec["status"] == "partial":
        txt += f" ({rec['matched']}/{n})"
    return txt


def render(page, clip, zoom):
    pix = page.get_pixmap(matrix=fitz.Matrix(zoom, zoom), clip=clip)
    return np.frombuffer(pix.samples, np.uint8).reshape(pix.h, pix.w, pix.n)[..., :3]


def draw(ax, clip, zoom, img, pts, recipe, letters, show_marks, fs, ring_pt):
    """One panel: the page image; with show_marks also rings, crosses and group labels."""
    ax.imshow(img, extent=[clip.x0, clip.x1, clip.y1, clip.y0], interpolation="lanczos")
    ax.set_xlim(clip.x0, clip.x1)
    ax.set_ylim(clip.y1, clip.y0)
    ax.axis("off")
    if not show_marks:
        return
    k = 72.0 * zoom / DPI                    # matplotlib points per PDF point
    s_ring, s_plus = (ring_pt * k) ** 2, (ring_pt * 0.8 * k) ** 2
    lw = max(0.5, 0.2 * k)
    rep = [p for p in pts if p["repro"]]
    oth = [p for p in pts if not p["repro"]]
    ax.scatter([p["x"] for p in oth], [p["y"] for p in oth], s=s_ring, facecolors="none", edgecolors=GREY, linewidths=lw)
    ax.scatter([p["x"] for p in rep], [p["y"] for p in rep], s=s_ring, facecolors="none", edgecolors=RED, linewidths=lw * 1.2)
    ax.scatter([p["x"] for p in rep], [p["y_gen"] for p in rep], s=s_plus, marker="+", color="black", linewidths=lw * 0.9)
    # group labels, listed in the right margin beside each chart
    x_lab = clip.x1 - LABEL_W + 2
    line = fs * DPI / 72.0 / zoom * 1.3      # line spacing in pt
    cursor = -1e9
    for pn, letter in letters.items():
        pp = [p for p in pts if p["panel"] == pn]
        seen = []
        for p in pp:
            kk = (p["intensity"], p["group"])
            if kk not in seen:
                seen.append(kk)
        labs = []
        for inten, grp in seen:
            rec = recipe[(pn, inten, grp)]
            if rec["status"] == "none":
                continue
            pre = (f"{inten} " if inten else "") + grp
            labs.append(group_label(rec, pre))
        if not labs:
            continue
        y0 = max(min(p["y"] for p in pp), cursor + line * 1.1)     # blocks of two panels never overlap
        ax.text(x_lab, y0 - line * 1.1, f"{letter}  (u = runif draw)", fontsize=fs, fontweight="bold",
                color=RED, va="top", ha="left")
        for i, t in enumerate(labs):
            ax.text(x_lab, y0 + i * line, t, fontsize=fs, color=RED, va="top", ha="left")
        cursor = y0 + len(labs) * line


def make(name, fig_no, letters, pts_all, recipe, doc, zoom, fs, ring_pt, clip=None, title_prefix=None, tfs=None, pad=False):
    panels = {FIGURES[fig_no][l]: l for l in letters}
    pts = [p for p in pts_all if p["panel"] in panels]
    page = doc[pts[0]["page"] - 1]
    if clip is None:
        l, r, t, b = CROP[fig_no]
        all_f = [p for p in pts_all if p["panel"] in FIGURES[fig_no].values()]
        clip = fitz.Rect(min(p["x"] for p in all_f) - l, min(p["y"] for p in all_f) - t,
                         max(p["x"] for p in all_f) + r + LABEL_W, max(p["y"] for p in all_f) + b)
    img = render(page, clip, zoom)
    if pad:        # white strip on the right of the content crop, for the group labels
        img = np.pad(img, ((0, 0), (0, int(round(LABEL_W * zoom))), (0, 0)), constant_values=255)
        clip = fitz.Rect(clip.x0, clip.y0, clip.x0 + img.shape[1] / zoom, clip.y1)
    n_rep = sum(p["repro"] for p in pts)
    w_in, h_in = clip.width * zoom / DPI, clip.height * zoom / DPI
    fig, axs = plt.subplots(1, 2, figsize=(2 * w_in + 0.1, h_in + 1.0), dpi=DPI)
    draw(axs[0], clip, zoom, img, pts, recipe, panels, False, fs, ring_pt)
    draw(axs[1], clip, zoom, img, pts, recipe, panels, True, fs, ring_pt)
    what = f"Figure {fig_no}" + ("" if title_prefix is None else f", {title_prefix}")
    tfs = tfs or max(9, fs + 2)
    axs[0].set_title(f"{what} as published", fontsize=tfs)
    axs[1].set_title(f"{what}: {n_rep} of {len(pts)} dots reproduced by {GENERATOR}", fontsize=tfs)
    rep = [p for p in pts if p["repro"]]
    handles = [
        Line2D([], [], ls="", marker="o", mfc="none", mec=RED, label="published dot, reproduced"),
        Line2D([], [], ls="", marker="+", color="black", label="generated value (lo + (hi - lo) u)"),
        Line2D([], [], ls="", marker="o", mfc="none", mec=GREY, label="published dot, not reproduced"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=tfs, frameon=False, bbox_to_anchor=(0.5, 0.035))
    mx = max(p["diff_pt"] for p in rep)
    fig.text(0.5, 0.012, f"largest |published - generated| in this view: {mx:.4f} pt on the page "
             f"(the PDF stores positions to about 0.001 pt)", ha="center", fontsize=tfs - 1, color="0.3")
    fig.subplots_adjust(left=0.005, right=0.995, top=1 - 0.5 / (h_in + 1.0), bottom=1.0 / (h_in + 1.0), wspace=0.02)
    fig.savefig(OUT / f"{name}.png")
    plt.close(fig)
    return n_rep, len(pts)


def main():
    OUT.mkdir(exist_ok=True)
    pts, recipe = load()
    doc = fitz.open(PDF)
    for fig_no, letters in FIGURES.items():
        n_rep, n = make(f"figure_{fig_no}_overlay", fig_no, list(letters), pts, recipe, doc, 6, 7.0, 2.6)
        print(f"Figure {fig_no}: {n_rep} of {n} dots reproduced")
    for name, (fig_no, letter, zoom, title, (ml, mr, mb)) in ZOOMS.items():
        pn = FIGURES[fig_no][letter]
        pp = [p for p in pts if p["panel"] == pn]
        clip = fitz.Rect(min(p["x"] for p in pp) - ml, min(p["y"] for p in pp) - 14,
                         max(p["x"] for p in pp) + mr, max(p["y"] for p in pp) + mb)
        n_rep, n = make(name, fig_no, [letter], pts, recipe, doc, zoom, 10.0, 1.7, clip=clip,
                        title_prefix=title, tfs=14, pad=True)
        print(f"{name}: {n_rep} of {n}")
    print("wrote", sorted(p.name for p in OUT.glob("*.png")))


if __name__ == "__main__":
    main()
