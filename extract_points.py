"""Read the plotted dots, error bars and value axes of the dot plots in the article PDF.

Optional step: the output (figure_points.csv, figure_errorbars.csv, figure_axes.csv) is committed, so
replay.py and checks.py do not need the PDF or PyMuPDF.  To redo it:

    pip install pymupdf
    python extract_points.py            # reads sources/10.1126--sciadv.adv6642.pdf

Each dot of a dot-and-bar chart is a small filled circle (plus a slightly larger outline circle on
top of it) drawn as vector graphics.  The script takes the centre of each circle, groups the circles
by fill colour and axis, and converts the page y coordinate (points, measured from the top of the
page) to axis units with a straight line fitted to the axis tick marks and their printed labels.
Charts on pages 4 (Fig. 2B to 2F) and 9 (Fig. 5B, scotopic and photopic) have such axes.
"""

import csv
import re
import sys
from pathlib import Path

import fitz  # PyMuPDF
import numpy as np

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "10.1126--sciadv.adv6642.pdf"

# fill colour (rounded to 3 decimals) -> group label, as in each figure's legend
COLOURS_FIG2 = {(0.722, 0.8, 0.384): "Yiso", (0.71, 0.651, 0.737): "Yhet",
                (0.835, 0.792, 0.741): "Ahet", (0.588, 0.686, 0.718): "Aiso"}
COLOURS_FIG5 = {(0.722, 0.8, 0.384): "Young", (0.588, 0.686, 0.718): "Aged",
                (1.0, 0.816, 0.463): "AR"}

# panel definitions: (page index, axis x position of the tick marks rounded to 1 decimal)
PANELS = {
    ("Fig2B", 3, 398.6): dict(ylabel="Scotopic a-wave amplitude (uV)", cols=COLOURS_FIG2,
                               intensities=[0.01, 0.1, 1, 3], y=(135, 195)),
    ("Fig2C", 3, 400.7): dict(ylabel="RBC total sprouting length (um)", cols=COLOURS_FIG2, intensities=[None], y=(205, 275)),
    ("Fig2D", 3, 400.8): dict(ylabel="HC total sprouting length (um)", cols=COLOURS_FIG2, intensities=[None],
                               y=(275, 343)),
    ("Fig2E", 3, 400.8): dict(ylabel="GFAP-positive area field(%)", cols=COLOURS_FIG2,
                               intensities=[None], y=(343, 418)),
    ("Fig2F", 3, 400.9): dict(ylabel="The number of microglia", cols=COLOURS_FIG2,
                               intensities=[None], y=(418, 480)),
    ("Fig5B_scotopic", 8, 332.5): dict(ylabel="Scotopic a-wave Amplitude (uV)", cols=COLOURS_FIG5,
                                        intensities=[0.01, 0.1, 1, 3], y=(60, 125)),
    ("Fig5B_photopic", 8, 423.4): dict(ylabel="(no axis title printed; tick labels 0 to 15)", cols=COLOURS_FIG5,
                                        intensities=[3, 10], y=(60, 125)),
}


def find_axes(page):
    """Value axes: runs of black tick marks with a numeric label beside every tick."""
    dr = page.get_drawings()
    ticks = []
    for i, s in enumerate(dr):
        r = s["rect"]
        if s.get("fill") == (0.0, 0.0, 0.0) and r.height < 0.35 and 0.4 < r.width < 1.0 and len(s["items"]) == 3:
            ticks.append((i, r.x0, (r.y0 + r.y1) / 2))
    axes, cur = [], []
    for t in ticks:
        if cur and (t[0] - cur[-1][0] != 1 or abs(t[1] - cur[-1][1]) > 0.05):
            axes.append(cur)
            cur = []
        cur.append(t)
    if cur:
        axes.append(cur)
    words = [w for w in page.get_text("words") if re.fullmatch(r"[-−]?\d+(\.\d+)?", w[4])]
    out = []
    for ax in axes:
        vals = []
        for (_, x0, y) in ax:
            c = [w for w in words if abs((w[1] + w[3]) / 2 - y) < 2.5 and x0 - 14 < w[2] <= x0 + 0.5]
            vals.append(float(c[0][4].replace("−", "-")) if len(c) == 1 else None)
        if len(ax) >= 3 and None not in vals:
            out.append(dict(x0=ax[0][1], ys=[y for _, _, y in ax], vals=vals))
    return out


def dot_runs(page):
    """Runs of consecutive same-coloured round dots (one entry per dot) in drawing order."""
    dr = page.get_drawings()
    rows = []
    for i, s in enumerate(dr):
        r = s["rect"]
        if (s.get("fill") is not None and 0.5 < r.width < 2.1 and abs(r.width - r.height) < 0.15
                and len(s["items"]) >= 4 and s["fill"] != (0.0, 0.0, 0.0)):
            rows.append((i, (r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2, tuple(round(c, 3) for c in s["fill"])))
    runs, run = [], []
    for q in rows:
        if run and (q[0] - run[-1][0] > 2 or q[3] != run[-1][3]):
            runs.append(run)
            run = []
        run.append(q)
    if run:
        runs.append(run)
    out = []
    for run in runs:
        dd = []
        for q in run:
            if dd and abs(dd[-1][1] - q[1]) < 0.02 and abs(dd[-1][2] - q[2]) < 0.02:
                continue          # the outline circle drawn on top of the dot
            dd.append(q)
        out.append(dd)
    return out


def error_bars(page):
    """Error bars: cap, stem, cap drawn in a group's fill colour; returns (colour, x, y_cap_1, y_cap_2)."""
    dr = page.get_drawings()
    out = []
    for i in range(len(dr) - 2):
        a, b, c = dr[i], dr[i + 1], dr[i + 2]
        if not all(s.get("fill") is not None and len(s["items"]) == 3 for s in (a, b, c)):
            continue
        ra, rb, rc = a["rect"], b["rect"], c["rect"]
        if (ra.height < 0.4 and rc.height < 0.4 and rb.width < 0.4 and rb.height > 0.6 and 0.4 < ra.width < 1.4
                and a["fill"] == b["fill"] == c["fill"] and a["fill"] != (0.0, 0.0, 0.0)
                and abs((ra.x0 + ra.x1) / 2 - (rb.x0 + rb.x1) / 2) < 0.05):
            out.append((tuple(round(v, 3) for v in a["fill"]), (ra.x0 + ra.x1) / 2,
                        (ra.y0 + ra.y1) / 2, (rc.y0 + rc.y1) / 2))
    return out


def comparisons(page, panel_x, win_y):
    """Brackets over the bars: (x_left, x_right, label), the label being the stars or "ns" above the line."""
    lines = []
    for s in page.get_drawings():
        r = s["rect"]
        if (s.get("fill") is not None and tuple(round(c, 3) for c in s["fill"]) == (0.137, 0.094, 0.082)
                and r.height < 0.5 and r.width > 3 and panel_x[0] < r.x0 < panel_x[1] and win_y[0] < r.y0 < win_y[1]):
            lines.append(r)
    words = [w for w in page.get_text("words") if re.fullmatch(r"\*+|ns", w[4])
             and panel_x[0] < w[0] < panel_x[1] and win_y[0] < w[1] < win_y[1]]
    out = []
    for w in words:
        cx = (w[0] + w[2]) / 2
        below = [r for r in lines if r.x0 - 0.8 <= cx <= r.x1 + 0.8 and w[1] + 1 <= r.y0 <= w[3] + 3]
        if below:
            r = min(below, key=lambda r: abs(r.y0 - (w[3] - 1)))
            out.append((r.x0, r.x1, r.y0, w[4]))
    return out


def main():
    doc = fitz.open(PDF)
    pts, ebs, axs, cmps = [], [], [], []
    for (pname, pg, axx), spec in PANELS.items():
        page = doc[pg]
        ax = [a for a in find_axes(page) if abs(a["x0"] - axx) < 0.3]
        cand = []
        for a in ax:
            yr = spec.get("y")
            if yr is None or (min(a["ys"]) > yr[0] and max(a["ys"]) < yr[1]):
                cand.append(a)
        if len(cand) != 1:
            sys.exit(f"{pname}: expected one axis at x={axx}, found {len(cand)}")
        a = cand[0]
        b, a0 = np.polyfit(a["ys"], a["vals"], 1)       # value = a0 + b * y
        resid = max(abs(a0 + b * y - v) for y, v in zip(a["ys"], a["vals"]))
        axs.append(dict(panel=pname, ylabel=spec["ylabel"], page=pg + 1,
                        tick_labels=" ".join(f"{v:g}" for v in a["vals"]),
                        tick_y_pt=" ".join(f"{y:.4f}" for y in a["ys"]),
                        value_at_y0=f"{a0:.6f}", value_per_pt=f"{b:.8f}", pt_per_unit=f"{-1 / b:.6f}",
                        max_tick_residual=f"{resid:.2e}"))
        lo_y, hi_y = min(a["ys"]) - 40, max(a["ys"]) + 4
        yr = spec.get("y")
        if yr is not None:
            lo_y, hi_y = yr
        runs = []
        for r in dot_runs(page):
            if len(r) < 5:
                continue
            mx, my = np.mean([q[1] for q in r]), np.mean([q[2] for q in r])
            if a["x0"] < mx < a["x0"] + 90 and lo_y <= my <= hi_y and r[0][3] in spec["cols"]:
                runs.append(r)
        runs.sort(key=lambda r: (np.mean([q[1] for q in r]), r[0][0]))
        ng = len(spec["cols"])
        ni = len(spec["intensities"])
        if len(runs) != ng * ni:
            sys.exit(f"{pname}: found {len(runs)} dot runs, expected {ng * ni}")
        for k, r in enumerate(runs):
            inten = spec["intensities"][k // ng]
            grp = spec["cols"][r[0][3]]
            for m, q in enumerate(r, 1):
                pts.append(dict(panel=pname, intensity="" if inten is None else f"{inten:g}", group=grp, mouse=m,
                                x_pt=f"{q[1]:.4f}", y_pt=f"{q[2]:.4f}", value=f"{a0 + b * q[2]:.5f}"))
            # error bar of this group: same colour, nearest x
            mxr = np.mean([q[1] for q in r])
            best = None
            for (col, ex, y1, y2) in error_bars(page):
                if col == r[0][3] and abs(ex - mxr) < 4 and lo_y <= (y1 + y2) / 2 <= hi_y:
                    if best is None or abs(ex - mxr) < abs(best[1] - mxr):
                        best = (col, ex, y1, y2)
            if best is not None:
                ebs.append(dict(panel=pname, intensity="" if inten is None else f"{inten:g}", group=grp,
                                n_dots=len(r), cap_top_y_pt=f"{min(best[2], best[3]):.4f}",
                                cap_bottom_y_pt=f"{max(best[2], best[3]):.4f}",
                                centre_value=f"{a0 + b * (best[2] + best[3]) / 2:.5f}",
                                half_height_value=f"{abs(b) * abs(best[2] - best[3]) / 2:.5f}"))
        gx = {}
        for p_ in pts:
            if p_["panel"] == pname:
                gx.setdefault((p_["intensity"], p_["group"]), []).append(float(p_["x_pt"]))
        gx = {k: float(np.mean(v)) for k, v in gx.items()}
        for (x0, x1, yl, label) in comparisons(page, (a["x0"], a["x0"] + 90), (lo_y, hi_y)):
            kl = min(gx, key=lambda k: abs(gx[k] - x0))
            kr = min(gx, key=lambda k: abs(gx[k] - x1))
            if any(c["panel"] == pname and c["intensity"] == kl[0] and c["group_left"] == kl[1]
                   and c["group_right"] == kr[1] for c in cmps):
                continue          # the bracket is drawn twice in the PDF
            cmps.append(dict(panel=pname, intensity=kl[0], group_left=kl[1], group_right=kr[1],
                             line_x_left=f"{x0:.2f}", line_x_right=f"{x1:.2f}", label=label))
    for name, rows in (("figure_points.csv", pts), ("figure_errorbars.csv", ebs), ("figure_axes.csv", axs), ("figure_comparisons.csv", cmps)):
        with open(HERE / name, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        print(name, len(rows), "rows")


if __name__ == "__main__":
    main()
