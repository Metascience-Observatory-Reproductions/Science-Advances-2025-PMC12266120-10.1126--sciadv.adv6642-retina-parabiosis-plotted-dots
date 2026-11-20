"""Find, for every group of plotted dots, the stretch of R's set.seed(123); runif() stream it equals.

For each group (panel, intensity, group) of dots the script looks for a start position in the first
3,000 draws and a straight line y = a + b * u that passes within FIT_TOL_PT points of as many dots as
possible (a RANSAC search over every pair of dots and every start position).  A group counts as
matched when at least MIN_DOTS dots lie on one line; the dots off the line are listed.  The line is
then written as value = lo + (hi - lo) * u in axis units, and lo and hi are rounded to the fewest
decimals (0 to 3) that keep every matched dot within FIT_TOL_PT of the rounded recipe.

Writes recipe.csv (read by replay.py) and prints one line per group.  Run:  python fit_groups.py
"""

import csv
import itertools
from pathlib import Path

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view as sw

from replay import HERE, SEED, r_runif, read_csv

FIT_TOL_PT = 0.01
MIN_DOTS = 5
MAX_START = 3000


def ransac(ys, u, tol=FIT_TOL_PT, chunk=100):
    ys = np.asarray(ys)
    n = len(ys)
    wins = sw(u[:MAX_START], n)
    I, J = np.array(list(itertools.combinations(range(n), 2))).T
    best, kbest = None, -1
    for c0 in range(0, len(wins), chunk):
        w = wins[c0:c0 + chunk]
        b = (ys[J] - ys[I]) / (w[:, J] - w[:, I])
        a = ys[I] - b * w[:, I]
        res = np.abs(ys[None, None, :] - (a[:, :, None] + b[:, :, None] * w[:, None, :]))
        ok = res < tol
        k = ok.sum(2)
        km = k.max()
        if km < kbest:
            continue
        for o, pi in np.argwhere(k == km):
            mr = res[o, pi][ok[o, pi]].max()
            if km > kbest or mr < best[0]:
                best = (mr, c0 + int(o), a[o, pi], b[o, pi], ok[o, pi].copy())
                kbest = km
    mr, start, a, b, mask = best
    return int(kbest), start, a, b, mask


def refit(ys, w, mask):
    """Least-squares line through the matched dots only."""
    A = np.c_[np.ones(mask.sum()), w[mask]]
    return np.linalg.lstsq(A, np.asarray(ys)[mask], rcond=None)[0]


def fit_one(ys, u, a0, b0, max_dec=3):
    """Search one group of dots.  Returns a dict: matched dots, start, rounded lo/hi, decimals, status."""
    n = len(ys)
    k, start, a, b, mask = ransac(ys, u)
    rec = dict(n=n, matched=k, status="none", start="", lo="", hi="", dec="", not_reproduced_mice="")
    if k < MIN_DOTS:
        return rec
    w = u[start:start + n]
    a, b = refit(ys, w, mask)
    lo, hi = a0 + b0 * a, a0 + b0 * (a + b)        # value at u = 0 and u = 1
    for dec in range(0, max_dec + 1):
        rlo, rhi = round(lo, dec), round(hi, dec)
        ypt = (rlo + (rhi - rlo) * w - a0) / b0
        if np.all(np.abs(ypt - np.asarray(ys))[mask] <= FIT_TOL_PT):
            rec.update(start=start, lo=f"{rlo:.{dec}f}", hi=f"{rhi:.{dec}f}", dec=dec,
                       status="full" if k == n else "partial",
                       not_reproduced_mice=" ".join(str(i + 1) for i in range(n) if not mask[i]),
                       free_fit_lo=round(lo, 4), free_fit_hi=round(hi, 4))
            break
    return rec


def main():
    u = r_runif(SEED, MAX_START)
    axes = {r["panel"]: r for r in read_csv("figure_axes.csv")}
    groups = {}
    for r in read_csv("figure_points.csv"):
        groups.setdefault((r["panel"], r["intensity"], r["group"]), []).append(r)
    out = []
    for (panel, inten, grp), dots in groups.items():
        ax = axes[panel]
        a0, b0 = float(ax["value_at_y0"]), float(ax["value_per_pt"])       # value = a0 + b0 * y
        rec = fit_one([float(d["y_pt"]) for d in dots], u, a0, b0)
        rec.update(panel=panel, intensity=inten, group=grp)
        out.append(rec)
        print(panel, inten or "-", grp, f"n={rec['n']}", f"matched={rec['matched']}", rec["status"], rec["start"],
              rec["lo"], rec["hi"], rec["not_reproduced_mice"], flush=True)
    cols = ["panel", "intensity", "group", "n", "matched", "status", "start", "lo", "hi", "dec", "free_fit_lo",
            "free_fit_hi", "not_reproduced_mice"]
    with open(HERE / "recipe.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore", restval="")
        w.writeheader()
        w.writerows(out)


if __name__ == "__main__":
    main()
