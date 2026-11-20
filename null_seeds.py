"""Specificity check: run the group search of fit_groups.py against other R seeds.

For every group of plotted dots, look for >= MIN_DOTS dots on one line y = a + b * u within
FIT_TOL_PT points, for a start position in the first 3,000 draws of set.seed(S); runif(), for each
S below, and keep the hit only if the line is value = lo + (hi - lo) * u with lo and hi round to at
most 1 decimal in axis units.  Seed 123 finds the groups of recipe.csv; other seeds should find
(almost) none.  Run:  python null_seeds.py      (about a minute per seed)
"""

import numpy as np

from fit_groups import MIN_DOTS, MAX_START, fit_one
from replay import r_runif, read_csv

SEEDS = [123, 1, 2, 42, 124, 321, 2024, 12345]


def main():
    axes = {r["panel"]: r for r in read_csv("figure_axes.csv")}
    groups = {}
    for r in read_csv("figure_points.csv"):
        groups.setdefault((r["panel"], r["intensity"], r["group"]), []).append(r)
    for seed in SEEDS:
        u = r_runif(seed, MAX_START)
        hits = 0
        for (panel, _, _), dots in groups.items():
            a0, b0 = float(axes[panel]["value_at_y0"]), float(axes[panel]["value_per_pt"])
            rec = fit_one([float(d["y_pt"]) for d in dots], u, a0, b0, max_dec=1)
            if rec["status"] != "none":
                hits += 1
        print(f"seed {seed}: {hits} of {len(groups)} groups match >= {MIN_DOTS} dots on a line whose "
              f"lo and hi are round to at most 1 decimal", flush=True)


if __name__ == "__main__":
    main()
