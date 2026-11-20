"""Regenerate the plotted dots of Fig. 2B-2E and Fig. 5B from R's set.seed(123); runif().

Paper: "Heterochronic parabiosis uncovers AdipoR1 as a critical player in retinal rejuvenation",
Science Advances 11, eadv6642 (2025), https://doi.org/10.1126/sciadv.adv6642

figure_points.csv holds the plotted dots read off the article PDF (see extract_points.py): the dots
are drawn as vector circles, and each y position, converted to axis units with the axis tick marks,
is one value ("published" below).  recipe.csv lists, for every group of dots, the stretch of one
runif() stream it equals:

    set.seed(123)
    u <- runif(60)
    value <- lo + (hi - lo) * u[(start + 1):(start + n)]      # start = 0-based position in the stream

This script rebuilds the stream with NumPy only (R's set.seed scrambling, Mersenne Twister, 32-bit
word times 2^-32), applies the recipe and compares with the published dots.  A dot is reproduced
when its y position, as drawn, lies within TOL_PT points of the generated one (the PDF stores the
positions with about 0.001 pt resolution).  Writes compare.csv (published, generated, diff, per dot)
and not_reproduced.csv (dots of the recipe's groups that do not match), prints a summary whose last
line reads "N of N claimed dots reproduced ...", and exits non-zero on any mismatch.

Run:  python replay.py        (needs only numpy)
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
TOL_PT = 0.01          # allowed difference in y position, in PDF points (1/72 inch)
SEED = 123
N_STREAM = 60


# ---------------------------------------------------------------- R's RNG, in NumPy -------
def r_set_seed(seed):
    """R's set.seed(seed) for the default Mersenne-Twister: scramble, then load the state."""
    s = seed & 0xFFFFFFFF
    for _ in range(50):
        s = (69069 * s + 1) & 0xFFFFFFFF
    words = []
    for _ in range(625):
        s = (69069 * s + 1) & 0xFFFFFFFF
        words.append(s)
    key = np.array(words[1:], dtype=np.uint32)   # words[0] is R's dummy[0] (mti), reset to 624
    rs = np.random.RandomState()
    rs.set_state(("MT19937", key, 624, 0, 0.0))
    return rs


def r_runif(seed, n):
    """What R's set.seed(seed); runif(n) returns: 32-bit word * 2^-32, nudged off 0 and 1."""
    rs = r_set_seed(seed)
    w = rs.randint(0, 2**32, size=n, dtype=np.uint32).astype(np.float64)
    u = w * 2.3283064365386963e-10
    i32 = 2.328306437080797e-10
    return np.where(u <= 0.0, 0.5 * i32, np.where(1.0 - u <= 0.0, 1.0 - 0.5 * i32, u))


def read_csv(name):
    with open(HERE / name, encoding="utf-8") as f:
        return list(csv.DictReader(f))


def fmt_diff(d):
    return "0" if d == 0 else f"{d:.2e}"


def main():
    u = r_runif(SEED, N_STREAM)
    axes = {r["panel"]: r for r in read_csv("figure_axes.csv")}
    pts = {}
    for r in read_csv("figure_points.csv"):
        pts.setdefault((r["panel"], r["intensity"], r["group"]), []).append(r)
    rows, missing, claimed, bad = [], [], 0, []
    tally = {}
    for rec in read_csv("recipe.csv"):
        if rec["status"] == "none":
            continue
        key = (rec["panel"], rec["intensity"], rec["group"])
        n, start, lo, hi = int(rec["n"]), int(rec["start"]), float(rec["lo"]), float(rec["hi"])
        dots = pts[key]
        assert len(dots) == n
        listed = {int(m) for m in rec["not_reproduced_mice"].split()}      # dots the recipe does not claim
        gen = lo + (hi - lo) * u[start:start + n]
        tol_units = TOL_PT * abs(float(axes[rec["panel"]]["value_per_pt"]))
        t = tally.setdefault(rec["panel"], [0, 0])
        for m, (d, g) in enumerate(zip(dots, gen), 1):
            pub = float(d["value"])
            row = dict(panel=rec["panel"], intensity=rec["intensity"], group=rec["group"], mouse=m,
                       published=d["value"], generated=repr(float(g)), diff=fmt_diff(pub - g))
            ok = abs(pub - g) <= tol_units
            if m in listed:
                missing.append(row)
                if ok:
                    bad.append(row)                 # listed as not reproduced but it does match
                continue
            claimed += 1
            t[1] += 1
            if ok:
                rows.append(row)
                t[0] += 1
            else:
                bad.append(row)
    for name, data in (("compare.csv", rows), ("not_reproduced.csv", missing)):
        with open(HERE / name, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=["panel", "intensity", "group", "mouse", "published", "generated", "diff"])
            w.writeheader()
            w.writerows(data)
    for panel, (ok, tot) in tally.items():
        print(f"{panel}: {ok} of {tot} claimed dots reproduced")
    print(f"{len(missing)} dots of partly matching groups are listed in not_reproduced.csv, not claimed")
    for r in bad[:10]:
        print("MISMATCH", r["panel"], r["intensity"], r["group"], r["mouse"], r["published"], r["generated"])
    print(f"{len(rows)} of {claimed} claimed dots reproduced within {TOL_PT} pt "
          f"(R seed {SEED}, {len(tally)} panels)")
    if bad or len(rows) != claimed:
        sys.exit(1)


if __name__ == "__main__":
    main()
