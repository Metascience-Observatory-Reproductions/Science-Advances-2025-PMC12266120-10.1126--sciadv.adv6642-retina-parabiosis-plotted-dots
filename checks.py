"""Consistency checks on the plotted dots of Fig. 2B-2F and Fig. 5B that need no generator, plus the
numbers quoted in README.md.  Reads figure_points.csv, figure_errorbars.csv, figure_axes.csv,
figure_comparisons.csv, recipe.csv (all committed) and compare.csv / not_reproduced.csv (written by
replay.py).  Uses replay.py only for the stream (checks 3 and 4).

Run:  python checks.py
"""

import itertools
import math
from collections import defaultdict

import numpy as np
from scipy import stats

from replay import HERE, SEED, TOL_PT, r_runif, read_csv

axes = {r["panel"]: r for r in read_csv("figure_axes.csv")}
rec = read_csv("recipe.csv")
pts = defaultdict(list)
for r in read_csv("figure_points.csv"):
    pts[(r["panel"], r["intensity"], r["group"])].append(r)
u = r_runif(SEED, 3000)


def vpp(panel):
    """axis units per PDF point (absolute)."""
    return abs(float(axes[panel]["value_per_pt"]))


def name(k):
    return f"{k[0]} {k[1] + ' ' if k[1] else ''}{k[2]}"


def gen_values(r):
    n, s = int(r["n"]), int(r["start"])
    return float(r["lo"]) + (float(r["hi"]) - float(r["lo"])) * u[s:s + n]


print("=== 0. What was read from the PDF ===")
by_panel = defaultdict(int)
for k, v in pts.items():
    by_panel[k[0]] += len(v)
print(f"{sum(by_panel.values())} dots in {len(pts)} groups:",
      ", ".join(f"{p} {n} dots in {sum(1 for k in pts if k[0] == p)} groups" for p, n in by_panel.items()))
print("dots per group:", {p: sorted({len(v) for k, v in pts.items() if k[0] == p}) for p in by_panel})
print("axis tick fit, largest residual (axis units):",
      {p: float(a["max_tick_residual"]) for p, a in axes.items()})

print("\n=== 1. Recipe status of the groups ===")
cnt = defaultdict(int)
for r in rec:
    cnt[r["status"]] += 1
print({k: v for k, v in cnt.items()})
for r in rec:
    if r["status"] == "none":
        print("  no stretch found:", name((r["panel"], r["intensity"], r["group"])), f"(best line holds {r['matched']} of {r['n']} dots)")
    elif r["status"] == "partial":
        print("  partly:", name((r["panel"], r["intensity"], r["group"])), f"{r['matched']} of {r['n']} dots; off the line: dots {r['not_reproduced_mice']}")
starts = defaultdict(list)
for r in rec:
    if r["status"] != "none":
        starts[(int(r["start"]), int(r["n"]))].append(name((r["panel"], r["intensity"], r["group"])))
print("stream stretches used (0-based start, length): " + ", ".join(f"{s}+{n}" for (s, n) in sorted(starts)))

print("\n=== 2. Size of the differences between plotted and generated dots (claimed dots) ===")
cmp_rows = read_csv("compare.csv")
d_pt = defaultdict(list)
for r in cmp_rows:
    d_pt[r["panel"]].append(abs(float(r["published"]) - float(r["generated"])) / vpp(r["panel"]))
allv = [x for v in d_pt.values() for x in v]
print(f"{len(allv)} dots: largest difference {max(allv):.4f} pt, median {np.median(allv):.5f} pt (tolerance {TOL_PT} pt)")
print("largest per panel (pt):", {p: round(max(v), 4) for p, v in d_pt.items()})
spans = {p: float(np.ptp([float(r["y_pt"]) for k, v in pts.items() if k[0] == p for r in v])) for p in axes}
print("vertical spread of the dots per panel (pt):", {p: round(s, 1) for p, s in spans.items()})

print("\n=== 3. The fitted bounds are round numbers ===")
dec = defaultdict(int)
dev = []
for r in rec:
    if r["status"] == "none":
        continue
    dec[int(r["dec"])] += 1
    for fit, rd in ((r["free_fit_lo"], r["lo"]), (r["free_fit_hi"], r["hi"])):
        dev.append(abs(float(fit) - float(rd)) / vpp(r["panel"]))
print(f"{len(dev)} bounds (lo, hi of {len(dev) // 2} groups) fitted without any rounding; rounded to {dict(sorted(dec.items()))} (decimals: groups)")
print(f"largest distance between a free fit and its rounded bound: {max(dev):.4f} pt, median {np.median(dev):.4f} pt")
print("lo, hi in axis units:", "; ".join(f"{name((r['panel'], r['intensity'], r['group']))} {r['lo']}-{r['hi']}"
                                       for r in rec if r["status"] != "none"))

print("\n=== 4. Other starting positions do not fit ===")
worst = []
for r in rec:
    if r["status"] != "full":
        continue
    k = (r["panel"], r["intensity"], r["group"])
    ys = np.array([float(d["y_pt"]) for d in pts[k]])
    n, s = int(r["n"]), int(r["start"])
    best_other = None
    for o in range(0, 3000 - n):
        if o == s:
            continue
        w = u[o:o + n]
        A = np.c_[np.ones(n), w]
        c = np.linalg.lstsq(A, ys, rcond=None)[0]
        m = float(np.abs(ys - A @ c).max())
        if best_other is None or m < best_other[0]:
            best_other = (m, o)
    w = u[s:s + n]
    c = np.linalg.lstsq(np.c_[np.ones(n), w], ys, rcond=None)[0]
    own = float(np.abs(ys - (c[0] + c[1] * w)).max())
    worst.append((best_other[0], own, k, best_other[1]))
worst.sort()
print(f"{len(worst)} fully matching groups: largest residual of the matched stretch {max(w[1] for w in worst):.4f} pt; "
      f"smallest residual of the best OTHER start among 2,990 starts {worst[0][0]:.3f} pt ({name(worst[0][2])}, start {worst[0][3]})")

print("\n=== 5. Groups that share a stretch are exact linear transforms of each other ===")
rs = []
for (s, n), names in sorted(starts.items()):
    if len(names) < 2:
        continue
    ks = [(r["panel"], r["intensity"], r["group"]) for r in rec if r["status"] != "none" and int(r["start"]) == s and int(r["n"]) == n]
    cols = {}
    for k in ks:
        r = next(x for x in rec if (x["panel"], x["intensity"], x["group"]) == k)
        bad = {int(m) for m in r["not_reproduced_mice"].split()}
        cols[k] = {m: float(d["value"]) for m, d in enumerate(pts[k], 1) if m not in bad}
    pr = []
    for a, b in itertools.combinations(ks, 2):
        common = sorted(set(cols[a]) & set(cols[b]))
        if len(common) >= 5:
            pr.append(abs(np.corrcoef([cols[a][m] for m in common], [cols[b][m] for m in common])[0, 1]))
    print(f"  stretch start {s}, n {n}: {len(ks)} groups, {len(pr)} pairs, smallest |r| = {min(pr):.7f}")
    rs += pr
print(f"all {len(rs)} pairs: smallest |r| = {min(rs):.7f}")
fig_start = defaultdict(set)
for (s, n), names in starts.items():
    for nm in names:
        fig_start[nm.split()[0][:4]].add(s)
print("stretch starts used per figure:", {k: sorted(v) for k, v in fig_start.items()})
# distinct groups of one animal set drawn from the same stream positions in Fig. 2B and Fig. 5B
for s in (2, 10, 18, 26):
    names = starts.get((s, 8), [])
    print(f"  start {s}, n 8: " + ", ".join(names))

print("\n=== 6. Error bars are mean +/- SD of the plotted dots ===")
ebs = read_csv("figure_errorbars.csv")
rec_by = {(r["panel"], r["intensity"], r["group"]): r for r in rec}
match = 0
exc = []
for e in ebs:
    k = (e["panel"], e["intensity"], e["group"])
    v = np.array([float(d["value"]) for d in pts[k]])
    dc = abs(float(e["centre_value"]) - v.mean()) / vpp(e["panel"])
    dh = abs(float(e["half_height_value"]) - v.std(ddof=1)) / vpp(e["panel"])
    if dc <= TOL_PT and dh <= TOL_PT:
        match += 1
    else:
        exc.append((k, e, v, dc, dh))
print(f"{len(ebs)} error bars read; {match} equal mean +/- SD (n-1) of the plotted dots within {TOL_PT} pt")
for k, e, v, dc, dh in exc:
    r = rec_by.get(k)
    msg = f"  {name(k)}: bar centre {float(e['centre_value']):.3f}, half-height {float(e['half_height_value']):.3f}; plotted dots mean {v.mean():.3f}, SD {v.std(ddof=1):.3f}"
    if r and r["status"] != "none":
        g = gen_values(r)
        gdc = abs(float(e["centre_value"]) - g.mean()) / vpp(k[0])
        gdh = abs(float(e["half_height_value"]) - g.std(ddof=1)) / vpp(k[0])
        msg += f"; generated values (all {len(g)}) mean {g.mean():.3f}, SD {g.std(ddof=1):.3f} -> differences {gdc:.3f} pt, {gdh:.3f} pt"
    print(msg)
    if r and r["status"] != "none":
        # which plotted dots must replace generated ones for the bar to equal mean +/- SD of the result?
        off = [int(m) for m in r["not_reproduced_mice"].split()]
        g = gen_values(r)
        pub = np.array([float(d["value"]) for d in pts[k]])
        found = []
        for q in range(len(off) + 1):
            for sub in itertools.combinations(off, q):
                x = g.copy()
                for m in sub:
                    x[m - 1] = pub[m - 1]
                if (abs(float(e["centre_value"]) - x.mean()) / vpp(k[0]) <= TOL_PT
                        and abs(float(e["half_height_value"]) - x.std(ddof=1)) / vpp(k[0]) <= TOL_PT):
                    found.append(sub)
        desc = ["none (all generated values)" if not f else "dots " + " ".join(map(str, f)) for f in found]
        print(f"     bar = mean +/- SD of the generated values with these plotted dots substituted: "
              f"{desc if desc else 'no subset'} (dots off the stream: {off})")

print("\n=== 7. Dots that differ from the stretch (not claimed) ===")
nr = read_csv("not_reproduced.csv")
for r in nr:
    d = float(r["published"]) - float(r["generated"])
    k = (r["panel"], r["intensity"], r["group"])
    rg = rec_by[k]
    rng = float(rg["hi"]) - float(rg["lo"])
    print(f"  {name(k)} dot {r['mouse']}: plotted {float(r['published']):.3f}, generated {float(r['generated']):.3f}, "
          f"difference {d:+.3f} axis units ({d / rng:+.4f} of the range)")
whole = [r for r in nr if abs(float(r["published"]) - float(r["generated"]) - round(float(r["published"]) - float(r["generated"]))) < 0.003]
print(f"{len(whole)} of {len(nr)} differences are whole numbers of axis units (within 0.003):",
      [round(float(r["published"]) - float(r["generated"])) for r in whole])
step = 1.978
fig2b = [r for r in nr if r["panel"] == "Fig2B"]
print(f"the {len(fig2b)} Fig. 2B differences divided by {step}:",
      [round((float(r["published"]) - float(r["generated"])) / step, 2) for r in fig2b])

print("\n=== 8. Group comparisons: one-way ANOVA with Bonferroni t tests on the plotted dots vs the printed labels ===")
cmps = read_csv("figure_comparisons.csv")


def star(p):
    return "****" if p < 1e-4 else "***" if p < 1e-3 else "**" if p < 1e-2 else "*" if p < 0.05 else "ns"


agree = 0
rows = []
for c in cmps:
    panel, inten = c["panel"], c["intensity"]
    ks = [k for k in pts if k[0] == panel and k[1] == inten]
    groups = {k[2]: np.array([float(d["value"]) for d in pts[k]]) for k in ks}
    N = sum(len(v) for v in groups.values())
    kk = len(groups)
    sse = sum(((v - v.mean()) ** 2).sum() for v in groups.values())
    mse = sse / (N - kk)
    a, b = groups[c["group_left"]], groups[c["group_right"]]
    t = (a.mean() - b.mean()) / math.sqrt(mse * (1 / len(a) + 1 / len(b)))
    p = min(1.0, 2 * stats.t.sf(abs(t), N - kk) * kk * (kk - 1) / 2)
    rows.append((panel, inten, c["group_left"], c["group_right"], c["label"], p, star(p)))
    agree += star(p) == c["label"]
print(f"{len(rows)} labelled brackets; the label matches the Bonferroni p value from the plotted dots in {agree}")
for panel, inten, l, r_, lab, p, s in rows:
    print(f"  {panel} {inten or '-'} {l} vs {r_}: printed {lab:<4} computed p = {p:.2e} ({s}){'' if s == lab else '  <-- differs'}")

print("\n=== 9. Numbers of dots against the stated sample sizes ===")
print("Fig. 2 and Fig. 5 captions: 'n = 6 per group' for the confocal image panels (C to F);"
      " Fig. 2C-2E plot", sorted({len(v) for k, v in pts.items() if k[0] in ('Fig2C', 'Fig2D', 'Fig2E')}),
      "dots per group, Fig. 2F", sorted({len(v) for k, v in pts.items() if k[0] == 'Fig2F'}),
      ", the ERG panels (Fig. 2B, 5B)", sorted({len(v) for k, v in pts.items() if k[0] in ('Fig2B', 'Fig5B_scotopic', 'Fig5B_photopic')}))
