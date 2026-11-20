"""Scan every page of the article PDF for runs of round plotted dots that lie on one runif() stretch.

Optional (needs PyMuPDF and sources/10.1126--sciadv.adv6642.pdf).  Every run of at least 5
consecutive same-coloured round dots, on any page, is tested against the first 3,000 draws of
set.seed(123); runif() exactly as fit_groups.py does (>= 5 dots on one line y = a + b * u within
0.01 pt), with the page y coordinate used as it is (no axis calibration, so no rounding test).
Prints one line per run; the committed output is screen/scan_pdf_output.txt.  Run:  python scan_pdf.py
"""

import fitz  # PyMuPDF

from extract_points import PDF, dot_runs
from fit_groups import MAX_START, ransac
from replay import SEED, r_runif


def main():
    u = r_runif(SEED, MAX_START)
    doc = fitz.open(PDF)
    n_runs = 0
    for pg in range(len(doc)):
        for run in dot_runs(doc[pg]):
            if len(run) < 5:
                continue
            n_runs += 1
            k, start, a, b, mask = ransac([q[2] for q in run], u)
            print(f"page {pg + 1} drawing items {run[0][0]}-{run[-1][0]} dots={len(run)} x={sum(q[1] for q in run) / len(run):.1f}"
                  f" matched={k} start={start} {''.join('1' if m else '0' for m in mask)}", flush=True)
    print(f"{n_runs} runs of >= 5 dots scanned")


if __name__ == "__main__":
    main()
