"""Optional search (about 40 s): which seeds of np.random.RandomState give 3 * standard_normal draws that
equal published positive cells (10+ significant digits) of ED Fig. 1a-d?

For every seed 0..399,999 the first 700 draws of normal(0, 3) are compared with all such cells (tolerance
1e-9). Seeds that match 2 or more cells are printed with their counts; a chance match is far rarer than that.
Run:  python seed_sweep.py
"""
import csv
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
cells = [float(r["value"]) for r in csv.DictReader(open(HERE / "ed_fig1_source_data.csv", encoding="utf-8"))
         if len(r["value"].replace("-", "").replace(".", "").lstrip("0")) >= 10 and float(r["value"]) > 0]
target = np.unique(cells)
print(f"{len(target)} distinct positive cells with 10+ significant digits")
hits = {}
for seed in range(400000):
    z = 3 * np.random.RandomState(seed).standard_normal(700)
    pos = np.sort(z[z > 0])
    j = np.searchsorted(pos, target)
    n = sum(int((np.abs(pos[np.clip(j + o, 0, len(pos) - 1)] - target) < 1e-9).sum()) for o in (-1, 0))
    if n >= 2:
        hits[seed] = n
print("seeds matching 2+ cells (seed: cells):", hits)
