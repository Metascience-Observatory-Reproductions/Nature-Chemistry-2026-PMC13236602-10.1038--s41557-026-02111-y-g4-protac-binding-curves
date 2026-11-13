"""Consistency checks on the Extended Data Fig. 1 source data that need no random-number generator.

Reads ed_fig1_source_data.csv, ed_fig1_fit_summaries.csv and compare.csv (written by replay.py).
Run:  python checks.py
"""
import csv
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
data = list(csv.DictReader(open(HERE / "ed_fig1_source_data.csv", encoding="utf-8")))
fits = list(csv.DictReader(open(HERE / "ed_fig1_fit_summaries.csv", encoding="utf-8")))
cmp_ = list(csv.DictReader(open(HERE / "compare.csv", encoding="utf-8")))
REPRO = {(r["sheet"], r["compound"]) for r in cmp_}          # the 6 sheet/compound combinations (3 columns each)
MISSED = {r["cell"] for r in cmp_ if abs(float(r["diff"])) > 1e-9}   # the 3 cells that do not reproduce
OK = [r for r in cmp_ if r["cell"] not in MISSED or r["sheet"] != "Extended Data Fig. 1c"]
SHEETS = ["Extended Data Fig. 1a", "Extended Data Fig. 1b", "Extended Data Fig. 1c", "Extended Data Fig. 1d"]


def fit(sheet, compound, param, section="Goodness of Fit"):
    return next(float(r["value"]) for r in fits if (r["sheet"], r["compound"], r["section"], r["parameter"])
                == (sheet, compound, section, param))


def sig_digits(s):
    return len(s.replace("-", "").replace(".", "").lstrip("0"))


print("1. Digits stored per cell (non-zero cells), reproduced columns vs the rest of each sheet")
for sh in SHEETS:
    rows = [r for r in data if r["sheet"] == sh and float(r["value"]) != 0]
    mine = [r for r in rows if (sh, r["compound"]) in REPRO]
    rest = [r for r in rows if (sh, r["compound"]) not in REPRO]
    f = lambda rs: (f"{len(rs):4d} cells: {sum(sig_digits(r['value']) >= 10 for r in rs):4d} with 10+ significant "
                    f"digits, {sum(sig_digits(r['value']) <= 6 for r in rs):4d} with 6 or fewer")
    print(f"   {sh[-2:]}  reproduced columns: {f(mine) if mine else '   none'};  other columns: {f(rest)}")

print("\n2. The 18 reproduced columns (3 cells excluded, see README): zeros and the size of the non-zero values")
vals = np.array([float(r["published"]) for r in OK])
pos = vals[vals > 0]
print(f"   {len(vals)} cells: {np.sum(vals == 0)} are exactly 0 ({100 * np.mean(vals == 0):.1f}%), "
      f"{len(pos)} are positive; the positives have mean {pos.mean():.3f}, sd {pos.std(ddof=1):.3f}, max {pos.max():.3f}")
print(f"   (a normal(0, 3) draw clipped at 0 has P(0) = 50%, and its positive part has mean "
      f"{3 * np.sqrt(2 / np.pi):.3f} and sd {3 * np.sqrt(1 - 2 / np.pi):.3f})")
print("   the 18 columns hold no value outside 0 .. %.1f, whereas the active compounds in the same sheets run to 100" % vals.max())

print("\n3. Reported curve-fit summaries vs the 54 values (3 replicate columns x 18 concentrations) of the same compound")
print("   R squared = 1 - SS/SStot, so SStot = SS/(1 - R2) can be compared with the sum of squares about the mean;")
print("   Sy.x = sqrt(SS / degrees of freedom)")
print(f"   {'sheet':5s} {'compound':13s} {'n':>3s} {'SStot from data':>15s} {'SS/(1-R2)':>10s} {'Sy.x':>6s} {'sqrt(SS/50)':>11s}")
for sh, comp in sorted(REPRO):
    v = np.array([float(r["value"]) for r in data if r["sheet"] == sh and r["compound"] == comp])
    ss, r2, syx = fit(sh, comp, "Sum of Squares"), fit(sh, comp, "R squared"), fit(sh, comp, "Sy.x")
    print(f"   {sh[-2:]:5s} {comp:13s} {len(v):3d} {((v - v.mean()) ** 2).sum():15.3f} {ss / (1 - r2):10.3f} {syx:6.3f} "
          f"{(ss / fit(sh, comp, 'Degrees of Freedom')) ** 0.5:11.3f}")

print("\n4. R squared of each reported fit (1a, 1b: CRBN probe; 1c, 1d: VHL probe)")
r2 = {(r["sheet"][-2:], r["compound"]): float(r["value"]) for r in fits if r["parameter"] == "R squared"}
low = sorted(k for k, v in r2.items() if v < 0.2)
print("   compounds with R2 < 0.2 in any sheet:", ", ".join(f"{c} ({s}, R2 = {r2[(s, c)]})" for s, c in low))
print("   the reproduced compounds:            ", ", ".join(f"{c} ({s[-2:]})" for s, c in sorted(REPRO)))
print(f"   {'compound':13s} {'CRBN sheet R2':>14s} {'VHL sheet R2':>13s}")
for n in ["G4L-PROTAC%d" % i for i in range(1, 13)] + ["PDS"]:
    c = [r2.get((s, n)) for s in ("1a", "1b")]
    v = [r2.get((s, n)) for s in ("1c", "1d")]
    print(f"   {n:13s} {next((x for x in c if x is not None), float('nan')):14.4f} "
          f"{next((x for x in v if x is not None), float('nan')):13.4f}")

print("\n5. Replicates and number of points")
for sh in SHEETS:
    comps = {}
    for r in data:
        if r["sheet"] == sh:
            comps.setdefault(r["compound"], set()).add(r["replicate"])
    n_pts = {fit(sh, c, "# Y values analyzed", "Number of points") for c in comps}
    print(f"   {sh[-2:]}: {len(comps)} compounds, replicate columns per compound {sorted({len(v) for v in comps.values()})}, "
          f"18 concentrations each, '# Y values analyzed' = {sorted(int(x) for x in n_pts)}")

print("\n6. Do the other columns of the four sheets match any run of seed 4 or seed 7 at their printed precision?")
from numpy.lib.stride_tricks import sliding_window_view as _sw

STREAMS = {4: 3.0 * np.random.RandomState(4).standard_normal(20000), 7: 3.0 * np.random.RandomState(7).standard_normal(20000)}
cols = {}
for r in data:
    cols.setdefault((r["sheet"], r["compound"], int(r["replicate"])), []).append(r["value"])
claimed = {(r["sheet"], r["compound"], int(r["replicate"])) for r in cmp_}
best = []
for key, v in cols.items():
    if key in claimed or "None" in v:
        continue
    p = np.array([float(x) for x in v])
    # tolerance: half a unit of the last printed digit (cells with 7 or fewer significant digits), else 1e-9
    tol = np.array([0.5 * 10.0 ** -len(x.split(".")[1]) if "." in x and sig_digits(x) <= 7 else 1e-9 for x in v])
    for seed, z in STREAMS.items():
        n = (np.abs(_sw(np.maximum(z, 0.0), 18) - p) <= tol + 1e-12).sum(axis=1)   # cells equal, per 18-draw window
        best.append((int(n.max()), key, seed))
best.sort(reverse=True)
print(f"   {len({b[1] for b in best})} other columns x 2 seeds x every 18-draw window of the first 20,000 draws (draws clipped at 0):")
print(f"   the best window matches {best[0][0]} of 18 cells ({best[0][1][0][-2:]} {best[0][1][1]} rep {best[0][1][2]}, seed {best[0][2]});")
print("   in columns that are mostly zeros, about half the cells match by the clipping alone, so no window is a match")

print("\n7. The three cells of ED Fig. 1c row 3 that do not reproduce")
for r in cmp_:
    if r["cell"] in MISSED and r["sheet"] == "Extended Data Fig. 1c":
        print(f"   {r['cell']} ({r['compound']}, replicate {r['replicate']}): published {r['published']}, "
              f"seed {r['seed']} position {r['stream_position']} would give {float(r['unclipped_draw']):.6f}"
              f" (clipped {float(r['generated']):g})")
v = {r["cell"]: r["value"] for r in data if r["sheet"] == "Extended Data Fig. 1c"}
print(f"   the draw for I3 rounds to {float(next(r['unclipped_draw'] for r in cmp_ if r['cell'] == 'I3' and r['sheet'].endswith('1c'))):.4f};"
      f" cell B3 (VH298, replicate 1, same row) holds {v['B3']}")

# how often does a draw land within 5e-5 of some positive cell of the unreproduced columns by chance?
other = np.array(sorted(float(x) for k, v in cols.items() if k not in claimed and "None" not in v for x in v if float(x) > 0))
for seed, z in STREAMS.items():
    n = 0
    for d in z[:700]:
        if d > 0:
            j = np.searchsorted(other, d)
            n += any(0 <= k < len(other) and abs(other[k] - d) <= 5.1e-5 for k in (j - 1, j))
    print(f"   chance level: {n} of the {int((z[:700] > 0).sum())} positive draws among the first 700 of seed {seed} lie within 5e-5 of "
          f"some positive cell of the {len(other)} in the unreproduced columns")
