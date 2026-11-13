"""Regenerate 18 columns of the Extended Data Fig. 1 source data of PMC13236602 from two seeded streams.

Paper: Wang Z. et al., "Degradation of G-quadruplex-binding proteins in chromatin using G4-ligand-based
proteolysis-targeting chimeras", Nature Chemistry 18(6), 1092-1101 (2026). https://doi.org/10.1038/s41557-026-02111-y

The supplementary workbook (41557_2026_2111_MOESM10_ESM.xlsx, transcribed in ed_fig1_source_data.csv) holds,
for every compound, 3 replicate columns x 18 ligand concentrations of "%Inhibition". Eighteen of those columns
(6 compound/sheet combinations x 3 replicates) equal the clipped output of np.random.normal(0, 3, n):

    np.random.seed(4); noise = np.random.normal(0, 3, 378)   # 12 columns of 18 draws, ED Fig. 1a and 1b
    np.random.seed(7); noise = np.random.normal(0, 3, 323)   # 6 columns of 18 draws, ED Fig. 1c
    column = np.maximum(noise[start:start + 18], 0)          # negative draws are published as 0

Seed 4 (start = stream position of the column's first value):
    108, 126, 144  ED Fig. 1a G4L-PROTAC2   | 162, 180, 198  ED Fig. 1b G4L-PROTAC12
    216, 234, 252  ED Fig. 1a PDS           | 324, 342, 360  ED Fig. 1a G4L-PROTAC5
Seed 7:
    215, 233, 251  ED Fig. 1c G4L-PROTAC1   | 269, 287, 305  ED Fig. 1c PDS
(the rest of each stream is not found anywhere in the workbook).

Run:  python replay.py    (needs only numpy; writes compare.csv; exits non-zero if any cell fails)
"""

import csv
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent

# --- the generating recipe ---------------------------------------------------------------
np.random.seed(4)
assert np.array_equal(np.random.normal(0, 3, 378), 3 * np.random.RandomState(4).standard_normal(378))
STREAM = {seed: 3.0 * np.random.RandomState(seed).standard_normal(20000) for seed in (4, 7)}   # normal(0, 3)
A, B, C = "Extended Data Fig. 1a", "Extended Data Fig. 1b", "Extended Data Fig. 1c"
COLUMNS = []                                   # (seed, stream position of the first value, sheet, compound)
for start, compound in ((108, "G4L-PROTAC2"), (216, "PDS"), (324, "G4L-PROTAC5")):
    COLUMNS += [(4, start + 18 * k, A, compound, k + 1) for k in range(3)]
COLUMNS += [(4, 162 + 18 * k, B, "G4L-PROTAC12", k + 1) for k in range(3)]
for start, compound in ((215, "G4L-PROTAC1"), (269, "PDS")):
    COLUMNS += [(7, start + 18 * k, C, compound, k + 1) for k in range(3)]

# Three cells in the first row of ED Fig. 1c hold short 4-digit numbers instead of the draw; they are
# compared and written to compare.csv but not counted as reproduced (see README, "Not explained").
KNOWN_MISS = {("Extended Data Fig. 1c", "H3"), ("Extended Data Fig. 1c", "I3"), ("Extended Data Fig. 1c", "W3")}

# --- compare with the published values ------------------------------------------------------
pub = list(csv.DictReader(open(HERE / "ed_fig1_source_data.csv", encoding="utf-8")))
index = {(r["sheet"], r["compound"], int(r["replicate"]), int(r["row"])): r for r in pub}

out, n_pos, n_zero, n_pos_ok, n_zero_ok, bad, missed = [], 0, 0, 0, 0, [], []
for seed, start, sheet, compound, rep in COLUMNS:
    for i in range(18):
        r = index[(sheet, compound, rep, 3 + i)]
        draw = float(STREAM[seed][start + i])
        gen = max(draw, 0.0)
        p = float(r["value"])
        if (sheet, r["cell"]) in KNOWN_MISS:
            if abs(p - gen) <= 1e-9 or (p == 0 and draw <= 0):
                bad.append((sheet, r["cell"], p, gen, "expected not to reproduce"))
            missed.append((r["cell"], p, gen))
            out.append({"sheet": sheet, "cell": r["cell"], "compound": compound, "replicate": rep,
                        "log_ligand_M": r["log_ligand_M"], "seed": seed, "stream_position": start + i,
                        "published": r["value"], "generated": repr(gen), "diff": f"{p - gen:.2e}",
                        "unclipped_draw": repr(draw)})
            continue
        if p == 0:
            ok = draw <= 0                             # published 0: the draw is negative (clipped)
            n_zero += 1
            n_zero_ok += ok
        else:
            half = 0.5 * 10.0 ** (math.floor(math.log10(p)) - 14)   # half a unit of the 15th significant digit
            ok = abs(p - gen) <= half + 4 * np.spacing(p)           # the workbook keeps 15 significant digits
            n_pos += 1
            n_pos_ok += ok
        if not ok:
            bad.append((sheet, r["cell"], p, gen))
        d = p - gen
        out.append({"sheet": sheet, "cell": r["cell"], "compound": compound, "replicate": rep,
                    "log_ligand_M": r["log_ligand_M"], "seed": seed, "stream_position": start + i,
                    "published": r["value"], "generated": repr(gen), "diff": "0" if d == 0 else f"{d:.2e}",
                    "unclipped_draw": repr(draw)})

with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, list(out[0]))
    w.writeheader()
    w.writerows(out)

# --- search the rest of the workbook for the same streams ------------------------------------
pos = np.sort(np.concatenate([z[z > 0] for z in STREAM.values()]))   # positive draws of both 20,000-draw streams
used = {(s, c, k) for _, _, s, c, k in COLUMNS}
other_full = other_hits = 0
for r in pub:
    if (r["sheet"], r["compound"], int(r["replicate"])) in used or r["value"] in ("", "None"):
        continue
    digits = len(r["value"].replace("-", "").replace(".", "").lstrip("0"))
    if digits < 10 or float(r["value"]) <= 0:
        continue
    other_full += 1
    j = np.searchsorted(pos, float(r["value"]))
    other_hits += any(0 <= k < len(pos) and abs(pos[k] - float(r["value"])) < 1e-9 for k in (j - 1, j))
print(f"search: {other_full} other positive cells with 10+ significant digits in the four sheets; "
      f"{other_hits} equal a positive draw of the seed-4 or seed-7 streams (first 20,000 draws each)")

for seed, sheet, compound in sorted({(g, s, c) for g, _, s, c, _ in COLUMNS}):
    rows = [o for o in out if o["sheet"] == sheet and o["compound"] == compound]
    print(f"{sheet[-2:]} {compound}: {len(rows)} cells, seed {seed}, columns start at stream positions "
          f"{sorted(o['stream_position'] for o in rows if o['replicate'] and o['cell'][1:] == '3')}")
for b in bad:
    print("MISMATCH", b)
ok = n_pos_ok + n_zero_ok
n = n_pos + n_zero
print("not reproduced (excluded from the count): " + ", ".join(f"{c} published {p}, draw would give {g:.4g}" for c, p, g in missed))
print(f"\n{ok} of {n} claimed cells reproduced ({n_pos_ok} of {n_pos} positive values within half a unit of the 15th "
      f"significant digit of the draw, {n_zero_ok} of {n_zero} zeros where the draw is negative); "
      f"{len(missed)} further cells of these columns do not reproduce.")
sys.exit(0 if ok == n else 1)
