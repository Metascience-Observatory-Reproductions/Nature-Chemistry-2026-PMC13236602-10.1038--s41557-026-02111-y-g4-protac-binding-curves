"""Transcribe the published source data (Extended Data Fig. 1a-d) from the supplementary workbook.

Optional: needs openpyxl and the workbook in sources/ (download it from the article page on
Europe PMC / Nature: file 41557_2026_2111_MOESM10_ESM.xlsx). Its output is committed, so the
other scripts do not need it:
  ed_fig1_source_data.csv   one row per data cell (18 concentrations x 3 replicate columns per compound)
  ed_fig1_fit_summaries.csv the curve-fit summary tables printed to the right of each sheet
"""
import csv
from pathlib import Path

import openpyxl
from openpyxl.utils import get_column_letter as L

HERE = Path(__file__).resolve().parent
wb = openpyxl.load_workbook(HERE / "sources" / "41557_2026_2111_MOESM10_ESM.xlsx", data_only=True)


def txt(v):
    """The number as stored (15 significant digits at most); integers without a decimal point."""
    if isinstance(v, float) and v == int(v) and abs(v) < 1e15:
        return str(int(v))
    return repr(v) if isinstance(v, float) else str(v)


data, fits = [], []
for sh in wb.sheetnames:
    ws = wb[sh]
    last = 22 if sh.endswith(("1b", "1d")) else 25            # B..V (7 compounds) or B..Y (8 compounds)
    compound = None
    for c in range(2, last + 1):
        if ws.cell(2, c).value:
            compound, rep = ws.cell(2, c).value, 0
        rep += 1
        for r in range(3, 21):
            v = ws.cell(r, c).value
            data.append({"sheet": sh, "cell": f"{L(c)}{r}", "row": r, "column": L(c), "compound": compound,
                         "replicate": rep, "log_ligand_M": txt(ws.cell(r, 1).value), "value": txt(v)})
    lab = next(c for c in range(24, 40) for r in range(1, 8) if ws.cell(r, c).value == "Best-fit values")
    section = None
    for r in range(3, 26):
        name = ws.cell(r, lab).value
        if name in ("Best-fit values", "95% CI (profile likelihood)", "Goodness of Fit", "Number of points"):
            section = name
            continue
        if name is None or section is None:
            continue
        for c in range(lab + 1, lab + 10):
            if ws.cell(2, c).value and ws.cell(r, c).value is not None:
                fits.append({"sheet": sh, "compound": ws.cell(2, c).value, "section": section, "parameter": name,
                             "value": txt(ws.cell(r, c).value)})

for fn, rows in (("ed_fig1_source_data.csv", data), ("ed_fig1_fit_summaries.csv", fits)):
    with open(HERE / fn, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(fn, len(rows), "rows")
