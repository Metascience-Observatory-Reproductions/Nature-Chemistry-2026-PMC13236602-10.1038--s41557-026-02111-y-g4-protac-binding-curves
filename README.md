# Reproducing data in "Degradation of G-quadruplex-binding proteins in chromatin using G4-ligand-based proteolysis-targeting chimeras" with a random number generator

**Summary**

- 321 of 324 cells in 18 replicate columns of the Extended Data Fig. 1 source data (sheets 1a, 1b, 1c; six compound and sheet combinations) equal the output of `np.random.normal(0, 3, n)` with `np.random.seed(4)` (12 columns) or `np.random.seed(7)` (6 columns), clipped at 0.
- 153 positive cells equal the generated draw to 14 or more significant digits; 168 zeros fall exactly where the draw is negative. A sweep of seeds 0–399,999 finds no other seed that matches two or more of the full-precision positive cells elsewhere in the workbook.
- The paper presents these values as binding-assay data: "Data are presented as mean ± s.d. with individual data points overlaid; n = 3 independent experiments." It does not say they were simulated.
- All six compound and sheet combinations with a curve-fit R² below 0.2 are exactly the six that match the generator. Three cells of row 3 in sheet 1c do not match and are listed under "Not explained".

## Paper

Zixuan Wang, Xuan He, Xiaoyun Zhang, Jochen Spiegel, Sean M. Flynn and Shankar Balasubramanian. "Degradation of G-quadruplex-binding proteins in chromatin using G4-ligand-based proteolysis-targeting chimeras". *Nature Chemistry* 18(6), 1092–1101 (2026). DOI: [10.1038/s41557-026-02111-y](https://doi.org/10.1038/s41557-026-02111-y). Europe PMC: [PMC13236602](https://europepmc.org/article/PMC/PMC13236602).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Dataset

The values are in the supplementary workbook `41557_2026_2111_MOESM10_ESM.xlsx`, which holds one sheet per panel (Extended Data Fig. 1a–d). It corresponds to the source file the article lists as "Source Data Extended Data Fig. 1 Statistical source data." Each sheet has 18 ligand concentrations (column A, "Log[Ligand] (M)", −11 to −5) and, for each compound, three replicate columns of competition values (rows 3–20), with a curve-fit summary to the right. `ed_fig1_source_data.csv` is a transcription of all 1,620 data cells and `ed_fig1_fit_summaries.csv` of the fit tables (`transcribe.py` regenerates both from the workbook).

What the paper says about them (Results, "Design of G4L-PROTACs"): "We performed fluorescence polarization assays for both CRBN- and VHL-recruiting compounds to determine dissociation constant (Kd) values. G4L-PROTACs 1–11 retained strong binding to their respective E3 ligases, confirming that the linker and ligase-recruiting moieties do not impair E3 engagement (Extended Data Fig. 1a–d)." The Extended Data Fig. 1 caption says: "CRBN-binding G4L-PROTACs tested using a BODIPY FL–thalidomide probe in competition with thalidomide, pomalidomide, and G4L-PROTACs 1–12." and "VHL-binding G4L-PROTACs tested using a BODIPY FL–VH032 probe in competition with VH032, VH298, and G4L-PROTACs 1–12." The data availability statement says "Source data are provided with this paper."

## Finding

```python
import numpy as np
np.random.seed(4);  noise4 = np.random.normal(0, 3, 378)   # sheets 1a and 1b
np.random.seed(7);  noise7 = np.random.normal(0, 3, 323)   # sheet 1c
column = np.maximum(noise4[108:126], 0)                    # G4L-PROTAC2, replicate 1, K3:K20
```

- Every reproduced column is 18 consecutive draws of a normal distribution with mean 0 and standard deviation 3, with negative draws published as 0. Replicates are consecutive blocks of 18 (3 × 18 = 54 draws per compound).
- Seed 4: G4L-PROTAC2 (1a) at positions 108–161, G4L-PROTAC12 (1b) 162–215, PDS (1a) 216–269, G4L-PROTAC5 (1a) 324–377. Seed 7: G4L-PROTAC1 (1c) 215–268 and PDS (1c) 269–322. Positions 270–323 of the seed-4 stream are not found in the workbook.
- The reproduced cells are the draws themselves (a = 0, b = 3, no other transformation). No derived column was found; none was searched for beyond observation 6.
- The workbook stores the positive cells with 15 significant digits (for example 0.243791312850028). The paper does not say these values were simulated.

`python replay.py` regenerates all 324 cells, writes `compare.csv` and ends with `321 of 321 claimed cells reproduced (153 of 153 positive values within half a unit of the 15th significant digit of the draw, 168 of 168 zeros where the draw is negative); 3 further cells of these columns do not reproduce.` It exits non-zero on any mismatch.

## Published vs generated values

<table>
<tr><th>sheet</th><th>compound</th><th>cells</th><th>seed</th><th>stream positions</th><th>positive cells equal to the draw</th><th>zeros where draw &le; 0</th><th>not reproduced</th></tr>
<tr><td>ED Fig. 1a</td><td>G4L-PROTAC2</td><td>K3:M20</td><td>4</td><td>108&ndash;161</td><td>28 of 28</td><td>26</td><td>&ndash;</td></tr>
<tr><td>ED Fig. 1a</td><td>PDS</td><td>W3:Y20</td><td>4</td><td>216&ndash;269</td><td>27 of 27</td><td>27</td><td>&ndash;</td></tr>
<tr><td>ED Fig. 1a</td><td>G4L-PROTAC5</td><td>T3:V20</td><td>4</td><td>324&ndash;377</td><td>26 of 26</td><td>28</td><td>&ndash;</td></tr>
<tr><td>ED Fig. 1b</td><td>G4L-PROTAC12</td><td>T3:V20</td><td>4</td><td>162&ndash;215</td><td>22 of 22</td><td>32</td><td>&ndash;</td></tr>
<tr><td>ED Fig. 1c</td><td>G4L-PROTAC1</td><td>H3:J20</td><td>7</td><td>215&ndash;268</td><td>26 of 28</td><td>26</td><td>H3, I3</td></tr>
<tr><td>ED Fig. 1c</td><td>PDS</td><td>W3:Y20</td><td>7</td><td>269&ndash;322</td><td>24 of 25</td><td>29</td><td>W3</td></tr>
<tr><td colspan=5><b>total</b></td><td>153</td><td>168</td><td>3</td></tr></table>

Two excerpts of `compare.csv` (all 324 cells with the unrounded draw are there; `diff` is published − generated, about 1e-15 because the workbook keeps 15 digits):

<table>
<tr><th colspan=5>ED Fig. 1a, G4L-PROTAC2, replicate 1 (seed 4)</th></tr>
<tr><th>cell</th><th>stream position</th><th>published</th><th>generated (15 significant digits)</th><th>diff</th></tr>
<tr><td>K3</td><td>108</td><td>0.243791312850028</td><td>0.243791312850028</td><td>-4.16e-16</td></tr>
<tr><td>K4</td><td>109</td><td>0</td><td>0</td><td>0</td></tr>
<tr><td>K5</td><td>110</td><td>6.09653797666935</td><td>6.09653797666935</td><td>-8.88e-16</td></tr>
<tr><td>K6</td><td>111</td><td>1.27754013915823</td><td>1.27754013915823</td><td>-8.88e-16</td></tr>
<tr><td>K7</td><td>112</td><td>0</td><td>0</td><td>0</td></tr>
<tr><td>K19</td><td>124</td><td>2.15482316687015</td><td>2.15482316687015</td><td>4.44e-15</td></tr>
<tr><td>K20</td><td>125</td><td>1.54967889734247</td><td>1.54967889734246</td><td>5.11e-15</td></tr>
</table>

<table>
<tr><th colspan=5>ED Fig. 1c, G4L-PROTAC1, replicate 1 (seed 7); H3 is not reproduced</th></tr>
<tr><th>cell</th><th>stream position</th><th>published</th><th>generated (15 significant digits)</th><th>diff</th></tr>
<tr><td>H3</td><td>215</td><td>0.0311</td><td>0</td><td>3.11e-02</td></tr>
<tr><td>H4</td><td>216</td><td>0</td><td>0</td><td>0</td></tr>
<tr><td>H5</td><td>217</td><td>0.11750594918275</td><td>0.11750594918275</td><td>6.94e-17</td></tr>
<tr><td>H6</td><td>218</td><td>0</td><td>0</td><td>0</td></tr>
<tr><td>H7</td><td>219</td><td>1.77715572780437</td><td>1.77715572780437</td><td>-4.00e-15</td></tr>
</table>

## Supporting observations (`python checks.py`)

1. Cells with 10 or more significant digits: in the 18 reproduced columns all 81 (sheet 1a), 22 (1b) and 50 of 53 (1c; the other three are the cells of observation 7) non-zero cells have them. The other columns of the same sheets hold a mix: 170 of 236 (1a), 220 of 259 (1b), 190 of 257 (1c) and 234 of 272 (1d) have 10 or more digits, the rest 6 or fewer.
2. Of the 321 reproduced cells, 168 (52.3%) are exactly 0. The positive ones have mean 2.472, SD 1.790 and maximum 8.583; a normal(0, 3) draw clipped at 0 has P(0) = 50% and a positive part with mean 2.394 and SD 1.808. No reproduced cell exceeds 8.6, whereas active compounds in the same sheets reach 100.
3. The fit tables in the workbook agree with these values: for each of the six compound and sheet combinations, SS/(1 − R²) agrees, to the rounding of R², with the sum of squares about the mean of its 54 values (for example 147.773 vs 147.795 for G4L-PROTAC2 in 1a) and Sy.x equals sqrt(SS/50).
4. The six reproduced compound and sheet combinations are exactly the six of the 30 curve fits with R² below 0.2: G4L-PROTAC2 (1a, −0.154), G4L-PROTAC5 (1a, 0.016), PDS (1a, 0.113), G4L-PROTAC12 (1b, 0.024), G4L-PROTAC1 (1c, 0.000) and PDS (1c, 0.001). Every other fit has R² of 0.49 or more.
5. Each sheet has 3 replicate columns × 18 concentrations per compound and reports "# Y values analyzed" = 54.
6. The other 72 columns × 2 seeds × every 18-draw window of the first 20,000 draws: the best window matches 9 of 18 cells, in a mostly-zero column, which clipping alone explains. `replay.py` also finds that none of 814 other positive cells with 10 or more digits equals a positive draw of the first 20,000 draws of seed 4 or 7. `seed_sweep.py` (output in `seed_sweep_output.txt`) compares the 967 distinct positive cells with 10 or more digits against the first 700 draws of seeds 0–399,999: only seed 4 (103 cells) and seed 7 (50 cells) match more than one cell.
7. The three cells that do not reproduce, H3, I3 and W3 of sheet 1c, hold 0.0311, 0.6236 and 0.0064; the draws would give 0 (−1.72), 0.2911 and 1.917. By chance, 7 of the 367 positive draws among the first 700 of seed 4 (9 of 334 for seed 7) lie within 5e-5 of some positive cell of the unreproduced columns.

## Not explained

- H3, I3 and W3 of sheet 1c (observation 7). They are the first values of three of the six columns in the seed-7 stream. The draw for I3 rounds to 0.2911, the value in B3 (VH298, replicate 1, same row); this could be chance (observation 7).
- Seed-4 positions 0–107, 270–323 and beyond 377, and seed-7 positions 0–214 and beyond 322, are not found in any column (observation 6). The gap at 270–323 is exactly three columns long.
- Every column of sheet 1d and the other columns of 1a–1c: no match in the checks of observation 6. Other generators and transformations were not searched exhaustively.
- Why curves for G4L-PROTAC2 and G4L-PROTAC5 are flat in the CRBN-probe sheet (1a) and G4L-PROTAC1 is flat in the VHL-probe sheet (1c). The article names G4L-PROTAC2 as thalidomide-based ("two G4L-PROTACs with thalidomide (2) and VH032 (3) as E3 ligase ligand"), yet G4L-PROTAC2 has R² −0.154 in the CRBN-probe sheet 1a and 0.997 in the VHL-probe sheet 1c.

## Open checks

- Which ligase ligand each of G4L-PROTAC1–12 carries is not stated in the article text; the Supplementary Information (synthetic procedures) was not available here. If a compound lacks the ligand for a given probe, a flat curve may be expected, but that would not explain why its values equal generator output.
- The plotted curves in Extended Data Fig. 1 were not compared with the workbook.
- The raw plate readings behind the percentages were not available.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access supplementary-spreadsheet screen, 2026-11-11).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.

The repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

## Technical notes

- `np.random.normal(0, 3, n)` equals `3 * np.random.RandomState(seed).standard_normal(n)` (asserted in `replay.py`). A stream position is the number of normal draws made since seeding; seed-7 columns start at position 215, an odd position, which is consistent with 215 earlier draws from the same seeded stream.
- Equality is tested to half a unit of the 15th significant digit plus 4 floating-point spacings (the workbook keeps 15 digits); the largest absolute difference among the 153 positive cells is 5.3e-15 and the largest relative difference 4.1e-15. A published 0 counts as reproduced only where the unclipped draw is negative or zero, and a published positive value only where it equals the draw.
- In "Generator details", the column labels '0.115905638937952', '0.0' and '0.171171490038301' are row-3 values that the screen read as headers: those blocks are columns M (G4L-PROTAC2 replicate 3), V (G4L-PROTAC5 replicate 3) and Y (PDS replicate 3) of sheet 1a. The kit's 55 claimed values are among the 321 cells above.
- No MATLAB, Octave or R replay is provided: the stream is NumPy's legacy `RandomState` Mersenne Twister, and the paper names no code for these values (GraphPad Prism is named for the fits).

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | 41557_2026_2111_MOESM10_ESM.xlsx [Extended Data Fig. 1a], column '0.115905638937952' | `np.random.seed(4)`, then `np.random.normal(0, 3, 162)` | — | 144–161 | 11 of 11 |
| F1B2 | 41557_2026_2111_MOESM10_ESM.xlsx [Extended Data Fig. 1a], column 'PDS' | `np.random.seed(4)`, then `np.random.normal(0, 3, 234)` | — | 216–233 | 11 of 11 |
| F1B3 | 41557_2026_2111_MOESM10_ESM.xlsx [Extended Data Fig. 1a], column 'G4L-PROTAC2' | `np.random.seed(4)`, then `np.random.normal(0, 3, 126)` | — | 108–125 | 10 of 10 |
| F1B4 | 41557_2026_2111_MOESM10_ESM.xlsx [Extended Data Fig. 1a], column '0.0' | `np.random.seed(4)`, then `np.random.normal(0, 3, 378)` | — | 360–377 | 10 of 10 |
| F1B5 | 41557_2026_2111_MOESM10_ESM.xlsx [Extended Data Fig. 1a], column '0.171171490038301' | `np.random.seed(4)`, then `np.random.normal(0, 3, 269)` | — | 252–268 | 8 of 8 |
| F2B1 | 41557_2026_2111_MOESM10_ESM.xlsx [Extended Data Fig. 1b], column 'G4L-PROTAC12' | `np.random.seed(4)`, then `np.random.normal(0, 3, 178)` | — | 165–177 | 5 of 5 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **Normal draws** count standard-normal values (NumPy's legacy polar method, generated in pairs).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this write-up |
| `ed_fig1_source_data.csv` | the published source data of Extended Data Fig. 1a–d, transcribed (1,620 cells) |
| `ed_fig1_fit_summaries.csv` | the curve-fit tables printed beside each sheet |
| `replay.py` | regenerates the 324 cells with NumPy, writes `compare.csv`, exits non-zero on a mismatch |
| `compare.csv` | published, generated, diff for each cell, with the unclipped draw |
| `checks.py` | consistency checks that need no generator (observations 1–7) |
| `seed_sweep.py`, `seed_sweep_output.txt` | optional sweep of seeds 0–399,999 and its saved output |
| `transcribe.py` | rebuilds the two CSV files from the workbook (needs `openpyxl` and the file in `sources/`) |
| `requirements.txt`, `.gitignore` | `numpy`; `sources/` is not committed |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
python seed_sweep.py   # optional, about 40 s
cd rngdetect_replay_kit && python replay.py
```

**Funding stated** (Acknowledgements). "Z.W. is supported by a Krishnan-Ang Studentship. The Balasubramanian laboratory is supported by Cancer Research UK core (C9545/A29580; DRCQQR-Nov21/100001) and programme award funding (C9681/A29214; DRCPGM-Jun25/100004) and Herchel Smith Funds."
