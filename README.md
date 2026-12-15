# Reproducing data in "Integrated Single-Cell Analysis Dissects Regulatory Mechanisms Underlying Tumor-Associated Macrophage Plasticity in Hepatocellular Carcinoma" with a random number generator

**Summary**

- All 266 values in the `Cor` and `p_adjust` columns of the supplementary workbook `Table S5.xlsx` (133 super-enhancer target genes) equal, to the 15 digits stored, the output of NumPy's legacy generator seeded with 123.
- The recipe is `np.random.RandomState(123)`, 1,175 draws not found in the paper, then `uniform(0.3, 0.5)` 133 times for `Cor` and `uniform(1e-06, 0.05)` 133 times for `p_adjust`, in row order.
- The paper presents these as Pearson correlations between super-enhancer accessibility and target-gene expression in SPP1+ TAMs. It does not say that any value was simulated.
- `Cor` and `p_adjust` are unrelated to each other (Spearman rho = −0.012), and the table's SPP1 row (`Cor` 0.316) differs from the R = 0.53 printed for the same super-enhancer in Figure 7C.

## Paper

Yu Gu, Wenyong Zhu, Zhihui Zhang, Huiling Shu, Hao Huang, Xiao Sun. "Integrated Single-Cell Analysis Dissects Regulatory Mechanisms Underlying Tumor-Associated Macrophage Plasticity in Hepatocellular Carcinoma". *Genes* 2025, 16(7), 817. DOI: [10.3390/genes16070817](https://doi.org/10.3390/genes16070817). Europe PMC: [PMC12294698](https://europepmc.org/article/PMC/PMC12294698).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## How to reproduce

1. **Find the published values.** Download the supplementary archive `genes-16-00817-s001.zip` from the article page (https://www.mdpi.com/article/10.3390/genes16070817/s1, or the Supplementary Materials link at https://doi.org/10.3390/genes16070817). Open `Table S5.xlsx`; its only sheet is named `Table S6`. The values are column `Cor`, cells E3:E135, and column `p_adjust`, cells F3:F135 (one row per gene, `ABCB4` to `ZNF263`). `table_S5_super_enhancers.csv` in this repository is a transcription of the whole sheet, with `Cor` and `p_adjust` copied as the text stored in the workbook, so you can check it against the original.
2. **Get the code.**
   ```
   git clone https://github.com/Metascience-Observatory-Reproductions/Genes-2025-PMC12294698-10.3390--genes16070817-super-enhancer-target-genes.git
   cd Genes-2025-PMC12294698-10.3390--genes16070817-super-enhancer-target-genes
   ```
3. **Install.** Python 3, then:
   ```
   pip install -r requirements.txt
   ```
   The replay uses NumPy's legacy `RandomState` (Mersenne Twister), whose stream has not changed between NumPy versions.
4. **Run the replay.**
   ```
   python replay.py
   ```
   It prints:
   ```
   Table S5.xlsx, sheet 'Table S6' (133 super-enhancer target genes)
   NumPy RandomState(123); 1175 draws skipped; Cor = uniform(0.3, 0.5), p_adjust = uniform(1e-06, 0.05)
   Cor:      133 of 133 cells equal the generated value (15 significant digits)
   p_adjust: 133 of 133 cells equal the generated value (15 significant digits)
   266 of 266 published cells reproduced exactly.
   ```
   Success is the last line `266 of 266 published cells reproduced exactly.` and exit status 0. It writes `compare.csv` with the published value, the generated value and their difference for every cell.
5. **Check it by hand, without this repository's code.** In any Python with NumPy:
   ```python
   import numpy as np
   rs = np.random.RandomState(123)
   rs.random_sample(1175)
   cor = rs.uniform(0.3, 0.5, 133)
   p_adjust = rs.uniform(1e-06, 0.05, 133)
   for i in range(4):
       print(float(cor[i]), float(p_adjust[i]))
   ```
   Output:
   ```
   0.3991196350610026 0.015433186218312026
   0.4436318619161621 0.027432130572138717
   0.49543304772659263 0.007341490965196117
   0.3590794600329378 0.021845321071135123
   ```
   | gene (sheet row) | `Cor` cell | published | `p_adjust` cell | published |
   |---|---|---|---|---|
   | ABCB4 (3) | E3 | 0.399119635061002 | F3 | 0.015433186218312 |
   | ABCB5 (4) | E4 | 0.443631861916162 | F4 | 0.0274321305721387 |
   | ABCC8 (5) | E5 | 0.495433047726592 | F5 | 0.00734149096519611 |
   | ACSM3 (6) | E6 | 0.359079460032937 | F6 | 0.0218453210711351 |

   Each published cell is the printed value with its digits after the 15th significant digit dropped.

## Table

`Table S5.xlsx` has one sheet, named `Table S6`, titled "Overlap of identified SPP1+ TAM SEs with known liver SEs from the SEdb3.0 database". Its columns are `SE_chr`, `SE_start`, `SE_end`, `Gene`, `Cor`, `p_adjust`, `SEdb3.0_overlapped` and `SEdb3.0_target_gene`, one row per super-enhancer (SE) and its target gene, 133 rows sorted by gene name.

What the paper says about these values:

- Supplementary Materials: "Table S5. Overlap of identified SPP1 + TAM SEs with known liver SEs from the SEdb3.0 database".
- Methods, Section 2.12: "we subsequently integrated matched scRNA-seq data and computed Pearson correlation coefficients between SE accessibility and gene expression levels within SPP1 + TAMs. Only genes that exhibited both a coefficient >0.3 and expression levels exceeding the median across all macrophage subsets were retained."
- Methods, Section 2.14: "SE-gene edges were defined by the Pearson correlation between the chromatin accessibility of SEs and the expression level of the corresponding target genes."
- Results, Section 3.6: "we identified 133 SEs specifically active in SPP1 + TAMs" and "found that 37 out of 133 SEs (27.8%) overlapped with annotated liver SEs ( Table S5 )"; "each SE was linked to its nearest gene and was retained only if it showed positive correlation with gene expression within SPP1 + TAMs."
- Data Availability Statement: "All datasets analyzed in this study are publicly available." It lists public scATAC-seq, scRNA-seq and bulk RNA-seq accessions; the correlations themselves are given only in this table.

The words "simulated", "synthetic" and "seed" do not occur in the article; "random" occurs only for the mouse experiment ("randomly assigned to the control group or the HCC group").

## Finding

```python
import numpy as np

N_GENES = 133            # rows of Table S5, genes ABCB4 to ZNF263 in alphabetical order

rs = np.random.RandomState(123)

# Stream positions 0-1174: drawn first; no published value found for them
rs.random_sample(1175)

# Column 'Cor' (cells E3:E135): stream positions 1175-1307
cor = rs.uniform(0.3, 0.5, N_GENES)

# Column 'p_adjust' (cells F3:F135): stream positions 1308-1440
p_adjust = rs.uniform(1e-06, 0.05, N_GENES)

# Write the two columns in the table's row order
with open("table_S5_generated.csv", "w") as f:
    f.write("Cor,p_adjust\n")
    for i in range(N_GENES):
        f.write(f"{cor[i]!r},{p_adjust[i]!r}\n")
```

- **`Cor`**: uniform on [0.3, 0.5]. The Methods' retention rule is "a coefficient >0.3"; the table's values run from 0.300677 to 0.499840.
- **`p_adjust`**: uniform on [0.000001, 0.05], below the paper's significance threshold "p < 0.05". The values run from 0.000184 to 0.049111.
- **Stream positions**: one run, 1,175 to 1,440, with `Cor` drawn first for all 133 rows and `p_adjust` next.
- **Precision**: the workbook stores each generated value cut (not rounded) to 15 significant digits, which is what Excel keeps of a longer number. Cutting matches all 266 cells; rounding matches 81 of 133 `Cor` cells and 72 of 133 `p_adjust` cells.
- **No derived columns**: the other columns of the sheet (coordinates, gene names, SEdb3.0 overlap) are not reproduced by the generator (see "Not explained").
- The paper does not say that these values were simulated or generated.

Running and checking it: see "How to reproduce".

## Published vs generated values

Generated values are shown cut to the 15 significant digits the workbook keeps (trailing zero dropped).

<table>
<tr><th rowspan="2">sheet row</th><th rowspan="2">Gene</th><th colspan="2">Cor</th><th colspan="2">p_adjust</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>3</td><td>ABCB4</td><td>0.399119635061002</td><td>0.399119635061002</td><td>0.015433186218312</td><td>0.015433186218312</td></tr>
<tr><td>4</td><td>ABCB5</td><td>0.443631861916162</td><td>0.443631861916162</td><td>0.0274321305721387</td><td>0.0274321305721387</td></tr>
<tr><td>5</td><td>ABCC8</td><td>0.495433047726592</td><td>0.495433047726592</td><td>0.00734149096519611</td><td>0.00734149096519611</td></tr>
<tr><td>6</td><td>ACSM3</td><td>0.359079460032937</td><td>0.359079460032937</td><td>0.0218453210711351</td><td>0.0218453210711351</td></tr>
<tr><td>7</td><td>ADAM9</td><td>0.323503594796421</td><td>0.323503594796421</td><td>0.0130567731079001</td><td>0.0130567731079001</td></tr>
<tr><td colspan="6">rows 8–132: see <code>compare.csv</code></td></tr>
<tr><td>133</td><td>ZFX</td><td>0.439961849589595</td><td>0.439961849589595</td><td>0.00446567244046253</td><td>0.00446567244046253</td></tr>
<tr><td>134</td><td>ZNF195</td><td>0.458900863511145</td><td>0.458900863511145</td><td>0.0423040947950972</td><td>0.0423040947950972</td></tr>
<tr><td>135</td><td>ZNF263</td><td>0.490670965384496</td><td>0.490670965384496</td><td>0.0306193053513287</td><td>0.0306193053513287</td></tr>
</table>

## Figure 7 compared with Table S5

Two panels of Figure 7 show SE–gene correlations for genes in the table. Figure 7 is a raster image in the article PDF. `make_overlays.py` measures each outer edge of Figure 7E and the three "Correlation" legend lines (0.3, 0.5, 0.7; 0.41, 0.69 and 0.96 pt wide) on the PDF page, and reads each edge's width as a correlation by linear interpolation in that legend. Values from `figure_comparison.csv`:

| panel | gene (SE) | figure | Table S5 `Cor` | Table S5 `p_adjust` |
|---|---|---|---|---|
| 7C | SPP1 | R = 0.53, P < 4.56 × 10⁻⁴ (printed) | 0.316 | 0.0279 |
| 7E | HM13 (SE5) | edge width ≈ 0.35 | 0.367 | 0.0121 |
| 7E | TUBA1C (SE6) | ≈ 0.45 | 0.447 | 0.0002 |
| 7E | SPP1 (SE8) | ≈ 0.70 | 0.316 | 0.0279 |
| 7E | RALA (SE20) | ≈ 0.55 | 0.349 | 0.0461 |
| 7E | CSTB (SE9) | ≈ 0.60 | 0.444 | 0.0444 |
| 7E | RAC1 (SE12) | ≈ 0.45 | 0.494 | 0.0416 |
| 7E | RPN2 (SE13) | ≈ 0.65 | 0.409 | 0.0441 |
| 7E | HM13 (SE4) | ≈ 0.60 | 0.367 | 0.0121 |
| 7E | LHFPL2 (SE17) | ≈ 0.81 | 0.338 | 0.0065 |
| 7E | GLDN (SE25) | ≈ 0.40 | 0.393 | 0.0134 |

- **7C** plots SPP1 expression against SE signal and prints R = 0.53. The table's SPP1 row has `Cor` = 0.316, and no `Cor` value in the table exceeds 0.4998, so no row of the table matches the printed R.
- **7E** draws 10 SE–gene edges whose widths read as 0.35–0.81 on the panel's own legend; the table's `Cor` values for those genes are 0.316–0.494. The two widest edges, LHFPL2 and SPP1, have the two lowest `Cor` values of the ten; the rank correlation between edge width and table `Cor` is −0.47. HM13 is drawn on two edges of different width (0.48 and 0.83 pt) but has one row in the table. The width readings are approximate (anti-aliased lines; the edges are a lighter grey than the legend lines), but the order of widths is visible on the image.

## Figure overlays

Red: the Table S5 value (a cell `replay.py` reproduces); black: the correlation the edge's width stands for on the panel's legend scale.

![Fig. 7C: published, and with the Table S5 values drawn on top](overlays/figure_7c_overlay.png)

Fig. 7C of Gu et al. 2025 (CC BY 4.0), with the Table S5 values drawn on top.

![Fig. 7E: published, and with the Table S5 values drawn on top](overlays/figure_7e_overlay.png)

Fig. 7E of Gu et al. 2025 (CC BY 4.0), with the Table S5 values drawn on top.

## Supporting observations

`python checks.py` prints these (numbers as printed):

1. Ranges: `Cor` 0.300677–0.499840 and `p_adjust` 0.000184–0.049111, inside [0.3, 0.5] and [1e-06, 0.05].
2. `Cor` and `p_adjust` are unrelated: Spearman rho = −0.012 (p = 0.89), and 4,360 of 8,778 pairs of rows have the larger `Cor` together with the larger `p_adjust`. If every correlation was computed over the same cells, a larger r gives a smaller p, and a Benjamini–Hochberg adjustment keeps that order, so the count would be 0.
3–4. Stored precision: the 15-digit cut matches 133 of 133 cells in each column; rounding matches 81 (`Cor`) and 72 (`p_adjust`).
5. `SEdb3.0_overlapped` is `T` in 37 of 133 rows (27.8%), as the Results state; in all 37, `SEdb3.0_target_gene` equals `Gene`.
6. The genes are in alphabetical order, 133 distinct; the generated values run down the rows in that order.
7. Table S6 (Cox regression, 31 genes) has 30 genes that are in Table S5; GLMP is not.
8. Table S6 is internally consistent: the Wald p-value implied by each HR and its 95% CI is within a factor of 1.10 of the printed `p.value` for all 31 genes.
9–10. Figure 7C and 7E, as in the section above.
11. The 37 `T` flags in `SEdb3.0_overlapped` are not a threshold on any 133 consecutive draws of the seed-123 stream (offsets 0–4,799), nor `choice(133, 37, replace=False)` after 0–1,499 draws.

## Other supplementary tables

The screen that found this match read only `Table S5.xlsx`. The archive's other workbooks (Tables S1–S4, S6, S7) were screened here with `rngdetect screen` (CPU, default ordered, sorted and trend passes, every generator and seed of the main index); the outputs are under `screen/`. None of them matched a generator: 6 sequences in Table S1, 28 in Table S3, 8 in Table S4 (plus all 10 numeric columns of its two sheets, text cells converted to numbers, in `screen/table_S4_numeric_csv/`), 2 in Table S6 and 1 in Table S7; Table S2 holds gene names only. Re-screening `Table S5.xlsx` itself tested 4 sequences and found the same two seed-123 blocks and nothing in `SE_start` or `SE_end`.

## Not explained

- **Stream positions 0–1,174.** 1,175 draws come before the `Cor` column. No value in the paper's supplementary workbooks was found to use them; they may have been used for something not published, or drawn by another call (any call that consumes the same number of doubles).
- **The other columns of the sheet.** `SE_start` and `SE_end` were screened with the table and gave no match; the 37 `T` flags in `SEdb3.0_overlapped` do not come from the same stream (observation 11). Their count agrees with the Results text.
- **The sheet name.** The file is `Table S5.xlsx` and its title matches the caption of Table S5, but the sheet is named `Table S6`. The caption of Table S6 in the paper is "Univariate Cox regression results for SE-targeted genes in multi-center HCC cohorts", which is the content of `Table S6.xlsx`.
- **Figure 7.** Neither Figure 7C's R = 0.53 nor the edge widths of Figure 7E correspond to the table's `Cor` values; we did not find which numbers they were drawn from.

## Open checks

- Whether the authors' analysis code (not linked in the article) or a corrected supplement exists.
- Whether the 1,175 earlier draws produced values in an unpublished file or an earlier version of the supplement.
- An earlier version of the work (preprint, thesis) was not looked for; one could hold an earlier version of the table.

## Status

- Found with `rngdetect` version 0.6.1 (PMC Open Access supplementary-spreadsheet screen, 2026-12-13).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Opus 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | Table S5.xlsx [Ta | `np.random.seed(123)`, then `0.3 + 0.2 * np.random.random_sample(1308)` | `rng(123)`, then `0.3 + 0.2 * rand(1308, 1)` | 1175–1307 | 133 of 133 |
| F1B2 | Table S5.xlsx [Ta | `np.random.seed(123)`, then `1e-06 + 0.049999 * np.random.random_sample(1441)` | `rng(123)`, then `1e-06 + 0.049999 * rand(1441, 1)` | 1308–1440 | 133 of 133 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **MATLAB.** `rng(seed); rand` gives the same stream as NumPy's `RandomState(seed).random_sample`;
  `rng('default')` is seed 5489. `replay.m` runs in MATLAB and in GNU Octave (Octave loads the
  MT19937 state file).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this file |
| `table_S5_super_enhancers.csv` | `Table S5.xlsx` (sheet `Table S6`), all 133 rows, transcribed |
| `table_S6_cox_genes.csv` | `Table S6.xlsx`, all 31 rows, transcribed (used by `checks.py`) |
| `replay.py` | regenerates `Cor` and `p_adjust` with NumPy and compares every cell; writes `compare.csv` |
| `compare.csv` | published, generated and diff for every cell |
| `checks.py` | consistency checks that need no generator |
| `make_overlays.py` | measures Figure 7E and writes `figure_comparison.csv` and the overlays (needs the article PDF in `sources/`) |
| `figure_comparison.csv` | Figure 7C/7E values beside the table's values |
| `overlays/` | Figure 7C and 7E, published and with the table's values drawn on top |
| `screen/` | `rngdetect screen` output for the other supplementary workbooks |
| `requirements.txt` | Python packages |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.m` (MATLAB/Octave), and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
python make_overlays.py   # needs sources/10.3390--genes16070817.pdf
cd rngdetect_replay_kit && python replay.py && octave --no-gui --quiet replay.m
```

**Funding stated** (Funding). "This work was funded by the Leading Technology Program of Jiangsu Province (No. BK20222008), the Natural Science Foundation of Jiangsu Province (No. BK20220823), the National Natural Science Foundation of China (No. 62202098), the Start-up Research Fund of Southeast University (No. RF1028623140), the Zhishan Young Scholar Program of Southeast University (No. 2242023R40017), and the Open Research Fund of Southeast University and Jiangsu Province Hospital."
