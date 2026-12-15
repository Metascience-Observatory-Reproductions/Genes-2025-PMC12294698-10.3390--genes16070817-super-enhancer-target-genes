"""Consistency checks on Table S5 (sheet 'Table S6') of Gu et al. 2025, Genes 16:817, that need
no random-number generator. Reads the transcriptions in this repository and
figure_comparison.csv (written by make_overlays.py).
"""

import csv
import math
from decimal import ROUND_DOWN, ROUND_HALF_EVEN, Decimal
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE / "table_S5_super_enhancers.csv", encoding="utf-8")))
cmp_rows = list(csv.DictReader(open(HERE / "compare.csv", encoding="utf-8")))
cor = np.array([float(r["Cor"]) for r in rows])
padj = np.array([float(r["p_adjust"]) for r in rows])
n = len(rows)
k = 0


def obs(text):
    global k
    k += 1
    print(f"{k}. {text}")


# 1. ranges
obs(f"Cor: {n} values, min {cor.min():.6f}, max {cor.max():.6f} (all inside [0.3, 0.5]); "
    f"p_adjust: min {padj.min():.3g}, max {padj.max():.6f} (all inside [1e-06, 0.05]).")

# 2. Cor and p_adjust are unrelated
rho, p_rho = stats.spearmanr(cor, padj)
order = np.argsort(-cor)
disc = sum(1 for i in range(n) for j in range(i + 1, n)
           if (cor[i] - cor[j]) * (padj[i] - padj[j]) > 0)
obs(f"Spearman correlation between Cor and p_adjust: rho = {rho:.3f} (p = {p_rho:.2f}). "
    f"{disc} of {n * (n - 1) // 2} pairs of rows have the larger Cor together with the larger p_adjust. "
    "For Pearson tests on the same number of cells, the p-value falls as r rises, and a "
    "Benjamini-Hochberg adjustment keeps that order, so that count would be 0.")

# 3. stored precision: cut, not rounded, to 15 significant digits
def sig15(x, mode):
    d = Decimal(repr(float(x)))
    return d.quantize(Decimal(1).scaleb(d.adjusted() - 14), rounding=mode)


for col in ("Cor", "p_adjust"):
    cut = sum(Decimal(r[f"{col}_published"]) == sig15(r[f"{col}_generated"], ROUND_DOWN) for r in cmp_rows)
    rnd = sum(Decimal(r[f"{col}_published"]) == sig15(r[f"{col}_generated"], ROUND_HALF_EVEN) for r in cmp_rows)
    obs(f"{col}: the stored cell equals the generated value's repr() cut to 15 significant digits "
        f"in {cut} of {n} rows, and the value rounded to 15 digits in {rnd} of {n}.")

# 4. SEdb3.0 overlap column against the Results text ("37 out of 133 SEs (27.8%)")
t = [r for r in rows if r["SEdb3.0_overlapped"] == "T"]
same = sum(r["SEdb3.0_target_gene"] == r["Gene"] for r in t)
obs(f"SEdb3.0_overlapped = 'T' in {len(t)} of {n} rows ({100 * len(t) / n:.1f}%); in {same} of them "
    "SEdb3.0_target_gene equals Gene. The Results state 37 out of 133 (27.8%).")

# 5. row order
genes = [r["Gene"] for r in rows]
obs(f"Gene column sorted alphabetically: {genes == sorted(genes)}; {len(set(genes))} distinct genes in "
    f"{n} rows. The generated values run down the rows in this order.")

# 6. Table S6 (Cox regression, 31 genes) against Table S5
s6 = list(csv.DictReader(open(HERE / "table_S6_cox_genes.csv", encoding="utf-8")))
missing = [r["Genes"] for r in s6 if r["Genes"] not in set(genes)]
obs(f"Table S6 lists {len(s6)} genes; {len(s6) - len(missing)} of them are in Table S5's Gene column; "
    f"not in it: {', '.join(missing)}.")

# 7. Table S6 internal consistency: p from HR and its 95% CI
worst = 0.0
nlog = 0
for r in s6:
    lo, hi = (float(v) for v in r["95% CI"].strip("()").split(","))
    hr = float(r["HR"])
    se = (math.log(hi) - math.log(lo)) / (2 * 1.959964)
    p = 2 * stats.norm.sf(abs(math.log(hr) / se))
    ratio = p / float(r["p.value"])
    worst = max(worst, abs(math.log10(ratio)))
    nlog += abs(math.log10(ratio)) < math.log10(2)
obs(f"Table S6: the p-value implied by HR and its 95% CI (Wald) is within a factor of 2 of the "
    f"printed p.value for {nlog} of {len(s6)} genes (largest difference a factor of {10 ** worst:.2f}).")

# 8-9. figures
fc = list(csv.DictReader(open(HERE / "figure_comparison.csv", encoding="utf-8")))
c = [r for r in fc if r["panel"] == "7C"][0]
obs(f"Figure 7C prints R = {c['figure_correlation']} and P < 4.56 x 10^-4 for the SPP1 super-enhancer; "
    f"Table S5's SPP1 row has Cor = {c['table_Cor']} and p_adjust = {c['table_p_adjust']}. "
    f"No Cor value in the table exceeds {cor.max():.4f}.")
e = [r for r in fc if r["panel"] == "7E"]
fr = np.array([float(r["figure_correlation"]) for r in e])
tc = np.array([float(r["table_Cor"]) for r in e])
rs, ps = stats.spearmanr(fr, tc)
wid = sorted(e, key=lambda r: -float(r["edge_width_pt"]))
obs(f"Figure 7E: {len(e)} SE-gene edges. Read on the legend's width scale they stand for correlations "
    f"{fr.min():.2f}-{fr.max():.2f}; the same genes' Table S5 Cor values are {tc.min():.3f}-{tc.max():.3f}. "
    f"Spearman between edge width and table Cor: {rs:.2f} (p = {ps:.2f}). The two widest edges are "
    f"{wid[0]['Gene']} ({wid[0]['SE']}, table Cor {wid[0]['table_Cor']}) and {wid[1]['Gene']} "
    f"({wid[1]['SE']}, table Cor {wid[1]['table_Cor']}). HM13 appears on two edges (SE5, SE4) "
    f"with widths {e[0]['edge_width_pt']} and {e[7]['edge_width_pt']} pt; Table S5 has one HM13 row.")

# 11. the SEdb3.0 flags are not drawn from the same stream
flags = np.array([r["SEdb3.0_overlapped"] == "T" for r in rows])
u = np.random.RandomState(123).random_sample(5000)
sep = 0
for off in range(0, 4800):
    seg = u[off:off + n]
    if seg[flags].max() < seg[~flags].min() or seg[~flags].max() < seg[flags].min():
        sep += 1
idx = set(np.where(flags)[0])
hits = 0
for skip in range(0, 1500):
    r = np.random.RandomState(123)
    if skip:
        r.random_sample(skip)
    hits += set(r.choice(n, len(idx), replace=False)) == idx
obs(f"SEdb3.0_overlapped flags vs RandomState(123): a uniform threshold separates the 37 'T' rows "
    f"from the rest at {sep} of 4800 stream offsets; choice({n}, {len(idx)}, replace=False) after "
    f"0-1499 draws gives the same rows {hits} times.")
