"""Regenerate the 'Cor' and 'p_adjust' columns of Table S5.xlsx (sheet 'Table S6') of
Gu et al. 2025, Genes 16:817, and compare every cell with the published workbook.

Recipe (NumPy legacy RandomState, seed 123):
    rs = np.random.RandomState(123)
    rs.random_sample(1175)               # stream positions 0-1174: not found in the paper
    Cor      = rs.uniform(0.3, 0.5, 133)     # positions 1175-1307
    p_adjust = rs.uniform(1e-06, 0.05, 133)  # positions 1308-1440

The workbook stores each value with 15 significant digits. A cell counts as reproduced only
if its stored text equals the generated value's repr() cut (not rounded) to 15 significant
digits, which is how Excel keeps a pasted longer number.

Writes compare.csv; exits non-zero if any cell differs.
"""

import csv
import sys
from decimal import ROUND_DOWN, Decimal
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "table_S5_super_enhancers.csv"

SEED = 123
SKIP = 1175          # draws before the Cor column
N_ROWS = 133


def cut15(x):
    """repr(x) cut to 15 significant digits (the precision an .xlsx cell keeps)."""
    d = Decimal(repr(float(x)))
    return d.quantize(Decimal(1).scaleb(d.adjusted() - 14), rounding=ROUND_DOWN)


def main():
    rows = list(csv.DictReader(open(DATA, encoding="utf-8")))
    assert len(rows) == N_ROWS

    rs = np.random.RandomState(SEED)
    rs.random_sample(SKIP)
    gen = {
        "Cor": rs.uniform(0.3, 0.5, N_ROWS),
        "p_adjust": rs.uniform(1e-06, 0.05, N_ROWS),
    }

    out, ok = [], {"Cor": 0, "p_adjust": 0}
    for i, r in enumerate(rows):
        rec = {"sheet_row": r["sheet_row"], "Gene": r["Gene"]}
        for col in ("Cor", "p_adjust"):
            g = float(gen[col][i])
            pub_text = r[col]
            same = Decimal(pub_text) == cut15(g)
            ok[col] += same
            d = float(pub_text) - g
            rec[f"{col}_published"] = pub_text
            rec[f"{col}_generated"] = repr(g)
            rec[f"{col}_diff"] = "0" if d == 0 else f"{d:.2e}"
        out.append(rec)

    with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(out[0]))
        w.writeheader()
        w.writerows(out)

    print("Table S5.xlsx, sheet 'Table S6' (133 super-enhancer target genes)")
    print(f"NumPy RandomState({SEED}); {SKIP} draws skipped; "
          f"Cor = uniform(0.3, 0.5), p_adjust = uniform(1e-06, 0.05)")
    print(f"Cor:      {ok['Cor']} of {N_ROWS} cells equal the generated value (15 significant digits)")
    print(f"p_adjust: {ok['p_adjust']} of {N_ROWS} cells equal the generated value (15 significant digits)")
    total = ok["Cor"] + ok["p_adjust"]
    print(f"{total} of {2 * N_ROWS} published cells reproduced exactly.")
    sys.exit(0 if total == 2 * N_ROWS else 1)


if __name__ == "__main__":
    main()
