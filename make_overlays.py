"""Compare the Table S5 'Cor' values with Figure 7C and 7E of Gu et al. 2025 (Genes 16:817).

Figure 7 is a raster image in the article PDF (page 18). Two panels show SE-gene correlations:
  7C  the SPP1 super-enhancer: a scatter plot with "R = 0.53" printed on it;
  7E  the TF-SE-gene network: each outer (grey) edge's width encodes the SE-gene correlation,
      with a legend of three line widths labelled 0.3, 0.5 and 0.7.

For 7E this script measures every grey edge's width and the three legend lines' widths on the
page itself (integrated darkness across the line divided by the line's own peak darkness), and
reads off the correlation each edge's width stands for by linear interpolation in the legend.
No value is fitted to the table. The edge order (top to bottom) and the legend positions are
read off the image and written below as named constants.

Writes figure_comparison.csv and overlays/figure_7c_overlay.png, overlays/figure_7e_overlay.png.
Needs sources/10.3390--genes16070817.pdf (the article PDF from the PMC Open Access bucket).
"""

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pymupdf  # noqa: E402

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "10.3390--genes16070817.pdf"
PAGE = 17                      # 0-based: page 18 of 25
ZOOM = 6                       # pixels per PDF point
MEASURE_ZOOM = 12              # finer render used only for the width measurement

# Panel crops in PDF points (x0, y0, x1, y1)
CROP_C = (405, 72, 556, 224)
CROP_E = (42, 372, 300, 542)

# 7E: genes at the right end of the outer edges, top to bottom, as printed in the panel
EDGE_GENES = ["HM13", "TUBA1C", "SPP1", "RALA", "CSTB", "RAC1", "RPN2", "HM13", "LHFPL2", "GLDN"]
EDGE_SES = ["SE5", "SE6", "SE8", "SE20", "SE9", "SE12", "SE13", "SE4", "SE17", "SE25"]
EDGE_X = 179.0                 # x (pt) between the SE dots (x ~149) and the gene dots (x ~209)
# Legend "Correlation" lines: their x (pt) and y (pt) centres, read off the panel
LEGEND_X = 272.5
LEGEND = [(0.3, 448.3), (0.5, 455.8), (0.7, 464.2)]

# 7C: the R printed on the panel
FIG7C_R = 0.53


def render(page, rect, zoom):
    pix = page.get_pixmap(matrix=pymupdf.Matrix(zoom, zoom), clip=pymupdf.Rect(*rect))
    return np.frombuffer(pix.samples, np.uint8).reshape(pix.height, pix.width, pix.n)[:, :, :3].copy()


def line_width(grey, x0, y0, xpt, ypt, half=2.5, span=3.0):
    """Width in pt of a horizontal line at (xpt, ypt): darkness summed across the line,
    divided by the line's peak darkness, median over a few columns."""
    z = MEASURE_ZOOM
    cols = [int(round((xpt - x0 + dx) * z)) for dx in np.linspace(-span / 2, span / 2, 9)]
    r0, r1 = int((ypt - y0 - half) * z), int((ypt - y0 + half) * z)
    seg = 255.0 - grey[r0:r1, cols]
    return float(np.median(seg.sum(0) / seg.max(0)) / z)


def edge_centres(grey, x0, y0, xpt):
    """y (pt) of each grey run crossing column xpt, top to bottom."""
    z = MEASURE_ZOOM
    col = grey[:, int(round((xpt - x0) * z))] < 215
    ys, i = [], 0
    while i < len(col):
        if col[i]:
            j = i
            while j < len(col) and col[j]:
                j += 1
            ys.append(y0 + (i + j - 1) / 2 / z)
            i = j
        else:
            i += 1
    return ys


def main():
    table = {}
    for r in csv.DictReader(open(HERE / "table_S5_super_enhancers.csv", encoding="utf-8")):
        table[r["Gene"]] = (float(r["Cor"]), float(r["p_adjust"]))
    reproduced = set()
    for r in csv.DictReader(open(HERE / "compare.csv", encoding="utf-8")):
        if r["Cor_diff"] != "" and abs(float(r["Cor_diff"])) < 1e-14:
            reproduced.add(r["Gene"])

    doc = pymupdf.open(PDF)
    page = doc[PAGE]

    # --- 7E: measure edges and legend -----------------------------------------------------
    x0, y0 = 42.0, 370.0
    rgb = render(page, (x0, y0, 300, 560), MEASURE_ZOOM).astype(float)
    grey = rgb.mean(2)
    ys = edge_centres(grey, x0, y0, EDGE_X)
    assert len(ys) == len(EDGE_GENES), ys
    leg_w = [line_width(grey, x0, y0, LEGEND_X, y) for _, y in LEGEND]
    leg_r = [r for r, _ in LEGEND]
    slope, icpt = np.polyfit(leg_r, leg_w, 1)          # width = icpt + slope * r (three legend lines)
    rows = []
    for gene, se, y in zip(EDGE_GENES, EDGE_SES, ys):
        w = line_width(grey, x0, y0, EDGE_X, y)
        r_fig = (w - icpt) / slope
        cor, padj = table[gene]
        rows.append({"panel": "7E", "SE": se, "Gene": gene, "edge_y_pt": f"{y:.1f}",
                     "edge_width_pt": f"{w:.2f}", "figure_correlation": f"{r_fig:.2f}",
                     "table_Cor": f"{cor:.3f}", "table_p_adjust": f"{padj:.4f}",
                     "table_cell_reproduced": int(gene in reproduced)})
    cor, padj = table["SPP1"]
    rows.append({"panel": "7C", "SE": "", "Gene": "SPP1", "edge_y_pt": "", "edge_width_pt": "",
                 "figure_correlation": f"{FIG7C_R:.2f}", "table_Cor": f"{cor:.3f}",
                 "table_p_adjust": f"{padj:.4f}", "table_cell_reproduced": int("SPP1" in reproduced)})
    with open(HERE / "figure_comparison.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    legend_line = ", ".join(f"{r} -> {wd:.2f} pt" for r, wd in zip(leg_r, leg_w))
    print(f"7E legend widths: {legend_line}")

    (HERE / "overlays").mkdir(exist_ok=True)

    # --- 7E overlay -------------------------------------------------------------------------
    img = render(page, CROP_E, ZOOM)
    fig, axs = plt.subplots(1, 2, figsize=(2 * img.shape[1] / 150, img.shape[0] / 150 + 0.9), dpi=150)
    for ax in axs:
        ax.imshow(img)
        ax.set_axis_off()
    axs[0].set_title("Fig. 7E as published", fontsize=11)
    ax = axs[1]
    for row in rows[:-1]:
        y = (float(row["edge_y_pt"]) - CROP_E[1]) * ZOOM
        xm = (EDGE_X - CROP_E[0]) * ZOOM
        col = "red" if row["table_cell_reproduced"] else "blue"
        ax.text(xm - 70, y + 9, f"table Cor {row['table_Cor']}", color=col, fontsize=7.5,
                ha="center", va="top", fontweight="bold")
        ax.text(xm + 110, y + 9, f"width ~ {row['figure_correlation']}", color="black", fontsize=7.5,
                ha="center", va="top")
    ax.plot([], [], "s", color="red", label="Table S5 Cor (cell reproduced by the generator)")
    ax.plot([], [], "s", color="black", label="correlation the edge width stands for (legend scale)")
    ax.legend(loc="lower left", fontsize=7, frameon=True)
    fr = [float(r["figure_correlation"]) for r in rows[:-1]]
    tc = [float(r["table_Cor"]) for r in rows[:-1]]
    ax.set_title(f"Fig. 7E: {len(rows) - 1} edges; widths read {min(fr):.2f}-{max(fr):.2f} on the legend scale, "
                 f"Table S5 Cor {min(tc):.3f}-{max(tc):.3f}", fontsize=10)
    fig.tight_layout()
    fig.savefig(HERE / "overlays" / "figure_7e_overlay.png")
    plt.close(fig)

    # --- 7C overlay -------------------------------------------------------------------------
    img = render(page, CROP_C, ZOOM)
    fig, axs = plt.subplots(1, 2, figsize=(2 * img.shape[1] / 150, img.shape[0] / 150 + 0.9), dpi=150)
    for ax in axs:
        ax.imshow(img)
        ax.set_axis_off()
    axs[0].set_title("Fig. 7C as published", fontsize=11)
    ax = axs[1]
    ax.text(0.97 * img.shape[1], 0.62 * img.shape[0],
            f"Table S5, SPP1 row\nCor = {cor:.3f}\np_adjust = {padj:.4f}",
            color="red", fontsize=10, ha="right", va="top", fontweight="bold",
            bbox=dict(facecolor="white", edgecolor="red", alpha=0.9))
    ax.set_title(f"Fig. 7C: R = {FIG7C_R} printed; Table S5 SPP1 Cor = {cor:.3f}", fontsize=10)
    fig.tight_layout()
    fig.savefig(HERE / "overlays" / "figure_7c_overlay.png")
    plt.close(fig)
    print("wrote figure_comparison.csv, overlays/figure_7c_overlay.png, overlays/figure_7e_overlay.png")


if __name__ == "__main__":
    main()
