# -*- coding: utf-8 -*-
"""117_fig_s5_v4.py — 用真实 loess 曲线重绘 Fig S5 并重建补充图 PDF。
修正 v3 的问题：v3 用 logistic 参数生成曲线却标注 loess。
数据: tables/T54_loess_curve_v4.csv (113_revision_v4.R 生成, span 0.75)。
同时修正 PDF 目录中的补充表文件名 (Supplementary_Tables.xlsx)。"""
import os, re, io
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.image import imread
import csv

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # 08_QC_Revision
SUP = os.path.join(BASE, "supplementary")
PDFF = os.path.join(SUP, "Supplementary_Figures_CBM.pdf")

# ---- 1) Fig S5 重绘 ----
pred, loess_fit, logistic_fit = [], [], []
with open(os.path.join(BASE, "tables", "T54_loess_curve_v4.csv"), encoding="utf-8") as f:
    for row in csv.DictReader(f):
        pred.append(float(row["pred"])); loess_fit.append(float(row["loess_fit"]))
        logistic_fit.append(float(row["logistic_fit"]))

fig, ax = plt.subplots(figsize=(6, 5))
ax.plot([0, 1], [0, 1], "--", color="grey", lw=1.2, label="ideal calibration")
ax.plot(pred, loess_fit, color="#1f4e79", lw=2.2,
        label="loess (span 0.75), GSE69223")
ax.plot(pred, logistic_fit, color="#B03A2E", lw=1.2, ls="-.",
        label="refitted logistic (slope 3.38)")
ax.set(xlim=(0, 1), ylim=(0, 1), xlabel="Predicted probability of tumour",
       ylabel="Observed tumour fraction (loess of class labels)",
       title="GSE69223 calibration (four-gene panel)")
ax.legend(loc="upper left", frameon=False, fontsize=9)
fig.tight_layout()
s5_png = os.path.join(SUP, "Fig_S5_loess_calibration.png")
fig.savefig(s5_png, dpi=300)
plt.close(fig)
print("S5 PNG:", s5_png)

# ---- 2) 图注（从 v4 稿件表格提取） ----
t = io.open(os.path.join(BASE, "Manuscript_CBM_v4.md"), encoding="utf-8").read()
legends = {}
for key in ["S1", "S2", "S3", "S4", "S5"]:
    m = re.search(r"\| Fig\. " + key + r" \| ([^|]+) \|", t)
    legends[key] = m.group(1).strip() if m else f"Fig. {key}"

# ---- 3) S1–S4 PNG ----
pngs = [f for f in os.listdir(SUP) if f.lower().endswith(".png")]
def find_fig(n):
    for f in pngs:
        lf = f.lower()
        if lf.startswith("fig_s" + n) or lf.startswith("figs" + n) or lf.startswith("fig_s" + n):
            return os.path.join(SUP, f)
    return None
src = {}
for k in ["S1", "S2", "S3", "S4"]:
    hit = find_fig(k[1:])
    if hit:
        src[k] = hit
        print(k, "->", os.path.basename(hit))
    else:
        print("MISSING source for", k)
src["S5"] = s5_png

# ---- 4) 重建 PDF ----
toc = [
    ("Supplementary Figures \u2014 Table of Contents", 14, True),
    ("", 10, False),
    ("Fig. S1  Single-cell quality metrics after filtering (GSE141445) \u2014 page 2", 11, False),
    ("Fig. S2  Spatial spot-level quality metrics, before and after in-tissue restriction \u2014 page 3", 11, False),
    ("Fig. S3  Calibration across the three bulk cohorts; decision-curve analysis in GSE69223 only \u2014 page 4", 11, False),
    ("Fig. S4  Cell-line expression versus inhibitor sensitivity (GDSC2/CTRP2/GDSC1) \u2014 page 5", 11, False),
    ("Fig. S5  Loess calibration curve (span 0.75, computed from observed class labels) for the four-gene panel in GSE69223 \u2014 page 6", 11, False),
    ("", 10, False),
    ("Supplementary Tables S1\u2013S21 are provided separately as an Excel workbook "
     "(Supplementary_Tables.xlsx), one worksheet per table.", 10, False),
]
with PdfPages(PDFF) as pdf:
    fig = plt.figure(figsize=(8.27, 11.69))
    y = 0.9
    for txt, size, bold in toc:
        fig.text(0.08, y, txt, fontsize=size, fontweight="bold" if bold else "normal", wrap=True, va="top")
        y -= 0.045 if size > 10 else 0.035
    pdf.savefig(fig); plt.close(fig)
    for k in ["S1", "S2", "S3", "S4", "S5"]:
        path = src.get(k)
        if not path or not os.path.exists(path):
            print("SKIP", k); continue
        img = imread(path)
        fig = plt.figure(figsize=(8.27, 11.69))
        axp = fig.add_axes([0.06, 0.16, 0.88, 0.74])
        axp.imshow(img); axp.axis("off")
        fig.text(0.06, 0.145, "Fig. " + k + "  " + legends[k], fontsize=8.2, va="top", wrap=True)
        pdf.savefig(fig, dpi=300); plt.close(fig)
print("PDF rebuilt:", PDFF, os.path.getsize(PDFF), "bytes")
