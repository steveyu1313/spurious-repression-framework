# -*- coding: utf-8 -*-
"""125_rebuild_pdf_s6.py — rebuild Supplementary_Figures_CBM.pdf including Fig S6."""
import os, re, io
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.image import imread

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SUP = os.path.join(BASE, "supplementary")
PDFF = os.path.join(SUP, "Supplementary_Figures_CBM.pdf")

t = io.open(os.path.join(BASE, "Manuscript_CBM_v4.md"), encoding="utf-8").read()
legends = {}
for key in ["S1", "S2", "S3", "S4", "S5", "S6"]:
    m = re.search(r"\| Fig\. " + key + r" \| ([^|]+) \|", t)
    legends[key] = m.group(1).strip() if m else f"Fig. {key}"

pngs = [f for f in os.listdir(SUP) if f.lower().endswith(".png")]
def find_fig(n):
    for f in pngs:
        lf = f.lower()
        if lf.startswith("fig_s" + n) or lf.startswith("figs" + n):
            return os.path.join(SUP, f)
    return None
src = {}
for k in ["S1", "S2", "S3", "S4", "S5", "S6"]:
    hit = find_fig(k[1:])
    if hit:
        src[k] = hit
    else:
        print("MISSING", k)
for k, p in src.items():
    print(k, "->", os.path.basename(p))

pages = {k: i + 2 for i, k in enumerate(["S1", "S2", "S3", "S4", "S5", "S6"])}
toc = [("Supplementary Figures \u2014 Table of Contents", 14, True), ("", 10, False)]
for k in ["S1", "S2", "S3", "S4", "S5", "S6"]:
    toc.append((f"Fig. {k}  {legends[k]} \u2014 page {pages[k]}", 11, False))
toc += [("", 10, False),
        ("Supplementary Tables S1\u2013S22 are provided separately as an Excel workbook "
         "(Supplementary_Tables.xlsx), one worksheet per table.", 10, False)]

with PdfPages(PDFF) as pdf:
    fig = plt.figure(figsize=(8.27, 11.69))
    y = 0.9
    for txt, size, bold in toc:
        fig.text(0.08, y, txt, fontsize=size, fontweight="bold" if bold else "normal", wrap=True, va="top")
        y -= 0.05 if size > 10 else 0.035
    pdf.savefig(fig); plt.close(fig)
    for k in ["S1", "S2", "S3", "S4", "S5", "S6"]:
        path = src.get(k)
        if not path:
            continue
        img = imread(path)
        fig = plt.figure(figsize=(8.27, 11.69))
        axp = fig.add_axes([0.06, 0.16, 0.88, 0.74])
        axp.imshow(img); axp.axis("off")
        fig.text(0.06, 0.145, "Fig. " + k + "  " + legends[k], fontsize=8.2, va="top", wrap=True)
        pdf.savefig(fig, dpi=300); plt.close(fig)
print("PDF rebuilt:", PDFF, os.path.getsize(PDFF), "bytes")
