# -*- coding: utf-8 -*-
"""116_fig0_mechanism_v4.py — 图形摘要 v4（CBM 投稿用）。
修正 v3 的三处越界表述（P0-2）：
  1) "TWO ACTIONABLE OUTPUTS" -> "TWO TESTABLE OUTPUTS"
  2) 筛选③ "malignant-epithelial origin" -> "cell-of-origin check (strict / relaxed)"
  3) "the only 3 of 704 genes ... epithelial and druggable" -> 区分 strict/relaxed 口径
布局复刻 v3 的 Fig0_mechanism.png。输出 figures/Fig0_mechanism_v4.png。
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyBboxPatch, Rectangle, FancyArrowPatch

NAVY = "#1B3A57"; RED = "#B03A2E"; TEAL = "#2E8B74"; TEAL_D = "#237059"
BLUE = "#1F5C99"; GREY_T = "#3C3C3C"; GREY_L = "#8A8A8A"
CREAM = "#FAF3E3"; LIGHT = "#EFF4F8"; CHIP = "#EAF1F6"
GREEN = "#1E7B5A"

fig, ax = plt.subplots(figsize=(11.0, 5.62), dpi=100)
ax.set_xlim(0, 1100); ax.set_ylim(0, 562); ax.invert_yaxis(); ax.axis("off")
fig.subplots_adjust(left=0, right=1, top=1, bottom=0)

def text(x, y, s, size=9, color=GREY_T, weight="normal", ha="left",
         style="normal", va="center", family=None):
    ax.text(x, y, s, fontsize=size, color=color, fontweight=weight, ha=ha,
            va=va, style=style, family=family or "DejaVu Sans")

def box(x, y, w, h, fc, ec="none", lw=1.0, r=3):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}",
                                facecolor=fc, edgecolor=ec, linewidth=lw))

def chip(x, y, w, h, label, size=10, fc=CHIP, ec=NAVY, tc=NAVY, weight="bold"):
    box(x, y - h/2, w, h, fc, ec=ec, lw=1.1, r=4)
    text(x + w/2, y, label, size=size, color=tc, weight=weight, ha="center")

def circled(n, x, y, color):
    ax.add_patch(Circle((x, y), 8, facecolor=color, edgecolor="none"))
    text(x, y, str(n), size=8, color="white", weight="bold", ha="center")

# ================= column headers =================
text(12, 18, "THE PROBLEMS", 10, GREY_L, weight="bold")
text(285, 18, "THE ANALYSIS — FOUR FILTERS", 10, GREY_L, weight="bold")
text(715, 18, "THE OUTPUTS", 10, GREY_L, weight="bold")

# ================= column 1: problems =================
circled(1, 18, 47, RED)
text(30, 47, "EQUIVOCAL GLANDS", 10.5, RED, weight="bold")

def gland(cx0, cy0, ring_color, lumen_color, spots=False):
    ax.add_patch(Circle((cx0, cy0), 34, facecolor=ring_color, edgecolor="none"))
    ax.add_patch(Circle((cx0, cy0), 20, facecolor=lumen_color, edgecolor="none"))
    if spots:
        rng = np.random.default_rng(7)
        for _ in range(12):
            a = rng.uniform(0, 2*np.pi); r = rng.uniform(8, 17)
            ax.add_patch(Circle((cx0 + r*np.cos(a), cy0 + r*np.sin(a)), 3.2,
                                facecolor="#7A2E24", edgecolor="none"))

gland(75, 108, TEAL, "#F2EAD8")
gland(195, 108, "#D98880", "#E8B4AD", spots=True)
text(196, 66, "?", 16, RED, weight="bold", ha="center")
text(75, 155, "Benign gland", 9, GREY_T, weight="bold", ha="center")
text(75, 167, "intact basal layer (p63\u207A)", 7.6, GREY_T, ha="center")
text(195, 155, "Equivocal focus", 9, GREY_T, weight="bold", ha="center")
text(195, 167, "ASAP \u00B7 HGPIN", 7.6, GREY_T, ha="center")
text(14, 190, "Histology plus basal-cell IHC still leaves some\nglands suspicious \u2014 a tissue measurement is needed.",
     7.8, GREY_T, style="italic")

circled(2, 18, 228, RED)
text(30, 228, "DIRECTION-BLIND TARGETS", 10.5, RED, weight="bold")
box(14, 244, 250, 100, "#F5EFE7")
rng = np.random.default_rng(3)
for _ in range(30):
    x0 = rng.uniform(28, 138); y0 = rng.uniform(256, 336)
    ax.add_patch(Circle((x0, y0), 3.0, facecolor="#C9A889", edgecolor="none"))
for _ in range(8):
    x0 = rng.uniform(150, 236); y0 = rng.uniform(308, 336)
    ax.add_patch(Circle((x0, y0), 3.0, facecolor="#C9A889", edgecolor="none"))
ax.add_patch(Circle((108, 322), 20, facecolor="none", edgecolor=RED, lw=1.6))
ax.add_patch(Circle((98, 315), 3.0, facecolor=RED, edgecolor="none"))
text(108, 366, "Bulk tissue", 9, GREY_T, weight="bold", ha="center")
text(108, 378, "mixes compartments", 7.6, GREY_T, ha="center")
box(150, 250, 122, 52, "white", ec="#BBBBBB", lw=0.8)
text(156, 262, "a falling hub may mark\nits lost compartment \u2014",
     7.4, GREY_T)
text(156, 280, "inhibiting it does\nnot correct disease", 7.4, RED)
text(14, 396, "Direction of change must be checked before druggability.",
     7.8, GREY_T, style="italic")

# ================= column 2: four filters =================
text(285, 47, "ONE PLATFORM, FOUR FILTERS", 10.5, NAVY, weight="bold")
coh = [("GSE46602 \u00B7 discovery", 66), ("GSE69223 \u00B7 matched pairs", 96),
       ("GSE55945 \u00B7 tumour vs benign", 126)]
for lab, yy in coh:
    box(285, yy - 12, 178, 24, "white", ec="#C9D6E2", lw=1.0)
    text(292, yy, lab, 8.6, NAVY)
box(500, 62, 110, 78, LIGHT)
text(555, 88, "101 arrays", 12, NAVY, weight="bold", ha="center")
text(555, 108, "64 tumours \u00B7 37 benign", 8.2, GREY_T, ha="center")
ax.add_patch(FancyArrowPatch((473, 105), (496, 100), arrowstyle="-|>",
                             mutation_scale=10, color=GREY_L, lw=1))
ax.add_patch(FancyArrowPatch((555, 142), (555, 158), arrowstyle="-|>",
                             mutation_scale=10, color=GREY_L, lw=1))
box(285, 162, 325, 22, "#DCE9F5")
text(292, 173, "704 DE genes \u00B7 76 concordant across all three cohorts",
     8.8, NAVY, weight="bold")

# network ring
rng = np.random.default_rng(11)
cxn, cyn = 360, 262
for a in np.linspace(0, 2*np.pi, 26, endpoint=False) + 0.1:
    r = rng.uniform(30, 40)
    col = RED if a > 3.6 and a < 4.9 else NAVY
    ax.add_patch(Circle((cxn + r*np.cos(a), cyn + r*np.sin(a)), 4.0,
                        facecolor=col, edgecolor="none"))
for _ in range(8):
    ax.plot([cxn + rng.uniform(-30, 30), cxn + rng.uniform(-30, 30)],
            [cyn + rng.uniform(-30, 30), cyn + rng.uniform(-30, 30)],
            color="#C5D3E0", lw=0.7, zorder=0)
text(430, 238, "STRING interactome", 10, NAVY, weight="bold")
text(430, 254, "501 nodes \u00B7 1,705 edges", 8.4, GREY_T)
text(430, 268, "20 hubs by 5 centrality metrics", 8.4, GREY_T)

# funnel bars
bars = [
    ("\u2460 up-regulated in tumour", "704", TEAL),
    ("\u2461 network-central", "20 hubs", TEAL_D),
]
yy = 302
for lab, val, col in bars:
    box(285, yy, 325, 22, col)
    text(292, yy + 11, lab, 8.8, "white", weight="bold")
    text(285 + 325 - 8, yy + 11, val, 8.8, "white", weight="bold", ha="right")
    yy += 22 + 8
box(285, yy, 325, 24, "#3C6E91")
text(292, yy + 9, "\u2462 cell-of-origin check (strict / relaxed rules)",
     8.8, "white", weight="bold")
text(292, yy + 19, "scRNA-seq \u00B7 36,424 cells \u00B7 spatial \u00B7 873 spots",
     7.4, "#DCE9F5")
yy += 24 + 8
box(285, yy, 325, 22, RED)
text(292, yy + 11, "\u2463 druggable (DGIdb)", 8.8, "white", weight="bold")
text(285 + 325 - 8, yy + 11, "3", 9.5, "white", weight="bold", ha="right")
text(285, yy + 34, "no cohort-specific fitting at any step",
     7.8, GREY_T, style="italic", ha="left")

# arrows col2 -> col3
ax.add_patch(FancyArrowPatch((640, 262), (700, 262), arrowstyle="-|>",
                             mutation_scale=14, color=GREY_L, lw=1.4))

# ================= column 3: outputs =================
text(715, 47, "TWO TESTABLE OUTPUTS", 10.5, NAVY, weight="bold")

# diagnostic panel box
box(715, 60, 370, 108, LIGHT)
text(725, 78, "DIAGNOSTIC PANEL", 10.5, GREEN, weight="bold")
text(1075, 78, "fixed weights \u00B7 no retraining", 7.6, GREY_T, ha="right")
genes = ["AMACR", "PCA3", "HOXC6", "HPN"]
gw = [(725, 62), (795, 52), (855, 62), (925, 50)]
for (gx, gwd), g in zip(gw, genes):
    chip(gx, 102, gwd, 20, g, size=9)
for gx, val, lab in [(755, "1.00", "GSE46602"), (865, "0.93", "GSE69223"),
                     (975, "1.00", "GSE55945")]:
    ax.add_patch(Circle((gx, 142), 12, facecolor="none", edgecolor=GREEN, lw=1.4))
    text(gx, 142, val, 8.2, GREEN, ha="center", weight="bold")
    text(gx, 159, lab, 7.2, GREY_T, ha="center")
text(1075, 142, "AUC", 8.4, GREY_T, ha="right", style="italic")

# druggable target axis
text(715, 196, "DRUGGABLE TARGET AXIS", 10.5, RED, weight="bold")
core = [("MYC", 760, "90 drugs"), ("EZH2", 855, "20 drugs"), ("FASN", 950, "37 drugs")]
for i, (g, gx, dv) in enumerate(core):
    if i < 2:
        ax.plot([gx + 26, core[i+1][1] - 26], [232, 232], color=RED, lw=1.6)
for g, gx, dv in core:
    ax.add_patch(Circle((gx, 232), 26, facecolor=RED, edgecolor="none"))
    text(gx, 232, g, 11, "white", weight="bold", ha="center")
    box(gx - 26, 264, 52, 15, "#F6D7D2", r=6)
    text(gx, 272, dv, 7.4, RED, ha="center")
text(715, 294, "functional testing starts here", 8, "#D68910", style="italic", weight="bold")
text(715, 312, "Relaxed rule: the only 3 of 704 genes that are up-regulated,\nnetwork-central and druggable. Strict rule: FASN alone.",
     8.2, GREY_T)

# excluded hubs
text(715, 350, "EXCLUDED \u2014 DOWN-REGULATED HUBS", 9.5, GREY_T, weight="bold")
exc = [("KDR", 755), ("PTGS2", 845), ("KIT", 930), ("ABCG2", 1015)]
for g, gx in exc:
    ax.add_patch(Circle((gx, 390), 20, facecolor="#D5D8DC", edgecolor="none"))
    text(gx, 390, g, 8, GREY_T, weight="bold", ha="center")
    ax.plot([gx - 13, gx + 13], [377, 403], color=RED, lw=2.2)
    ax.plot([gx - 13, gx + 13], [403, 377], color=RED, lw=2.2)
text(715, 424, "the four most heavily drugged hubs fall with their\ncompartment \u2014 inhibiting them cannot correct disease",
     7.8, GREY_T)

# ================= bottom bar =================
box(12, 468, 1076, 74, CREAM, r=6)
text(28, 488, "FROM FINDING TO INTERVENTION", 10.5, NAVY, weight="bold")
items = [(24, 1, "Test the panel prospectively in equivocal biopsies"),
         (368, 2, "Perturb MYC, EZH2 and FASN in organoids and xenografts"),
         (768, 3, "Confirm compartment assignment at protein level")]
for x0, n, lab in items:
    circled(n, x0 + 8, 518, NAVY)
    text(x0 + 22, 518, lab, 8.8, GREY_T)

out = "08_QC_Revision/figures/Fig0_mechanism_v4.png"
fig.savefig(out, dpi=600, facecolor="white", bbox_inches=None)
print("written:", out)
