# -*- coding: utf-8 -*-
"""124_fig_s6_stard_flow.py — STARD-style participant/sample flow diagram (Fig S6).
Retrospective multi-cohort design: discovery -> compartment annotation ->
internal validation (panel frozen) -> external diagnostic/prognostic."""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # 08_QC_Revision
OUT = os.path.join(BASE, "supplementary", "Fig_S6_stard_flow.png")

TEAL = "#1F6F6B"; TEAL_L = "#EAF4F3"; GREY = "#444444"; GREY_L = "#777777"
RED = "#B03A2E"; SAND = "#F5EFE7"

fig, ax = plt.subplots(figsize=(8.4, 10.6))
ax.set_xlim(0, 100); ax.set_ylim(0, 132); ax.axis("off")

def box(x, y, w, h, fc, ec="none", lw=0):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.6",
                                facecolor=fc, edgecolor=ec, linewidth=lw))
def text(x, y, s, size=9, color=GREY, weight="normal", ha="left", style="normal"):
    ax.text(x, y, s, fontsize=size, color=color, fontweight=weight,
            ha=ha, va="center", style=style)
def arrow(x1, y1, x2, y2):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>",
                                 mutation_scale=16, color=TEAL, lw=1.6))

CX = 46; BW = 56  # centre / box width for main pipeline

# Title
text(4, 128, "Participant and sample flow through the study", 13, GREY, "bold")
text(4, 124.4, "(retrospective, multi-cohort; no participant was selected or excluded on the basis of the index test)",
     8.2, GREY_L, style="italic")

# Stage 0
box(CX - BW/2, 114, BW, 8, "#DDECEA")
text(CX, 118, "Banked prostate tissue \u2014 public GEO series", 10, GREY, "bold", ha="center")
arrow(CX, 113.4, CX, 110.6)

# Stage 1 discovery
box(CX - BW/2, 101, BW, 9, TEAL_L, ec=TEAL, lw=1.0)
text(CX - BW/2 + 3, 107.5, "Discovery \u2014 GSE46602 (laser-microdissected)", 9.4, GREY, "bold")
text(CX - BW/2 + 3, 103.6, "50 samples: 36 tumours / 14 benign  \u2192  704 differentially expressed genes",
     8.6, GREY)
arrow(CX, 100.4, CX, 97.6)

# Stage 2 compartment (two side-by-side)
box(2, 87, 47, 10, TEAL_L, ec=TEAL, lw=1.0)
text(4, 94.5, "Compartment annotation \u2014 scRNA-seq", 9.4, GREY, "bold")
text(4, 91.5, "GSE141445: 13 tumours, 36,424 cells", 8.6, GREY)
text(4, 89.0, "after QC; luminal / basal / stromal / immune", 8.2, GREY_L)
box(51, 87, 47, 10, TEAL_L, ec=TEAL, lw=1.0)
text(53, 94.5, "Compartment annotation \u2014 spatial", 9.4, GREY, "bold")
text(53, 91.5, "GSE245388 (Visium): 873 spots over", 8.6, GREY)
text(53, 89.0, "4 unique sections; 4/5 luminal spots malignant", 8.2, GREY_L)
arrow(CX, 96.6, 25.5, 97.6)
arrow(CX, 96.6, 74.5, 97.6)
arrow(25.5, 86.4, 25.5, 84.4)
arrow(74.5, 86.4, 74.5, 84.4)
arrow(25.5, 84.4, CX, 81.5)
arrow(74.5, 84.4, CX, 81.5)

# Stage 3 internal validation
box(CX - BW/2, 71, BW, 10, TEAL_L, ec=TEAL, lw=1.0)
text(CX - BW/2 + 3, 78.5, "Internal validation \u2014 76-gene consensus set", 9.4, GREY, "bold")
text(CX - BW/2 + 3, 75.6, "GSE69223: 30 samples (15 tumour\u2013benign pairs, same patients) +", 8.6, GREY)
text(CX - BW/2 + 3, 73.0, "GSE55945: 21 samples (13 tumours / 8 benign)  \u2192  four-gene panel frozen here", 8.6, GREY)
arrow(CX, 70.4, CX, 67.6)

# Stage 4 external diagnostic
box(CX - BW/2, 56, BW, 11, SAND, ec="#B08968", lw=1.0)
text(CX - BW/2 + 3, 64.5, "External diagnostic validation \u2014 GSE70770, Cambridge", 9.4, GREY, "bold")
text(CX - BW/2 + 3, 61.5, "199 samples: 125 tumours / 74 benign (Illumina HumanHT-12, unseen platform)", 8.6, GREY)
text(CX - BW/2 + 3, 58.6, "AUC 0.943; DeLong vs AMACR/PCA3; 2\u00d72 at pre-specified threshold 0 (Table S22)", 8.6, TEAL)
arrow(CX, 55.4, CX, 52.6)

# Stage 5 external prognostic
box(CX - BW/2, 42, BW, 10, TEAL_L, ec=TEAL, lw=1.0)
text(CX - BW/2 + 3, 49.5, "External prognostic (exploratory) \u2014 GSE70770, Stockholm", 9.4, GREY, "bold")
text(CX - BW/2 + 3, 46.5, "92 tumours; 45 biochemical-recurrence events; months used as deposited", 8.6, GREY)
text(CX - BW/2 + 3, 44.0, "Cox: HR 0.83 (0.49\u20131.42), P = 0.50 \u2014 not confirmed (Table S15)", 8.6, GREY)
arrow(CX, 41.4, CX, 38.6)

# Stage 6 outputs
box(2, 27, 47, 11, "#DDECEA")
text(4, 35.5, "Diagnostic output", 9.4, GREY, "bold")
text(4, 32.6, "Fixed-weight panel (AMACR, PCA3,", 8.6, GREY)
text(4, 30.1, "HOXC6, HPN); single-sample scores;", 8.6, GREY)
text(4, 27.6, "calibration + DCA (Fig. S3/S5)", 8.6, GREY)
box(51, 27, 47, 11, "#DDECEA")
text(53, 35.5, "Therapeutic output (hypothesis)", 9.4, GREY, "bold")
text(53, 32.6, "MYC / EZH2 / FASN under the relaxed", 8.6, GREY)
text(53, 30.1, "compartment predicate (strict: FASN);", 8.6, GREY)
text(53, 27.6, "stromal arm LRRC15\u207a/ITGA11 (Fig. S1)", 8.6, GREY)
arrow(CX - 14, 38, 25.5, 38.6)
arrow(CX + 14, 38, 74.5, 38.6)

# Bottom note
box(2, 12, 96, 10, "white", ec="#BBBBBB", lw=0.8)
text(4, 19.6, "Design notes", 9.2, GREY, "bold")
text(4, 16.8, "Panel weights and threshold were fixed before external data were accessed (zero-parameter); the prognostic rule was", 8.4, GREY_L)
text(4, 14.4, "pre-specified as exploratory; pharmacogenomic analyses (GDSC2/CTRP2/GDSC1) use public cell lines, not patient samples.", 8.4, GREY_L)

fig.tight_layout()
fig.savefig(OUT, dpi=300, bbox_inches="tight", facecolor="white")
plt.close(fig)
print("S6 PNG:", OUT)
