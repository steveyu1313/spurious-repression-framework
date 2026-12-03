# -*- coding: utf-8 -*-
"""126_patch_xlsx_s22.py — append Table S22 (2x2 confusion matrices) to the
supplementary workbook."""
import csv, os
import openpyxl
from openpyxl.styles import Font

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
XLSX = os.path.join(BASE, "supplementary", "Supplementary_Tables_CBM.xlsx")
T56 = os.path.join(BASE, "tables", "T56_confusion_matrix_v4.csv")

wb = openpyxl.load_workbook(XLSX)
if "Table S22" in wb.sheetnames:
    del wb["Table S22"]
ws = wb.create_sheet("Table S22")

B = Font(bold=True)
rows = list(csv.reader(open(T56, encoding="utf-8")))
hdr = rows[0]

ws.append(["2x2 confusion matrices for the fixed-weight panel at the pre-specified zero-parameter threshold (score > 0 classified as tumour; no threshold was optimised on the data)"])
ws["A1"].font = B
ws.append([])
ws.append(["Cohort"] + hdr[1:])
for c in ws[3]:
    c.font = B
for r in rows[1:]:
    vals = [r[0]] + [float(x) if x not in ("",) else "" for x in r[1:]]
    # keep cohort counts as floats fine; format sensitivity etc to 3 dp
    ws.append(vals)
for row in ws.iter_rows(min_row=4, max_row=3 + len(rows) - 1, min_col=8, max_col=12):
    for c in row:
        if isinstance(c.value, float):
            c.number_format = "0.000"
ws.append([])
ws.append(["TP, true positives; FP, false positives; FN, false negatives; TN, true negatives; PPV/NPV, positive/negative predictive values."])
ws.append(["Threshold rationale: the panel score is the mean of four within-cohort z-scores, so 0 is the data-free decision boundary; sensitivity/specificity at optimised (Youden) thresholds are not reported to avoid threshold re-tuning on validation data."])

wb.save(XLSX)
print("Table S22 appended:", XLSX, os.path.getsize(XLSX), "bytes")
