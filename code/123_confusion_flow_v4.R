#!/usr/bin/env Rscript
# =============================================================
# 123_confusion_flow_v4.R
# (1) Cambridge (GSE70770) per-sample panel scores -> T55
# (2) 2x2 confusion matrices at zero-parameter threshold (score > 0)
#     Cambridge external + GSE69223 internal -> T56
# (3) Sample-flow counts for STARD flow diagram -> T57
# Threshold rationale: the score is the mean of four within-cohort
# z-scores; 0 is the pre-specified, data-free decision boundary.
# =============================================================
suppressPackageStartupMessages({
  library(data.table); library(limma)
  library(illuminaHumanv4.db); library(AnnotationDbi)
})
root    <- "."
ext_d   <- file.path(root, "08_QC_Revision/data/external")
tab_dir <- file.path(root, "08_QC_Revision/tables")
panel4  <- c("AMACR", "PCA3", "HOXC6", "HPN")

get_field <- function(lines, key) {
  l <- grep(paste0("^", key, "\t"), lines, value = TRUE)
  if (!length(l)) return(NULL)
  gsub('^"|"$', "", strsplit(l[1], "\t")[[1]][-1])
}
con <- gzfile(file.path(ext_d, "GSE70770-GPL10558_series_matrix.txt.gz"), "rt")
lines <- readLines(con, warn = FALSE); close(con)
gsm <- get_field(lines, "!Sample_geo_accession")
ch_lines <- grep("^!Sample_characteristics_ch1\t", lines, value = TRUE)
rows <- lapply(ch_lines, function(l) gsub('^"|"$', "", strsplit(l, "\t")[[1]][-1]))
keys <- unique(unlist(lapply(rows, function(v) sub(":.*$", "", v[nzchar(v) & !is.na(v)]))))
mat <- matrix(NA_character_, nrow = length(gsm), ncol = length(keys), dimnames = list(NULL, keys))
for (ri in seq_along(rows)) for (j in seq_along(rows[[ri]])) {
  kv <- rows[[ri]][j]
  if (is.na(kv) || !nzchar(kv)) next
  k <- sub(":.*$", "", kv)
  if (k %in% keys) mat[j, k] <- sub("^[^:]*:\\s*", "", kv)
}
meta <- as.data.table(mat); meta[, gsm := gsm]
meta[, bcr := toupper(substr(`biochemical relapse (bcr)`, 1, 1))]

i1 <- grep("^!series_matrix_table_begin", lines)
i2 <- grep("^!series_matrix_table_end", lines)
expr_tab <- read.delim(text = lines[(i1 + 1):(i2 - 1)], header = TRUE,
                       row.names = 1, check.names = FALSE, quote = "\"")
expr <- as.matrix(expr_tab)
sym <- suppressMessages(AnnotationDbi::mapIds(
  illuminaHumanv4.db, keys = rownames(expr), column = "SYMBOL",
  keytype = "PROBEID", multiVals = "first"))
keep <- !is.na(sym); expr <- expr[keep, , drop = FALSE]; sym <- sym[keep]
o <- order(rowMeans(expr, na.rm = TRUE), decreasing = TRUE)
expr <- expr[o, , drop = FALSE]; sym <- sym[o]
expr <- expr[!duplicated(sym), , drop = FALSE]
rownames(expr) <- sym[!duplicated(sym)]
if (max(expr, na.rm = TRUE) > 50) expr <- log2(expr + 1)
expr <- normalizeBetweenArrays(expr, method = "quantile")

z_of <- function(gsm_vec) {
  e <- expr[, gsm_vec, drop = FALSE]
  mu <- rowMeans(e); s <- apply(e, 1, sd); s[s == 0] <- NA
  sweep(sweep(e, 1, mu), 1, s, "/")
}

# ---- Cambridge per-sample scores ----
cam <- meta[!is.na(`sample type`)]
cam[, grp := factor(`sample type` == "Tumour", levels = c(FALSE, TRUE), labels = c("benign", "tumor"))]
z_cam <- z_of(cam$gsm)
cam[, panel_score := colMeans(z_cam[panel4, , drop = FALSE])]
out <- cam[, .(gsm, grp = as.character(grp), panel_score)]
fwrite(out, file.path(tab_dir, "T55_cambridge_scores_v4.csv"))
cat("Cambridge per-sample scores:", nrow(out), "\n")

# ---- Confusion matrices ----
cm_row <- function(scores, labels, cohort, threshold = 0) {
  pred <- ifelse(scores > threshold, "tumor", "benign")
  tp <- sum(pred == "tumor" & labels == "tumor")
  fp <- sum(pred == "tumor" & labels == "benign")
  fn <- sum(pred == "benign" & labels == "tumor")
  tn <- sum(pred == "benign" & labels == "benign")
  data.table(cohort = cohort, threshold = threshold,
    TP = tp, FP = fp, FN = fn, TN = tn, n = tp + fp + fn + tn,
    sensitivity = tp / (tp + fn), specificity = tn / (tn + fp),
    accuracy = (tp + tn) / (tp + fp + fn + tn),
    PPV = ifelse((tp + fp) > 0, tp / (tp + fp), NA_real_),
    NPV = ifelse((tn + fn) > 0, tn / (tn + fn), NA_real_))
}

# internal GSE69223 scores from panel-score table
sc <- fread(file.path(tab_dir, "T33c_panel5_scores.csv"))
g69 <- sc[cohort == "GSE69223"]
cm <- rbindlist(list(
  cm_row(out$panel_score, out$grp, "GSE70770 (Cambridge, external)"),
  cm_row(g69$score, g69$y, "GSE69223 (internal, paired)")))
print(cm)
fwrite(cm, file.path(tab_dir, "T56_confusion_matrix_v4.csv"))

# ---- sample flow counts ----
flow <- data.table(
  stage = c("Discovery cohort (GSE46602, laser-microdissected)",
            "Internal validation 1 (GSE69223, paired fresh-frozen)",
            "Internal validation 2 (GSE55945, FFPE)",
            "Single-cell atlas (GSE141445)",
            "Spatial transcriptomics (GSE245388)",
            "External diagnostic (GSE70770 Cambridge)",
            "External prognostic (GSE70770 Stockholm)"),
  n_samples = c(50, 30, 21, 13, 4, 199, 92),
  detail = c("36 tumours / 14 benign; 704 DEGs",
             "15 tumour-benign pairs; 76-gene consensus; panel frozen",
             "13 tumours / 8 benign",
             "36,424 cells after QC",
             "873 spots over 4 unique sections",
             "125 tumours / 74 benign; AUC 0.943; confusion matrix Table S22",
             "45 biochemical-recurrence events; exploratory Cox"))
fwrite(flow, file.path(tab_dir, "T57_sample_flow_v4.csv"))
print(flow)
