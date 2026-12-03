#!/usr/bin/env Rscript
# =============================================================
# 113_revision_v4.R — CBM v4 修正重跑
#   A) 发现队列 BCR Cox：改用正确四基因诊断面板 AMACR/PCA3/HOXC6/HPN
#      （旧 T34 的 PANEL_4gene 是 AMACR/PCA3/KRT15/TP63，作废）
#   B) 斯德哥尔摩 Cox：事件时间不再 ×12，统一用原始 months
#   C) GSE69223 真 loess 校准曲线（供 Fig S5），含再拟合 logistic 对照
# 输出: tables/T52_BCR_cox_v4.csv, T53_external_cox_v4.csv,
#       T54_loess_curve_v4.csv
# =============================================================
suppressPackageStartupMessages({
  library(data.table); library(limma); library(survival); library(pROC)
  library(hgu133plus2.db); library(AnnotationDbi)
  library(illuminaHumanv4.db)
})

root    <- "."   # run from project root; avoids non-ASCII path literals
tab_dir <- file.path(root, "08_QC_Revision/tables")
data_d  <- file.path(root, "08_QC_Revision/data")
panel4  <- c("AMACR", "PCA3", "HOXC6", "HPN")

get_field <- function(lines, key) {
  l <- grep(paste0("^", key, "\t"), lines, value = TRUE)
  if (!length(l)) return(NULL)
  gsub('^"|"$', "", strsplit(l[1], "\t")[[1]][-1])
}
to_symbol <- function(expr) {
  sym <- suppressMessages(AnnotationDbi::mapIds(
    hgu133plus2.db, keys = rownames(expr), column = "SYMBOL",
    keytype = "PROBEID", multiVals = "first"))
  keep <- !is.na(sym)
  expr <- expr[keep, , drop = FALSE]; sym <- sym[keep]
  o <- order(rowMeans(expr, na.rm = TRUE), decreasing = TRUE)
  expr <- expr[o, , drop = FALSE]; sym <- sym[o]
  expr <- expr[!duplicated(sym), , drop = FALSE]
  rownames(expr) <- sym[!duplicated(sym)]
  expr
}

# ---------------- A: 发现队列 Cox（正确面板） ----------------
con <- gzfile(file.path(root, "02_Bulk_RNAseq/data/GSE46602_series_matrix.txt.gz"), "rt")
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
md <- as.data.table(mat); md[, gsm := gsm]
tn <- grep("tumor|tissue", keys, value = TRUE, ignore.case = TRUE)
md[, group := ifelse(grepl("tumor", get(tn[1]), ignore.case = TRUE), "tumor", "benign")]

i1 <- grep("^!series_matrix_table_begin", lines); i2 <- grep("^!series_matrix_table_end", lines)
expr_tab <- read.delim(text = lines[(i1 + 1):(i2 - 1)], header = TRUE,
                       row.names = 1, check.names = FALSE, quote = "\"")
e <- to_symbol(as.matrix(expr_tab))
e <- e[, md$gsm, drop = FALSE]
if (max(e, na.rm = TRUE) > 50) e <- log2(e + 1)
e <- normalizeBetweenArrays(e, method = "quantile")
z <- t(scale(t(e[panel4, , drop = FALSE])))
score <- colMeans(z)

t35 <- fread(file.path(tab_dir, "T35_BCR_patient_level.csv"))
t33 <- fread(file.path(tab_dir, "T33c_panel5_scores.csv"))
chk <- merge(t33[cohort == "GSE46602", .(gsm, score_ref = score)],
             data.table(gsm = colnames(z), score_new = as.numeric(score)), by = "gsm")
cat("panel score vs T33c max abs diff:", max(abs(chk$score_ref - chk$score_new)), "\n")

surv <- merge(t35[, .(gsm, bcr, bcr_time)],
              data.table(gsm = colnames(z), panel_score = as.numeric(score)), by = "gsm")
surv[, event_i := as.integer(bcr == "YES")]
cat("discovery Cox: n =", nrow(surv), ", events =", sum(surv$event_i), "\n")

cox_rows <- list()
fit <- coxph(Surv(bcr_time, event_i) ~ panel_score, data = surv)
s <- summary(fit)
cox_rows[[length(cox_rows) + 1]] <- data.table(
  gene = "PANEL_v4 (AMACR+PCA3+HOXC6+HPN)", HR = s$conf.int[1],
  lo = s$conf.int[3], hi = s$conf.int[4], p = s$coefficients[5])
for (g in panel4) {
  surv[, x := as.numeric(z[g, surv$gsm])]
  f <- coxph(Surv(bcr_time, event_i) ~ x, data = surv)
  ss <- summary(f)
  cox_rows[[length(cox_rows) + 1]] <- data.table(
    gene = g, HR = ss$conf.int[1], lo = ss$conf.int[3], hi = ss$conf.int[4],
    p = ss$coefficients[5])
}
cox_v4 <- rbindlist(cox_rows)
print(cox_v4)
fwrite(cox_v4, file.path(tab_dir, "T52_BCR_cox_v4.csv"))

# ---------------- B: 斯德哥尔摩 Cox（原始 months） ----------------
ext_d <- file.path(data_d, "external")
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
setnames(meta, "biochemical relapse (bcr)", "bcr")
meta[, bcr := toupper(substr(bcr, 1, 1))]
i1 <- grep("^!series_matrix_table_begin", lines); i2 <- grep("^!series_matrix_table_end", lines)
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

sth <- meta[is.na(`sample type`) & bcr %in% c("Y", "N")]
sth[, is_event := bcr == "Y"]
sth[, t_event := suppressWarnings(as.numeric(`time to bcr (months)`))]
sth[, t_cens  := suppressWarnings(as.numeric(`total follow up (months)`))]
# v4 修正: GEO 字段即 months，事件与删失同量纲，直接使用，不再 ×12
sth[, time_months := fcase(is_event, t_event, default = t_cens)]
sth[, event_i := as.integer(is_event)]
sth <- sth[!is.na(time_months) & time_months > 0]
cat("Stockholm (raw months): n =", nrow(sth), ", events =", sum(sth$event_i),
    "| time range", sprintf("%.1f-%.1f months", min(sth$time_months), max(sth$time_months)), "\n")

zs <- t(scale(t(expr[panel4, sth$gsm, drop = FALSE])))
sth[, panel_score := as.numeric(colMeans(zs))]
sth[, psa_c := pmin(as.numeric(`psa at diag`), 200)]
sth[, psa_c := ifelse(is.na(psa_c), median(psa_c, na.rm = TRUE), psa_c)]
sth[, gleason_n := suppressWarnings(as.numeric(sub("=.*$", "", `tumour gleason`)))]

sc_rows <- list()
fit1 <- coxph(Surv(time_months, event_i) ~ panel_score, data = sth)
s1 <- summary(fit1)
sc_rows[[1]] <- data.table(cohort = "GSE70770 (Stockholm, raw months)", model = "panel (univariable)",
  n = nrow(sth), events = sum(sth$event_i), HR = s1$conf.int[1],
  lo = s1$conf.int[3], hi = s1$conf.int[4], p = signif(s1$coefficients[5], 3))
fit2 <- coxph(Surv(time_months, event_i) ~ panel_score + psa_c + gleason_n, data = sth)
s2 <- summary(fit2)
sc_rows[[2]] <- data.table(cohort = "GSE70770 (Stockholm, raw months)", model = "panel + PSA + Gleason",
  n = nrow(sth), events = sum(sth$event_i), HR = s2$conf.int["panel_score", 1],
  lo = s2$conf.int["panel_score", 3], hi = s2$conf.int["panel_score", 4],
  p = signif(s2$coefficients["panel_score", 5], 3))
fit3 <- coxph(Surv(time_months, event_i) ~ psa_c + gleason_n, data = sth)
s3 <- summary(fit3)
sc_rows[[3]] <- data.table(cohort = "GSE70770 (Stockholm, raw months)", model = "clinical only (PSA + Gleason)",
  n = nrow(sth), events = sum(sth$event_i), HR = NA_real_, lo = NA_real_, hi = NA_real_,
  p = signif(summary(fit3)$logtest["pvalue"], 3))
lr <- anova(fit3, fit2)
sc_rows[[4]] <- data.table(cohort = "GSE70770 (Stockholm, raw months)",
  model = "panel added to PSA + Gleason (LRT)", n = nrow(sth), events = sum(sth$event_i),
  HR = NA_real_, lo = NA_real_, hi = NA_real_, p = signif(lr$`Pr(>|Chi|)`[2], 3))
cox_sth <- rbindlist(sc_rows)
print(cox_sth)
fwrite(cox_sth, file.path(tab_dir, "T53_external_cox_v4.csv"))

# ---------------- C: GSE69223 真 loess 校准曲线 ----------------
g69 <- t33[cohort == "GSE69223"]
g69[, y_bin := as.integer(y == "tumor")]
gfit <- glm(y_bin ~ score, family = binomial, data = g69)
g69[, pred := as.numeric(predict(gfit, type = "response"))]
cat("refitted logistic: slope =", sprintf("%.3f", coef(gfit)[2]),
    "intercept =", sprintf("%.3f", coef(gfit)[1]), "\n")
lo <- loess(y_bin ~ pred, data = g69, span = 0.75)
grid <- data.table(pred = seq(min(g69$pred), max(g69$pred), length.out = 200))
grid[, loess_fit := as.numeric(predict(lo, newdata = grid))]
grid[, logistic_fit := 1 / (1 + exp(-(coef(gfit)[1] + coef(gfit)[2] *
  qlogis(pmin(pmax(grid$pred, 1e-6), 1 - 1e-6)))))]
fwrite(grid, file.path(tab_dir, "T54_loess_curve_v4.csv"))
fwrite(g69[, .(gsm, y, score, pred, y_bin)], file.path(tab_dir, "T54b_gse69223_calib_points_v4.csv"))
cat("loess points: n =", nrow(g69), "span 0.75; curve saved\n")
cat("\nDONE 113_revision_v4.R\n")
