#!/usr/bin/env Rscript
# ============================================================
# 04_jader_replication.R — JADER(日本PMDA)独立复现层
# 输入: JADER_DIR/{demo,drug,reac}*.utf8.csv (需先 iconv -c -f CP932 -t UTF-8 转码)
# 输出: OUT_DIR/04_jader/{jader_drug_pt_signals,jader_tto,faers_vs_jader_comparison}.csv
#       + 04_summary.md (FAERS vs JADER 一致性)
# 说明: 日文表头在读入后立即映射为ASCII字段名，避免Windows/R data.table
#       对非ASCII列名的native-encoding解析错误；日文PT/药名匹配规则不变。
# ============================================================
suppressWarnings(suppressMessages(library(data.table)))
source("R/00_config.R")
source("R/00_signal_stats.R")   # standard BCPNN E(IC)/V(IC)/IC025 shared with 02

# ---- 日文匹配函数（\u转义防源码locale问题）----
jader_drug_match <- function(gen, brd) {
  gen <- trimws(as.character(gen)); brd <- trimws(as.character(brd))
  out <- rep(NA_character_, length(gen))
  simple <- JADER_DRUG_DICT[dkey %in% c("EV","TV","BV","SG","TDM1","MIRV")]
  for (i in seq_len(nrow(simple))) {
    w <- is.na(out) & grepl(simple$jp_generic[i], gen, fixed = TRUE)
    if (nzchar(simple$jp_brand[i]))
      w <- w | (is.na(out) & grepl(simple$jp_brand[i], brd, fixed = TRUE))
    out[w] <- simple$dkey[i]
  }
  w <- is.na(out) & grepl("\u30c8\u30e9\u30b9\u30c4\u30ba\u30de\u30d6", gen, fixed = TRUE) &
                      grepl("\u30c7\u30eb\u30af\u30b9\u30c6\u30ab\u30f3", gen, fixed = TRUE)
  out[w] <- "TDXD"
  w <- is.na(out) & grepl("\u30c0\u30c8\u30dd\u30bf\u30de\u30d6", gen, fixed = TRUE) &
                      grepl("\u30c7\u30eb\u30af\u30b9\u30c6\u30ab\u30f3", gen, fixed = TRUE)
  out[w] <- "DATODXD"
  out
}
jp_pt_map <- function(x) {
  x <- trimws(as.character(x))
  ux <- unique(x)
  res <- rep(NA_character_, length(ux))
  ord <- order(-nchar(JADER_PT_DICT$jp_pattern))
  for (i in ord) {
    if (JADER_PT_DICT$match_type[i] == "exact") {
      w <- is.na(res) & ux == JADER_PT_DICT$jp_pattern[i]
    } else {
      w <- is.na(res) & grepl(JADER_PT_DICT$jp_pattern[i], ux, fixed = TRUE)
    }
    res[w] <- JADER_PT_DICT$pt_key[i]
  }
  res[match(x, ux)]
}

DIR_04 <- file.path(OUT_DIR, "04_jader")
dir.create(DIR_04, recursive = TRUE, showWarnings = FALSE)

# ---- 日文列名与ASCII别名 ----
C_ID    <- "\u8b58\u5225\u756a\u53f7"
C_VER   <- "\u5831\u544a\u56de\u6570"
C_ROLE  <- "\u533b\u85ac\u54c1\u306e\u95a2\u4e0e"
C_GEN   <- "\u533b\u85ac\u54c1\uff08\u4e00\u822c\u540d\uff09"
C_BRD   <- "\u533b\u85ac\u54c1\uff08\u8ca9\u58f2\u540d\uff09"
C_SEQ   <- "\u533b\u85ac\u54c1\u9023\u756a"
C_PT    <- "\u6709\u5bb3\u4e8b\u8c61"
C_PSEQ  <- "\u6709\u5bb3\u4e8b\u8c61\u9023\u756a"
C_ONSET <- "\u6709\u5bb3\u4e8b\u8c61\u306e\u767a\u73fe\u65e5"
C_START <- "\u6295\u4e0e\u958b\u59cb\u65e5"
C_QTR   <- "\u5831\u544a\u5e74\u5ea6\u30fb\u56db\u534a\u671f"
JP_COLS <- c(C_ID,C_VER,C_QTR,C_ROLE,C_GEN,C_BRD,C_SEQ,C_PT,C_PSEQ,C_ONSET,C_START)
ASCII_COLS <- c("pid","ver","qtr_raw","role","generic","brand","drug_seq","pt","pt_seq","onset","start")

jp_qtr <- function(s) {
  s <- trimws(as.character(s))
  y <- suppressWarnings(as.integer(gsub("[^0-9]", "", s)))
  qs <- gsub("[0-9\u30fb\u7b2c]", "", s)
  q <- match(qs, c("\u4e00", "\u4e8c", "\u4e09", "\u56db"))
  ifelse(is.na(y) | is.na(q), NA_character_, sprintf("%dQ%d", y, q))
}
parse_jp_date <- function(x) {
  x <- trimws(as.character(x)); x <- substr(x, 1, 8)
  out <- rep(as.Date(NA), length(x)); ok <- nchar(x) == 8L & !is.na(x)
  if (any(ok)) out[ok] <- suppressWarnings(as.Date(x[ok], format = "%Y%m%d"))
  out
}
find_jader <- function(prefix) {
  f <- sort(list.files(JADER_DIR, pattern = paste0("^", prefix, "[0-9]*\\.utf8\\.csv$"), full.names = TRUE))
  if (!length(f)) stop(sprintf("未找到 %s*.utf8.csv。请先转码: iconv -c -f CP932 -t UTF-8 %s202611.csv > %s202611.utf8.csv", prefix, prefix, prefix))
  f[1]
}
read_jader <- function(prefix, cols) {
  p <- find_jader(prefix)
  hdr <- names(fread(p, nrows = 0, encoding = "UTF-8", showProgress = FALSE))
  missing_cols <- setdiff(cols, hdr)
  if (length(missing_cols)) {
    stop("JADER 缺少必需列: ", paste(missing_cols, collapse = " | "))
  }
  use <- intersect(cols, hdr)
  x <- fread(p, select = use, encoding = "UTF-8", colClasses = "character", showProgress = FALSE)
  old <- names(x)
  new <- ASCII_COLS[match(old, JP_COLS)]
  if (anyNA(new)) stop("未映射的JADER列: ", paste(old[is.na(new)], collapse=", "))
  setnames(x, new)
  x
}

# ---- 1. 读取 + 去重(每識別番号仅保留一行最大報告回数) ----
cat("[jader] 读取 demo ...\n")
demo <- read_jader("demo", c(C_ID, C_VER, C_QTR))
demo[, ver_n := suppressWarnings(as.integer(ver))]
latest <- demo[, .(max_ver = max(ver_n, na.rm = TRUE)), by = pid]
demo_latest <- demo[order(pid, -ver_n)][, .SD[1], by = pid]
demo_latest[, qtr_report := jp_qtr(qtr_raw)]
n_all <- nrow(demo_latest); n_na <- sum(is.na(demo_latest$qtr_report))

cat("[jader] 读取 reac 并确定事件起始季度 ...\n")
reac <- read_jader("reac", c(C_ID, C_VER, C_PSEQ, C_PT, C_ONSET))
reac <- reac[as.integer(ver) == latest$max_ver[match(pid, latest$pid)]]
reac[, onset_d := parse_jp_date(onset)]
onset_q <- reac[!is.na(onset_d), .(qtr_onset = faers_quarter(min(onset_d))), by = pid]
demo_latest[onset_q, qtr_onset := i.qtr_onset, on = .(pid)]
demo_latest[, qtr_window := fifelse(!is.na(qtr_onset), qtr_onset, qtr_report)]
demo_latest[, window_source := fifelse(!is.na(qtr_onset), "event_onset",
                                      fifelse(!is.na(qtr_report), "report_quarter", "missing"))]
win_ids <- demo_latest[!is.na(qtr_window) & qtr_window >= START_QUARTER, pid]
N <- length(win_ids)
n_event_onset <- sum(demo_latest$pid %in% win_ids & demo_latest$window_source == "event_onset")
n_report_fallback <- sum(demo_latest$pid %in% win_ids & demo_latest$window_source == "report_quarter")
cat(sprintf("[jader] 去重后 %d 例; 主分析窗 %s 起: N=%d（事件起始 %d, 报告季度回退 %d, 窗外/无季度 %d）\n",
            n_all, START_QUARTER, N, n_event_onset, n_report_fallback, n_all - N))

cat("[jader] 读取 drug (530MB, 稍慢) ...\n")
drug <- read_jader("drug", c(C_ID, C_VER, C_SEQ, C_ROLE, C_GEN, C_BRD, C_START))
drug <- drug[pid %in% win_ids]
drug <- drug[as.integer(ver) == latest$max_ver[match(pid, latest$pid)]]
drug[, drug_key := jader_drug_match(generic, brand)]
drug_sel <- drug[!is.na(drug_key) & role %in% JADER_ROLE_PRIMARY,
                 .(primaryid = pid, drug_seq = as.character(drug_seq), drug_key, start_dt = start)]
drug_sel_ps_ss <- drug[!is.na(drug_key) & role %in% c(JADER_ROLE_PRIMARY, JADER_ROLE_SECONDARY),
                       .(primaryid = pid, drug_seq = as.character(drug_seq), drug_key, start_dt = start)]
cat("[jader] 主分析(主嫌疑药)目标药报告数:\n"); print(drug_sel[, .N, by = drug_key][order(-N)])
cat("[jader] 敏感性(主+副嫌疑药)目标药报告数:\n"); print(drug_sel_ps_ss[, .N, by = drug_key][order(-N)])

reac <- reac[pid %in% win_ids]
reac[, pt_key := jp_pt_map(pt)]
reac_sel <- reac[!is.na(pt_key), .(primaryid = pid, pt_key, onset_dt = onset)]
cat(sprintf("[jader] 目标PT行数 %d, 覆盖PT: %s\n", nrow(reac_sel), paste(unique(reac_sel$pt_key), collapse = ",")))

# ---- 2. 药物×PT 计数 + 信号（全部肾轴 PT） ----
RENAL_KEYS <- unique(unlist(PT_AXIS))
make_signal <- function(drug_dt, pt_dt, N_bg) {
  drug_ids <- unique(drug_dt[, .(primaryid, drug_key)])
  pt_ids <- unique(pt_dt[, .(primaryid, pt_key)])
  present <- DRUGS[dkey %in% unique(drug_ids$drug_key), dkey]
  out <- rbindlist(lapply(present, function(k) {
    dset <- drug_ids[drug_key == k, primaryid]
    rbindlist(lapply(RENAL_KEYS, function(p) {
      pset <- pt_ids[pt_key == p, primaryid]
      a <- length(intersect(dset, pset)); b <- length(dset) - a
      c <- length(pset) - a
      d <- N_bg - a - b - c
      data.table(drug_key = k, pt_key = p, a = a, b = b, c = c, d = d,
                 n_drug_reports = length(dset), n_pt_reports = length(pset), N_bg = N_bg)
    }))
  }), fill = TRUE)
  out[, `:=`(a2 = as.numeric(a), b2 = as.numeric(b), c2 = as.numeric(c), d2 = as.numeric(d))]
  z <- with(out, a == 0 | b == 0 | c == 0 | d == 0)
  out[z, `:=`(a2 = a + 0.5, b2 = b + 0.5, c2 = c + 0.5, d2 = d + 0.5)]
  out[, `:=`(ror = (a2 * d2) / (b2 * c2),
             prr = (a2 / (a2 + b2)) / (c2 / (c2 + d2)),
             se_log_ror = sqrt(1/a2 + 1/b2 + 1/c2 + 1/d2))]
  out[, `:=`(ror_lci = exp(log(ror) - 1.96 * se_log_ror),
             ror_uci = exp(log(ror) + 1.96 * se_log_ror))]
  add_bcpnn(out)   # standard E(IC)/V(IC)/IC025, identical to 02
  out[, `:=`(signal_ror = a >= 3 & ror_lci > 1,
             signal_ic = a >= 3 & ic025 > 0)]
  out[a == 0, `:=`(ror = NA_real_, ror_lci = NA_real_, ror_uci = NA_real_,
                   ic = NA_real_, ic_lci = NA_real_, ic025 = NA_real_,
                   signal_ror = FALSE, signal_ic = FALSE)]
  out[, p_fisher := sapply(seq_len(nrow(out)), function(i)
    fisher.test(matrix(c(out$a[i], out$b[i], out$c[i], out$d[i]), nrow = 2))$p.value)]
  out
}
drug_ids <- unique(drug_sel[, .(primaryid, drug_key)])
pt_ids <- unique(reac_sel[, .(primaryid, pt_key)])
present <- DRUGS[dkey %in% unique(drug_ids$drug_key), dkey]
sig <- make_signal(drug_sel, reac_sel, N)
sig_ps_ss <- make_signal(drug_sel_ps_ss, reac_sel, N)
fwrite(sig, file.path(DIR_04, "jader_drug_pt_signals.csv"))
fwrite(sig_ps_ss, file.path(DIR_04, "jader_drug_pt_signals_ps_ss.csv"))

# ---- 3. JADER 起病时间（每个报告-药物仅取最早有效 TTO） ----
tto <- merge(drug_sel, reac_sel, by = "primaryid", allow.cartesian = TRUE)
tto[, `:=`(start = parse_jp_date(start_dt), onset = parse_jp_date(onset_dt))]
tto[, days := as.numeric(onset - start)]
tto <- tto[days >= 0 & days <= 3650]
tto <- tto[, .(days = min(days)), by = .(primaryid, drug_key)]
tto_sum <- tto[, .(n_reports = uniqueN(primaryid), median_days = median(days),
                   q1 = quantile(days, .25), q3 = quantile(days, .75)), by = drug_key]
fwrite(tto_sum[order(drug_key)], file.path(DIR_04, "jader_tto.csv"))

# ---- 4. FAERS vs JADER 一致性（全部肾轴 PT，成对完整案例） ----
# 注意：FAERS 主分析使用 PS+SS；但跨库比较中 FAERS 与 JADER 均限制为 primary suspect / 被疑薬，
# 以对齐暴露角色。这仍是 concordance check 而非严格 replication，因为两库报告体系与编码实践不同。
# 直接从 01_clean 构建 FAERS 全轴信号，避免 02 的旧核心 PT 子集遗漏小管轴新增 PT。
faers_demo <- readRDS(file.path(DIR_01, "demo_clean.rds"))
faers_drug <- readRDS(file.path(DIR_01, "drug_clean.rds"))
faers_reac <- readRDS(file.path(DIR_01, "reac_clean.rds"))
for (.nm in c("faers_demo","faers_drug","faers_reac")) {
  .tb <- get(.nm); .tb[, primaryid := as.character(primaryid)]; assign(.nm, .tb)
}
faers_demo <- faers_demo[grepl("^[0-9]{4}Q[1-4]$", qtr_event) & qtr_event >= START_QUARTER]
faers_ids <- unique(faers_demo$primaryid); N_faers <- length(faers_ids)
# Role alignment: FAERS is restricted to PS-only to match JADER suspected-drug exposure.
faers_drug <- unique(faers_drug[primaryid %in% faers_ids & role_cod == "PS",
                                .(primaryid, drug_key)])
faers_reac <- unique(faers_reac[primaryid %in% faers_ids & pt_key %in% RENAL_KEYS,
                                .(primaryid, pt_key)])
faers_sig <- make_signal(faers_drug, faers_reac, N_faers)
cmp <- merge(faers_sig[, .(drug_key, pt_key, faers_a = a, faers_ror = ror)],
             sig[, .(drug_key, pt_key, jader_a = a, jader_ror = ror)],
             by = c("drug_key", "pt_key"))
fwrite(cmp, file.path(DIR_04, "faers_vs_jader_comparison.csv"))
both <- cmp[!is.na(faers_ror) & !is.na(jader_ror) & faers_a >= 3 & jader_a >= 3]
rho <- if (nrow(both) >= 5) cor(both$faers_ror, both$jader_ror, method = "spearman") else NA_real_
n_pairs_total <- nrow(cmp); n_both <- nrow(both)
axis_score <- function(dt) {
  pre <- dt[pt_key %in% PT_AXIS$prerenal]; tub <- dt[pt_key %in% PT_AXIS$tubular]
  rbindlist(lapply(unique(dt$drug_key), function(k) {
    p <- pre[drug_key == k & a > 0 & is.finite(ror)]
    t <- tub[drug_key == k & a > 0 & is.finite(ror)]
    data.table(drug_key = k,
               prerenal_ror = if (nrow(p)) weighted.mean(p$ror, p$a) else NA_real_,
               tubular_ror  = if (nrow(t)) weighted.mean(t$ror, t$a) else NA_real_)
  }))
}
fa <- axis_score(faers_sig); fa[, db := "FAERS"]
ja <- axis_score(sig); ja[, db := "JADER"]
fwrite(rbindlist(list(fa, ja)), file.path(DIR_04, "axis_scores_both_db.csv"))
m <- merge(fa[, .(drug_key, faers_axis_ratio = prerenal_ror / tubular_ror)],
           ja[, .(drug_key, jader_axis_ratio = prerenal_ror / tubular_ror)], by = "drug_key")
m <- m[is.finite(faers_axis_ratio) & is.finite(jader_axis_ratio) &
         faers_axis_ratio > 0 & jader_axis_ratio > 0]
fwrite(m, file.path(DIR_04, "axis_ratio_comparison.csv"))
rho_axis <- if (nrow(m) >= 4) cor(m$faers_axis_ratio, m$jader_axis_ratio, method = "spearman") else NA_real_
n_axis_pairs <- nrow(m)

# ---- 5. 汇总 ----
absent <- DRUGS[!dkey %in% present, dkey]
summ <- c("# 04 JADER 复现层 — 汇总", "",
  sprintf("- JADER 快照: %s；去重后 N = %s；主分析窗 N = %s", basename(find_jader("demo")), format(n_all, big.mark = ","), format(N, big.mark = ",")),
  sprintf("- 主窗季度来源: 事件起始 %d；报告季度回退 %d（回退已单独计数）", n_event_onset, n_report_fallback),
  sprintf("- JADER 中存在的目标药: %s", paste(present, collapse = ", ")),
  sprintf("- JADER 中缺失(未在日上市): %s", if (length(absent)) paste(absent, ", ") else "无"),
  sprintf("- 主分析角色=主嫌疑药；全肾轴 PT 信号 %d 行见 jader_drug_pt_signals.csv；主+副嫌疑药敏感性 %d 行见 jader_drug_pt_signals_ps_ss.csv", nrow(sig), nrow(sig_ps_ss)),
  sprintf("- FAERS vs JADER 肾PT ROR Spearman 相关 = %s（双库a>=3 的完整对 n=%d；全部匹配对 n=%d）",
          ifelse(is.na(rho), "样本不足", sprintf("%.3f", rho)), n_both, n_pairs_total),
  sprintf("- 肾前性/肾小管轴比值的跨库 Spearman = %s（两轴均有可估计 ROR 的完整药物对 n=%d）",
          ifelse(is.na(rho_axis), "样本不足", sprintf("%.3f", rho_axis)), n_axis_pairs),
  "", "## JADER 各药全肾轴 PT 信号", "")
summ <- c(summ, capture.output(print(sig[drug_key %in% present, .(drug_key, pt_key, a, ror, ic, p_fisher)][order(drug_key, pt_key)])),
  "", "## JADER 肾毒性起病时间(天)", "", capture.output(print(tto_sum)))
writeLines(enc2utf8(summ), file.path(DIR_04, "04_summary.md"), useBytes = TRUE)
cat("\n================ 04 完成 ================\n")
cat(sprintf("FAERS vs JADER 肾PT ROR Spearman = %s\n", ifelse(is.na(rho), "样本不足", sprintf("%.3f", rho))))
cat("输出目录:", DIR_04, "\n")
