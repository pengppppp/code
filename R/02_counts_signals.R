#!/usr/bin/env Rscript
# ============================================================
# 02_counts_signals.R — 药物×PT 计数 + 信号统计 + 起病时间 + 季度趋势
#                       + 肾脏可行性判据自动判定
# 输入: OUT_DIR/01_clean/*.rds（由 01 生成）
# 输出: OUT_DIR/02_signals/*.csv + verdict.md
# 口径（用户 2026-11-29 确认）: 角色 PS+SS；背景=全部其他报告
# ============================================================
suppressWarnings(suppressMessages(library(data.table)))
source("R/00_config.R")
source("R/00_signal_stats.R")   # standard BCPNN E(IC)/V(IC)/IC025

demo <- readRDS(file.path(DIR_01, "demo_clean.rds"))
drug <- readRDS(file.path(DIR_01, "drug_clean.rds"))
reac <- readRDS(file.path(DIR_01, "reac_clean.rds"))
ther <- readRDS(file.path(DIR_01, "ther_clean.rds"))

# ---------- 0. 主分析窗过滤（START_QUARTER 起；无 event_dt 无法定窗者剔除） ----------
# 全档案(2004Q1+)下完后，把 START_QUARTER 改 2004Q1 重跑即得全档案敏感性分析
# 统一ID类型防join报错（fread对不同文件的primaryid可能推断成integer64/double混用）
for (.nm in c("demo","drug","reac","ther")) {
  .tb <- get(.nm)
  for (.col in c("primaryid","drug_seq"))
    if (.col %in% names(.tb)) .tb[, (.col) := as.character(get(.col))]
  assign(.nm, .tb)
}
n_all <- nrow(demo); n_na <- sum(!grepl("^[0-9]{4}Q[1-4]$", demo$qtr_event))
demo <- demo[grepl("^[0-9]{4}Q[1-4]$", qtr_event) & qtr_event >= START_QUARTER]
win_ids <- demo$primaryid
N <- nrow(demo)
drug <- drug[primaryid %in% win_ids]
reac <- reac[primaryid %in% win_ids]
ther <- ther[primaryid %in% win_ids]
cat(sprintf("[window] 主分析窗 %s 起: N=%d / 全档案%d（窗外%d, 其中无事件日期%d）\n",
            START_QUARTER, N, n_all, n_all - N, n_na))

RENAL_KEYS <- unique(c(PT_RENAL_CORE, "hyperglycaemia"))

# ---------- 1. 报告级集合 ----------
drug_seq_tbl <- unique(drug[role_cod %in% ROLE_SET, .(primaryid, drug_seq, drug_key)])
drug_ids     <- unique(drug_seq_tbl[, .(primaryid, drug_key)])
pt_ids       <- unique(reac[, .(primaryid, pt_key)])
n_drug <- drug_ids[, .(dkey = drug_key, n_reports = uniqueN(primaryid)), by = drug_key]
n_pt   <- pt_ids[, .(pt = pt_key, n_reports = uniqueN(primaryid)), by = pt_key]

# ---------- 2. 药物 × PT 计数 + 信号统计 ----------
# 2x2: a=该药&该PT  b=该药&非该PT  c=非该药&该PT  d=非该药&非该PT（N=去重后全库）
cat("[stats] 计算", nrow(DRUGS) * nrow(n_pt), "个 药物×PT 组合 ...\n")
sig <- rbindlist(lapply(DRUGS$dkey, function(k) {
  dset <- drug_ids[drug_key == k, primaryid]
  rbindlist(lapply(n_pt$pt, function(p) {
    pset <- pt_ids[pt_key == p, primaryid]
    a <- length(intersect(dset, pset)); b <- length(dset) - a
    c <- length(pset) - a
    d <- N - a - b - c
    data.table(drug_key = k, pt_key = p, a = a, b = b, c = c, d = d)
  }))
}), fill = TRUE)

# Haldane-Anscombe 校正（任一格为 0 时 +0.5，保证 ROR 有限）；先转 numeric 防整数溢出
sig[, `:=`(a2 = as.numeric(a), b2 = as.numeric(b), c2 = as.numeric(c), d2 = as.numeric(d))]
z <- with(sig, a == 0 | b == 0 | c == 0 | d == 0)
sig[z, `:=`(a2 = a + 0.5, b2 = b + 0.5, c2 = c + 0.5, d2 = d + 0.5)]
sig[, haldane := z]

sig[, `:=`(
  ror = (a2 * d2) / (b2 * c2),
  prr = (a2 / (a2 + b2)) / (c2 / (c2 + d2))
)]
sig[, `:=`(se_log_ror = sqrt(1/a2 + 1/b2 + 1/c2 + 1/d2),
           se_log_prr = sqrt(1/a2 - 1/(a2 + b2) + 1/c2 - 1/(c2 + d2)))]
sig[, `:=`(ror_lci = exp(log(ror) - 1.96 * se_log_ror),
           ror_uci = exp(log(ror) + 1.96 * se_log_ror),
           prr_lci = exp(log(prr) - 1.96 * se_log_prr),
           prr_uci = exp(log(prr) + 1.96 * se_log_prr))]
sig[, chi2 := (a2*d2 - b2*c2)^2 * (a2+b2+c2+d2) / ((a2+b2)*(c2+d2)*(a2+c2)*(b2+d2))]
sig[, p_chi2 := pchisq(chi2, 1, lower.tail = FALSE)]
# BCPNN 信息分量：使用标准 E(IC)、V(IC) 与 IC025 = E(IC)-2*sqrt(V(IC))，
# 先验参数 alpha1=beta1=alpha=beta=gamma11=0.5（Bate 1998 / Norén 2006）。
# 输入为原始四格表 a..d；BCPNN 的 Beta 先验本身完成平滑，不额外做 Haldane +0.5。
# 信号判据 a>=3 且 IC025>0（而非 IC 点估计或 log-ROR delta-method 近似）。
add_bcpnn(sig)
sig[, p_fisher := sapply(seq_len(nrow(sig)), function(i)
  fisher.test(matrix(c(sig$a[i], sig$b[i], sig$c[i], sig$d[i]), nrow = 2))$p.value)]
sig[, `:=`(signal_ror = a >= 3 & ror_lci > 1,
           signal_prr = a >= 3 & prr >= 2 & chi2 >= 4,
           signal_ic  = a >= 3 & ic_lci > 0)]
setcolorder(sig, c("drug_key","pt_key","a","b","c","d","ror","ror_lci","ror_uci",
                   "prr","prr_lci","prr_uci","chi2","p_chi2","ic","ic_e","ic_var",
                   "ic025","ic975","ic_lci","p_fisher",
                   "signal_ror","signal_prr","signal_ic","haldane"))
fwrite(sig, file.path(DIR_02, "drug_pt_signals.csv"))

# ---------- 3. 中位起病时间（event_dt - start_dt，按药物×PT 轴） ----------
tto <- merge(drug_seq_tbl, ther[, .(primaryid, drug_seq, start_dt_d)], by = c("primaryid","drug_seq"))
tto <- merge(tto, demo[, .(primaryid, event_dt_d)], by = "primaryid")
tto[, days := as.numeric(event_dt_d - start_dt_d)]
tto <- tto[days >= 0 & days <= 3650]
renal_rep <- pt_ids[pt_key %in% RENAL_KEYS, unique(primaryid)]

# 报告-药物级去重：同一药物多条给药序列时取最短潜伏期（最晚有效起始日），避免重复加权。
tto_renal_raw <- tto[primaryid %in% renal_rep, .(primaryid, drug_key, days)][
  , .(days = min(days)), by = .(primaryid, drug_key)]
tto_drug <- tto_renal_raw[, .(n_reports = uniqueN(primaryid), median_days = median(days),
                              q1 = quantile(days, .25), q3 = quantile(days, .75)),
                          by = drug_key][order(drug_key)]
fwrite(tto_drug, file.path(DIR_02, "tto_by_drug_renalPT.csv"))
# 保存报告级TTO，供后续按暴露分组计算真正的汇总中位数/IQR。
fwrite(tto_renal_raw, file.path(DIR_02, "tto_renal_raw.csv"))

tto_pt <- merge(tto, pt_ids[pt_key %in% RENAL_KEYS], by = "primaryid")   # 报告×PT 级（同报告多PT会重复计入）
tto_pt_sum <- tto_pt[, .(n = .N, median_days = median(days),
                         q1 = quantile(days, .25), q3 = quantile(days, .75)),
                     by = .(drug_key, pt_key)][order(drug_key, pt_key)]
fwrite(tto_pt_sum, file.path(DIR_02, "tto_by_drug_pt.csv"))

# ---------- 4. 季度趋势（肾核心PT报告数 / 该药总报告数） ----------
trend <- merge(drug_ids, pt_ids[pt_key %in% RENAL_KEYS], by = "primaryid")
trend <- merge(trend, demo[, .(primaryid, qtr_event)], by = "primaryid")
trend_n <- trend[, .(n_renal = uniqueN(primaryid)), by = .(drug_key, qtr_event)]
trend_all <- merge(drug_ids, demo[, .(primaryid, qtr_event)], by = "primaryid")[
  , .(n_all = uniqueN(primaryid)), by = .(drug_key, qtr_event)]
trend_full <- merge(trend_n, trend_all, by = c("drug_key","qtr_event"), all = TRUE)
trend_full[is.na(n_renal), n_renal := 0L]
fwrite(trend_full[order(drug_key, qtr_event)], file.path(DIR_02, "quarterly_trend.csv"))

# ---------- 5. 可行性判据自动判定 ----------
aki <- sig[pt_key == "acute kidney injury" & a > 0,
           .(drug_key, n_AKI = a, ror, ror_lci, p_fisher)][order(-n_AKI)]
n_renal <- rbindlist(lapply(DRUGS$dkey, function(k) {
  dset <- drug_ids[drug_key == k, primaryid]
  data.table(drug_key = k, n_renal_reports = length(intersect(dset, renal_rep)),
             n_reports = n_drug[dkey == k, n_reports])
}))
fwrite(n_renal[order(-n_renal_reports)], file.path(DIR_02, "n_renal_reports.csv"))

# ---------- 5b. 主分析外药物（AUX, polatuzumab）敏感性信号 ----------
# 与主分析同口径（PS+SS、全库背景、ROR/PRR/IC），单独出表不并入主分析
aux_drug <- readRDS(file.path(DIR_01, "aux_drug_clean.rds"))
aux_sig <- NULL
if (nrow(aux_drug)) {
  aux_ids <- unique(aux_drug[role_cod %in% ROLE_SET, .(primaryid, drug_key)])
  aux_sig <- rbindlist(lapply(unique(aux_ids$drug_key), function(k) {
    dset <- aux_ids[drug_key == k, primaryid]
    rbindlist(lapply(n_pt$pt, function(p) {
      pset <- pt_ids[pt_key == p, primaryid]
      a <- length(intersect(dset, pset)); b <- length(dset) - a
      c <- length(pset) - a; d <- N - a - b - c
      data.table(drug_key = k, pt_key = p, a = a, b = b, c = c, d = d)
    }))
  }), fill = TRUE)
  if (nrow(aux_sig)) {
    # 关键: a/b/c/d 转 numeric 防整数溢出（主段同规则；POLA 的 c/d 达千万级，integer 乘法必溢出）
    aux_sig[, `:=`(a = as.numeric(a), b = as.numeric(b),
                   c = as.numeric(c), d = as.numeric(d))]
    aux_sig[, `:=`(a2 = a, b2 = b, c2 = c, d2 = d)]
    z <- with(aux_sig, a == 0 | b == 0 | c == 0 | d == 0)
    aux_sig[z, `:=`(a2 = a + 0.5, b2 = b + 0.5,
                   c2 = c + 0.5, d2 = d + 0.5)]
    aux_sig[, `:=`(
      haldane = z,
      ror = (a2 * d2) / (b2 * c2),
      prr = (a2 / (a2 + b2)) / (c2 / (c2 + d2)),
      se_log_ror = sqrt(1/a2 + 1/b2 + 1/c2 + 1/d2),
      se_log_prr = sqrt(1/a2 - 1/(a2 + b2) + 1/c2 - 1/(c2 + d2))
    )]
    aux_sig[, `:=`(
      ror_lci = exp(log(ror) - 1.96 * se_log_ror),
      ror_uci = exp(log(ror) + 1.96 * se_log_ror),
      prr_lci = exp(log(prr) - 1.96 * se_log_prr),
      prr_uci = exp(log(prr) + 1.96 * se_log_prr),
      chi2 = (a2*d2 - b2*c2)^2 * (a2+b2+c2+d2) /
               ((a2+b2)*(c2+d2)*(a2+c2)*(b2+d2))
    )]
    add_bcpnn(aux_sig)
    aux_sig[, p_chi2 := pchisq(chi2, 1, lower.tail = FALSE)]
    aux_sig[, p_fisher := sapply(seq_len(nrow(aux_sig)), function(i)
      fisher.test(matrix(c(aux_sig$a[i], aux_sig$b[i],
                           aux_sig$c[i], aux_sig$d[i]), nrow = 2))$p.value)]
    aux_sig[, `:=`(signal_ror = a >= 3 & ror_lci > 1,
                   signal_prr = a >= 3 & prr >= 2 & chi2 >= 4,
                   signal_ic = a >= 3 & ic_lci > 0)]
    fwrite(aux_sig[order(-a)], file.path(DIR_02, "aux_drug_pt_signals.csv"))
    cat(sprintf("[aux] %s: %d 例角色报告, %d 个肾PT有计数\n",
                paste(unique(aux_sig$drug_key), collapse = "/"),
                sum(aux_ids[drug_key %in% unique(aux_sig$drug_key), .N, by = primaryid]$N),
                sum(aux_sig$a > 0)))
  }
}

ev_aki  <- aki[drug_key == "EV", n_AKI]
oth_max <- aki[drug_key != "EV", max(n_AKI, na.rm = TRUE)]
sg_tdxd <- n_renal[drug_key %in% c("SG","TDXD"), max(n_renal_reports)]

verdict_lines <- c(
  "# 肾脏方向 FAERS 可行性判据 — 自动判定",
  "",
  sprintf("- 数据窗: %s 起, N = %s 个去重报告", START_QUARTER, format(N, big.mark = ",")),
  sprintf("- 口径: 角色 %s, 背景 = 全部其他报告", paste(ROLE_SET, collapse = "+")),
  "",
  "## 判据1: EV×AKI 是否明显高于其他 ADC",
  ""
)
verdict_lines <- c(verdict_lines,
  capture.output(print(aki)),
  "",
  sprintf("EV AKI = %s；其他 ADC 最大 AKI = %s → %s",
          ev_aki, oth_max,
          if (!is.na(ev_aki) && !is.na(oth_max) && ev_aki >= 2 * oth_max)
            "EV 显著独秀（判据部分成立：需评估对照组效力）"
          else if (!is.na(ev_aki) && !is.na(oth_max))
            "EV 未形成数量级压制（对'表型分化'叙事有利）" else "数据不足"),
  "",
  "## 判据2: SG / T-DXd 肾核心PT合并报告数是否 ≥30",
  "")
verdict_lines <- c(verdict_lines, capture.output(print(n_renal[order(-n_renal_reports)])), "",
  sprintf("SG/T-DXd 最大肾报告数 = %s → %s", sg_tdxd,
          if (!is.na(sg_tdxd) && sg_tdxd >= 30) "达到可做网络分组的量级（判据通过）"
          else if (!is.na(sg_tdxd)) "低于 30：需依赖 payload 分组退路或扩panel" else "数据不足"))
writeLines(verdict_lines, file.path(DIR_02, "verdict.md"))
# 保证 verdict.md 为 UTF-8（不受运行 locale 影响）
vp <- file.path(DIR_02, "verdict.md")
con <- file(vp, open = "wb"); writeLines(enc2utf8(verdict_lines), con, useBytes = TRUE); close(con)

cat("\n================ 02 完成 ================\n")
cat("每药报告数与肾核心PT报告数:\n"); print(n_renal[order(-n_renal_reports)])
cat("\nAKI 计数排序:\n"); print(aki)
cat("\n肾核心PT 中位起病时间(天):\n"); print(tto_drug)
cat("\n输出目录:", DIR_02, "\n")
