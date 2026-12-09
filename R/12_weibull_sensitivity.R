#!/usr/bin/env Rscript
# ============================================================
# 12_weibull_sensitivity.R — Weibull TTO 形状 + 四路敏感性分析
# ① Weibull shape β 与 95%CI（survreg）：条件 onset 形状递减 / 递增 / 近似指数
# ② 角色口径 PS-only vs PS+SS
# ③ 背景 = 全库 vs 其他 ADC
# ④ AUX polatuzumab 加入（MMAE 类由 3→4 药）
# 输入: 01_clean/*.rds + 02_signals/drug_pt_signals.csv
# 输出: 12_sensitivity/{weibull_tto.csv, sensitivity_matrix.csv, 12_summary.md}
# ============================================================
suppressWarnings(suppressMessages({library(data.table); library(bit64); library(survival)}))
source("R/00_config.R")
DIR_12 <- file.path(OUT_DIR, "12_sensitivity"); dir.create(DIR_12, recursive = TRUE, showWarnings = FALSE)

demo <- readRDS(file.path(DIR_01, "demo_clean.rds"))
drug <- readRDS(file.path(DIR_01, "drug_clean.rds"))
reac <- readRDS(file.path(DIR_01, "reac_clean.rds"))
ther <- readRDS(file.path(DIR_01, "ther_clean.rds"))
aux  <- readRDS(file.path(DIR_01, "aux_drug_clean.rds"))
for (.nm in c("demo","drug","reac","ther","aux")) {
  .tb <- get(.nm)
  for (.cc in c("primaryid","drug_seq")) if (.cc %in% names(.tb)) .tb[, (.cc) := as.character(get(.cc))]
  assign(.nm, .tb)
}
demo <- demo[grepl("^[0-9]{4}Q[1-4]$", qtr_event) & qtr_event >= START_QUARTER]
ids <- demo$primaryid; N <- length(ids)
drug <- drug[primaryid %in% ids, .(primaryid, drug_seq, drug_key, role_cod)]
reac <- unique(reac[primaryid %in% ids, .(primaryid, pt_key)])
ther <- ther[primaryid %in% ids]
aux <- aux[primaryid %in% ids, .(primaryid, drug_seq, drug_key, role_cod)]

# ---------- 1. Weibull TTO 形状 ----------
cat("[weibull] 拟合形状参数 ...\n")
seqs <- unique(drug[role_cod %in% ROLE_SET, .(primaryid, drug_seq, drug_key)])
tto <- merge(seqs, ther[, .(primaryid, drug_seq, start_dt_d)], by = c("primaryid","drug_seq"))
tto <- merge(tto, demo[, .(primaryid, event_dt_d)], by = "primaryid")
tto[, days := as.numeric(event_dt_d - start_dt_d)]
tto <- tto[!is.na(days) & days >= 0 & days <= 3650]
# 同一报告-药物多条给药/事件记录保留最短潜伏期（最晚有效起点），随后才合并 PT 或轴。
tto <- tto[, .(days = min(days)), by = .(primaryid, drug_key)]
RENAL_PTS <- unique(c(PT_RENAL_CORE, "hyperglycaemia", "hypophosphataemia", "hypokalaemia"))
pt_ids <- unique(reac[pt_key %in% RENAL_PTS, .(primaryid, pt_key)])
res_w <- list()
for (k in DRUGS$dkey) {
  for (p in unique(pt_ids$pt_key)) {
    pid <- pt_ids[pt_key == p, primaryid]
    d <- tto[drug_key == k & primaryid %in% pid]
    if (nrow(d) < 10) next
    fit <- tryCatch(survreg(Surv(days) ~ 1, data = d, dist = "weibull"), error = function(e) NULL)
    if (is.null(fit)) next
    shape <- 1 / fit$scale
    # survreg 单协变量时 coefficients 是命名向量；用 vcov 稳健取 log(scale) 的 SE
    v <- vcov(fit)   # 2x2: [Intercept, Log(scale)]
    se_log_scale <- if (is.matrix(v)) sqrt(v[2, 2]) else sqrt(as.numeric(v)[1])
    # log(scale) 与 log(shape) 的 SE 相同（符号相反）
    lo <- exp(log(shape) - 1.96 * se_log_scale)
    hi <- exp(log(shape) + 1.96 * se_log_scale)
    pattern <- if (hi < 1) "conditional_onset_shape_decreasing" else if (lo > 1) "conditional_onset_shape_increasing" else "approximately_exponential"
    res_w[[length(res_w)+1]] <- data.table(drug_key = k, pt_key = p,
      n = nrow(d), median_days = median(d$days), shape_beta = shape,
      shape_lci = lo, shape_uci = hi, pattern = pattern)
  }
}
# 按药 × 肾轴合并（n 更大，主报告口径）
axis_of <- function(p) {
  for (ax in names(PT_AXIS)) if (p %in% PT_AXIS[[ax]]) return(ax)
  NA_character_
}
tto[, pt_key := NA_character_]
# 反查每条报告的轴：从 reac 取该报告的轴集合，长表合并
rep_axis <- rbindlist(lapply(names(PT_AXIS), function(ax)
  reac[pt_key %in% PT_AXIS[[ax]], .(primaryid, axis = ax)]))
tto <- merge(tto, unique(rep_axis), by = "primaryid")
res_axis <- list()
for (k in DRUGS$dkey) {
  for (ax in names(PT_AXIS)) {
    d <- tto[drug_key == k & axis == ax]
    if (nrow(d) < 20) next
    fit <- tryCatch(survreg(Surv(days) ~ 1, data = d, dist = "weibull"), error = function(e) NULL)
    if (is.null(fit)) next
    shape <- 1 / fit$scale
    v <- vcov(fit)
    se <- if (is.matrix(v)) sqrt(v[2,2]) else sqrt(as.numeric(v)[1])
    lo <- exp(log(shape) - 1.96*se); hi <- exp(log(shape) + 1.96*se)
    pattern <- if (hi < 1) "conditional_onset_shape_decreasing" else if (lo > 1) "conditional_onset_shape_increasing" else "approximately_exponential"
    res_axis[[length(res_axis)+1]] <- data.table(drug_key = k, pt_key = paste0("AXIS_", ax),
      n = nrow(d), median_days = median(d$days), shape_beta = shape,
      shape_lci = lo, shape_uci = hi, pattern = pattern)
  }
}
weib <- rbindlist(c(res_w, res_axis))
fwrite(weib, file.path(DIR_12, "weibull_tto.csv"))

# ---------- 2. 敏感性矩阵（核心 6 药 × AKI/hyperglycaemia） ----------
cat("[sens] 四路敏感性 ...\n")
CORE_PTS <- c("acute kidney injury","hyperglycaemia","renal impairment",
              "tubulointerstitial nephritis","fanconi syndrome")
make_ror <- function(drug_dt, pt_dt, N_bg, label, drug_label, bg_ids = NULL) {
  # N_bg 可为全库标量，或按药物命名的“比较背景报告数”向量。
  # 当 bg_ids 非空时，PT 分母也必须限制在同一比较背景内，不能使用全库 PT 数。
  rbindlist(lapply(unique(drug_dt$drug_key), function(k) {
    dp <- unique(drug_dt[drug_key == k, primaryid])
    n_bg_k <- if (length(N_bg) == 1L) as.numeric(N_bg) else as.numeric(unname(N_bg[[k]]))
    if (is.na(n_bg_k)) return(NULL)
    bg_k <- if (is.null(bg_ids)) NULL else bg_ids[[k]]
    rbindlist(lapply(CORE_PTS, function(p) {
      # a/b 始终来自目标药的全部报告；c/d 才来自指定比较背景。
      # 若先用背景限制 pp，再计算 a，会因目标药与背景互斥而恒令 a=0。
      pp_all <- pt_dt[pt_key == p, primaryid]
      a <- as.numeric(length(intersect(dp, pp_all)))
      b <- as.numeric(length(dp)) - a
      if (is.null(bg_k)) {
        c <- as.numeric(length(pp_all)) - a
        d <- n_bg_k - a - b - c
      } else {
        # 背景已排除目标药报告；c/d 只在背景内计数，d 不再减目标药 a/b。
        c <- as.numeric(length(intersect(pp_all, bg_k)))
        d <- n_bg_k - c
      }
      estimable <- a > 0 & b > 0 & c > 0 & d > 0
      a2 <- a; b2 <- b; c2 <- c; d2 <- d
      if (!estimable) { a2 <- a2 + 0.5; b2 <- b2 + 0.5; c2 <- c2 + 0.5; d2 <- d2 + 0.5 }
      data.table(scenario = label, drug_key = k, pt_key = p, a = a, b = b, c = c, d = d,
                 n_bg = n_bg_k, ror = (a2*d2)/(b2*c2), estimable = estimable, haldane = !estimable)
    }))
  }))
}
# 场景 A: 主口径 PS+SS / 全库背景
a_dt <- unique(drug[role_cod %in% ROLE_SET, .(primaryid, drug_key)])
sA <- make_ror(a_dt, reac, N, "A_main_PS_SS_all", "main")
# 场景 B: PS only
b_dt <- unique(drug[role_cod == "PS", .(primaryid, drug_key)])
sB <- make_ror(b_dt, reac, N, "B_PS_only", "main")
# 场景 C: 背景 = 真正“其他 ADC 报告”。
# 对每个目标药 k，比较集为同一主分析窗内报告至少一种其他主 panel ADC 的唯一报告；
# 不包含普通非 ADC 报告，也不包含 k 自身。四格表为：
# a=k+PT, b=k 无 PT, c=其他 ADC+PT, d=其他 ADC 无 PT。
other_adc_ids <- setNames(lapply(DRUGS$dkey, function(k) {
  target_ids <- unique(a_dt[drug_key == k, primaryid])
  setdiff(unique(a_dt[drug_key != k, primaryid]), target_ids)
}), DRUGS$dkey)
N_other_adc <- vapply(other_adc_ids, length, integer(1))
sC <- make_ror(a_dt, reac, N_other_adc, "C_background_otherADC", "main", bg_ids = other_adc_ids)
# 场景 D: 加入 AUX polatuzumab
d_dt <- rbind(a_dt, unique(aux[role_cod %in% ROLE_SET, .(primaryid, drug_key)]))
sD <- make_ror(d_dt, reac, N, "D_plus_POLA", "main")
sens <- rbindlist(list(sA, sB, sC, sD))
fwrite(sens, file.path(DIR_12, "sensitivity_matrix.csv"))

# ---------- 3. 摘要 ----------
wp <- head(weib[n >= 20][order(-n)][, .(drug_key, pt_key, n, median_days, shape_beta,
                                        shape_lci, shape_uci, pattern)], 25L)
sp <- dcast(sens[, .(ror = max(ror)), by = .(drug_key, pt_key, scenario)],
            drug_key + pt_key ~ scenario, value.var = "ror")
lines <- c("# 12 Weibull TTO 与敏感性分析 — 结果摘要", "",
  sprintf("- Weibull 可拟合组合 %d；conditional_onset_shape_decreasing %d，conditional_onset_shape_increasing %d，approximately_exponential %d",
          nrow(weib), sum(weib$pattern=="conditional_onset_shape_decreasing"),
          sum(weib$pattern=="conditional_onset_shape_increasing"),
          sum(weib$pattern=="approximately_exponential")),
  sprintf("- 敏感性组合 %d；可估计 %d；零单元 Haldane 保留 %d",
          nrow(sens), sum(sens$estimable), sum(!sens$estimable)),
  "", "## Weibull 形状（n≥20，前 25）", "")
lines <- c(lines, capture.output(print(wp, row.names = FALSE)), "",
  "## 四路敏感性 ROR（各场景取最大值）", "")
lines <- c(lines, capture.output(print(sp, row.names = FALSE)), "",
  "## 解释", "",
  "- Weibull 标签仅描述条件于已观察起始/发病报告的 onset-time 形状：β<1 且上界<1 为 conditional_onset_shape_decreasing；β>1 且下界>1 为 conditional_onset_shape_increasing；其余为 approximately_exponential。它们不是群体 hazard 解释。",
  "- 敏感性 A/B/C/D 分别检验角色口径、背景定义与主面板扩展对核心信号的影响；零单元保留 Haldane ROR，并以 estimable=FALSE 标记。")
con <- file(file.path(DIR_12, "12_summary.md"), open = "wb")
writeLines(enc2utf8(lines), con, useBytes = TRUE); close(con)
cat(paste(lines, collapse = "\n"), "\n")
