#!/usr/bin/env Rscript
# ============================================================
# 06_clinepi_sensitivities.R — Clinical Epidemiology 风格补充敏感性分析
# 产出（全部写 output/40_all_adc_panel/）：
#  1) event_date_missingness.csv  — 事件日期缺失比例（全库 / ADC / 表型层）
#  2) receipt_date_signals.csv    — 用 FDA receipt 季度(init_fda_dt)重算关键信号
#  3) comparator_background.csv   — 关键 drug–PT 对在 3 种背景下的 ROR
#      （背景A=全库, 背景B=其他ADC报告, 背景C=抗肿瘤适应证报告）
#  4) jader_matched_drugs.csv     — FAERS vs JADER 对齐表
#  5) adjusted_50draws_summary.csv— 调整模型 50 次重复抽样汇总（median/IQR/min/max）
# ============================================================
suppressWarnings(suppressPackageStartupMessages({library(data.table); library(bit64); library(glmnet)}))

OUT <- "output/40_all_adc_panel"
DIR <- "output/01_clean"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
N <- 6171110L

cat("== 读取基础数据 ==\n")
demo_clean <- readRDS(file.path(DIR, "demo_clean.rds"))
demo_clean[, primaryid := as.character(primaryid)]
demo_win   <- readRDS("output/01_clean/demo_window.rds")
demo_win[, primaryid := as.character(primaryid)]
cov <- readRDS(file.path(DIR, "demo_cov.rds")); cov[, primaryid := as.character(primaryid)]
reac_clean <- readRDS(file.path(DIR, "reac_clean.rds")); reac_clean[, primaryid := as.character(primaryid)]
drug <- fread(file.path(OUT, "all_adc_suspect_reports.csv"), colClasses = "character")
sig  <- fread(file.path(OUT, "all_adc_pt_signals.csv"))
uni  <- fread(file.path(OUT, "adc_universe.csv"))
indi <- fread(file.path(OUT, "all_adc_indication.csv"), colClasses = c(primaryid = "character"))
med  <- fread(file.path(OUT, "all_adc_comeds.csv"), colClasses = c(primaryid = "character"))

setkey(demo_win, primaryid)

# ============================================================
# 1) 事件日期缺失比例
# ============================================================
cat("== [1] event-date missingness ==\n")
# 全库有效窗口内 init_fda_dt(fda receipt) 缺失
demo_valid <- demo_clean[demo_win, on = "primaryid", nomatch = 0]
tot_valid <- nrow(demo_valid)
miss_init <- demo_valid[is.na(init_dt_d), .N]
miss_event <- demo_valid[is.na(event_dt_d), .N]

# ADC 报告中的缺失
adc_ids <- unique(drug$primaryid)
adc_invalid <- demo_valid[primaryid %in% adc_ids]
adc_miss_init <- adc_invalid[is.na(init_dt_d), .N]
adc_miss_event <- adc_invalid[is.na(event_dt_d), .N]

# 表型报告中的缺失
pheno_ids <- unique(reac_clean$primaryid)
pheno_invalid <- demo_valid[primaryid %in% pheno_ids]
pheno_miss_init <- pheno_invalid[is.na(init_dt_d), .N]
pheno_miss_event <- pheno_invalid[is.na(event_dt_d), .N]

miss_tab <- data.table(
  layer = c("all_valid_reports", "adc_suspect_reports", "phenotype_reports"),
  n_reports = c(tot_valid, nrow(adc_invalid), nrow(pheno_invalid)),
  n_missing_event_dt = c(miss_event, adc_miss_event, pheno_miss_event),
  n_missing_receipt_dt = c(miss_init, adc_miss_init, pheno_miss_init),
  pct_missing_event = round(c(miss_event, adc_miss_event, pheno_miss_event) /
                              c(tot_valid, nrow(adc_invalid), nrow(pheno_invalid)) * 100, 2),
  pct_missing_receipt = round(c(miss_init, adc_miss_init, pheno_miss_init) /
                                c(tot_valid, nrow(adc_invalid), nrow(pheno_invalid)) * 100, 2)
)
fwrite(miss_tab, file.path(OUT, "event_date_missingness.csv"))
print(miss_tab)

# ============================================================
# 2) receipt-date 敏感性：关键信号
# 用 init_fda_dt (FDA receipt) 的季度，而非 event_dt，重算关键 drug–PT ROR。
# 口径对齐：主分析背景 = 全库（PS+SS 暴露、全库背景）。
# ============================================================
cat("== [2] receipt-date sensitivity ==\n")
# 主窗口内：有 event 季度的报告集合 = valid（demo_win），
# receipt-date 敏感性用"有 init_dt 且落在 2013Q1–2026Q3"的报告集合。
demo_valid[, qtr_init := ifelse(is.na(init_dt_d), NA_character_,
          sprintf("%dQ%d", 1900L + as.POSIXlt(init_dt_d)$year + 1900,
                  (as.POSIXlt(init_dt_d)$mon %/% 3L) + 1L))]
# 简化：直接按 init_dt 是否在窗口内过滤
demo_valid[, init_ok := !is.na(init_dt_d) & init_dt_d >= as.Date("2013-01-01") & init_dt_d <= as.Date("2026-09-30")]
recv_ids <- demo_valid[init_ok == TRUE, primaryid]
N_recv <- length(recv_ids)

key_pairs <- data.table(
  drug_key = c("EV","EV","EV","BV","BV","TDM1","SG","SG","POLA","TV","GO","IO"),
  pt_key   = c("hyperglycaemia","diabetic ketoacidosis","acute kidney injury",
               "acute kidney injury","hyperglycaemia","hypokalaemia",
               "dehydration","hypokalaemia","hypokalaemia","acute kidney injury",
               "acute kidney injury","acute kidney injury")
)

# 在 receipt 窗口内重算 2x2
recv_drug <- drug[primaryid %in% recv_ids]
recv_reac <- reac_clean[primaryid %in% recv_ids]
# 全库各 PT 报告数（receipt 窗口）
pt_total_recv <- recv_reac[, .N, by = pt_key]

res_recv <- list()
for (i in seq_len(nrow(key_pairs))) {
  k <- key_pairs$drug_key[i]; p <- key_pairs$pt_key[i]
  ids_k <- unique(recv_drug[drug_key == k, primaryid])
  a <- recv_reac[primaryid %in% ids_k & pt_key == p, uniqueN(primaryid)]
  b <- length(ids_k)
  c <- ifelse(p %in% pt_total_recv$pt_key, pt_total_recv[pt_key == p, N], 0L)
  d <- N_recv - a - (b - a) - (c - a)
  ror <- (a + 0.5) * (d + 0.5) / ((b - a + 0.5) * (c - a + 0.5))
  se <- sqrt(1/(a+0.5) + 1/(b-a+0.5) + 1/(c-a+0.5) + 1/(d+0.5))
  res_recv[[i]] <- data.table(drug_key = k, pt_key = p,
    a_recv = a, b_recv = b, c_recv = c, d_recv = d,
    ror_recv = ror, ror_lci = exp(log(ror) - 1.96*se), ror_uci = exp(log(ror) + 1.96*se))
}
recv_tab <- rbindlist(res_recv)
# 合并主分析 ROR 对比（仅关键 drug–PT 对）
main_key <- sig[, .(drug_key, pt_key, a, ror, ror_lci, ror_uci)]
main_key <- main_key[key_pairs, on = c("drug_key", "pt_key")]
recv_out <- merge(main_key, recv_tab, by = c("drug_key", "pt_key"), all.x = TRUE)
fwrite(recv_out, file.path(OUT, "receipt_date_signals.csv"))
print(recv_out)

# ============================================================
# 3) comparator background 敏感性
# 背景A=全库(已有), 背景B=其他ADC报告(已有 other_adc), 背景C=抗肿瘤适应证报告
# ============================================================
cat("== [3] comparator background ==\n")
# 背景C：抗肿瘤适应证报告（indi_group != "other" 或 = 肿瘤类别）
onc_groups <- setdiff(unique(indi$indi_group), c("other", NA))
onc_ids <- indi[indi_group %in% onc_groups, unique(primaryid)]
N_onc <- length(onc_ids)

onc_drug <- drug[primaryid %in% onc_ids]
onc_reac <- reac_clean[primaryid %in% onc_ids]
pt_total_onc <- onc_reac[, .N, by = pt_key]

res_onc <- list()
for (i in seq_len(nrow(key_pairs))) {
  k <- key_pairs$drug_key[i]; p <- key_pairs$pt_key[i]
  ids_k <- unique(onc_drug[drug_key == k, primaryid])
  a <- onc_reac[primaryid %in% ids_k & pt_key == p, uniqueN(primaryid)]
  b <- length(ids_k)
  c <- ifelse(p %in% pt_total_onc$pt_key, pt_total_onc[pt_key == p, N], 0L)
  d <- N_onc - a - (b - a) - (c - a)
  ror <- (a + 0.5) * (d + 0.5) / ((b - a + 0.5) * (c - a + 0.5))
  se <- sqrt(1/(a+0.5) + 1/(b-a+0.5) + 1/(c-a+0.5) + 1/(d+0.5))
  res_onc[[i]] <- data.table(drug_key = k, pt_key = p, a_onc = a,
    ror_onc = ror, ror_onc_lci = exp(log(ror) - 1.96*se), ror_onc_uci = exp(log(ror) + 1.96*se))
}
onc_tab <- rbindlist(res_onc)

# 背景B：其他ADC报告
other <- fread(file.path(OUT, "all_adc_pt_signals_other_adc.csv"))
setnames(other, c("a","ror","ror_lci","ror_uci"), c("a_other_adc","ror_other_adc","ror_other_lci","ror_other_uci"))

# 合并三背景（仅关键 drug–PT 对）
main_key <- sig[, .(drug_key, pt_key, a, ror, ror_lci, ror_uci)]
main_key <- main_key[key_pairs, on = c("drug_key", "pt_key")]
comp <- merge(main_key, other[, .(drug_key, pt_key, ror_other_adc, ror_other_lci, ror_other_uci)],
              by = c("drug_key", "pt_key"), all.x = TRUE)
comp <- merge(comp, onc_tab, by = c("drug_key", "pt_key"), all.x = TRUE)
setnames(comp, c("ror","ror_lci","ror_uci"), c("ror_all","ror_all_lci","ror_all_uci"))
fwrite(comp, file.path(OUT, "comparator_background.csv"))
print(comp)

# ============================================================
# 4) JADER matched drug 表
# ============================================================
cat("== [4] JADER matched drugs ==\n")
jader <- fread("output/04_jader/jader_drug_pt_signals.csv")
if ("drug_key" %in% names(jader)) {
  jader_drugs <- unique(jader$drug_key)
} else {
  jader_drugs <- character(0)
}
drug_n <- drug[, .(n_ps_ss = uniqueN(primaryid)), by = drug_key]
# PS-only 报告数
ps_only <- fread(file.path(OUT, "all_adc_pt_signals_ps_only.csv"))
# 从 suspect_reports 提取 PS-only 计数需要 role 信息；用现有 ps_only 表的 total_suspect_reports 近似
# 实际：用 all_adc_suspect_reports 的 role_cod 列
drug_ps <- drug[role_cod == "PS", .(n_ps_only = uniqueN(primaryid)), by = drug_key]
jader_matched <- merge(drug_n, drug_ps, by = "drug_key", all.x = TRUE)
jader_matched[is.na(n_ps_only), n_ps_only := 0L]
jader_matched[, matched_in_jader := drug_key %in% jader_drugs]
jader_matched[, reason := fifelse(matched_in_jader, "", "not marketed in Japan or low reporting")]
# 补充 JADER 报告数
if (nrow(jader) > 0 && "drug_key" %in% names(jader)) {
  if ("primaryid" %in% names(jader)) {
    jn <- jader[, .(n_jader = uniqueN(primaryid)), by = drug_key]
  } else {
    jn <- jader[, .(n_jader = .N), by = drug_key]
  }
  jader_matched <- merge(jader_matched, jn, by = "drug_key", all.x = TRUE)
  jader_matched[is.na(n_jader), n_jader := 0L]
} else {
  jader_matched[, n_jader := 0L]
}
fwrite(jader_matched, file.path(OUT, "jader_matched_drugs.csv"))
print(jader_matched)

# ============================================================
# 5) 调整模型 50 次重复抽样
# ============================================================
cat("== [5] adjusted models 50 draws ==\n")
demo_win2 <- demo_win
cov <- merge(demo_win2, cov, by = "primaryid", all.x = TRUE)
cov[is.na(sex) | sex == "", sex := "UNK"]
cov[is.na(reporter_occ) | reporter_occ == "", reporter_occ := "UNK"]
cov[is.na(country) | country == "", country := "UNK"]
cov[, `:=`(age_imp = ifelse(is.na(age_y), median(age_y, na.rm = TRUE), age_y),
           wt_imp  = ifelse(is.na(wt_kg),  median(wt_kg, na.rm = TRUE), wt_kg),
           age_miss = as.integer(is.na(age_y)), wt_miss = as.integer(is.na(wt_kg)))]
cov[, year := as.integer(substr(qtr_event, 1, 4))]
cov[, year_ctr := year - mean(year, na.rm = TRUE)]
cov[, reporter_group := factor(ifelse(reporter_occ %in% c("MD","PH","HP"), "health",
                                ifelse(reporter_occ == "UNK", "unknown", "other")),
                                levels = c("other","health","unknown"))]
top_ctry <- cov[, .(n = .N), by = country][order(-n)][1:15, country]
cov[, country_g := factor(ifelse(country %in% top_ctry, country, "OTHER"))]
cov[, sex := factor(sex, levels = c("F","M","UNK"))]
cov <- merge(cov, indi, by = "primaryid", all.x = TRUE)
cov[is.na(indi_group), indi_group := "unknown"]
cov[, indi_group := factor(indi_group)]
cov <- merge(cov, med, by = "primaryid", all.x = TRUE)
med_vars <- c("ici","platinum","gemcitabine","corticosteroid","diabetes","nephrotoxic","volume_loss")
for (v in med_vars) cov[is.na(get(v)), (v) := 0L]
cov_cols <- c("primaryid","age_imp","wt_imp","age_miss","wt_miss","sex","reporter_group",
              "country_g","year_ctr","indi_group", med_vars)
setkey(cov, primaryid)

ids <- demo_win2$primaryid
drug2 <- unique(drug[primaryid %in% ids, .(primaryid, drug_key)])
reac2 <- unique(reac_clean[primaryid %in% ids, .(primaryid, pt_key)])
drug_n2 <- drug2[, .(total = uniqueN(primaryid)), by = drug_key]
tier2 <- drug_n2[total >= 100, drug_key]
pts <- c("acute kidney injury", "hyperglycaemia")
seeds <- 20261201:(20261201 + 49)

res50 <- list()
for (seed in seeds) {
  set.seed(seed)
  for (p in pts) {
    case_ids <- unique(reac2[pt_key == p, primaryid])
    ctrl_pool <- setdiff(ids, case_ids)
    ctrl_ids <- sample(ctrl_pool, min(length(ctrl_pool), 20000L))
    samp <- data.table(primaryid = c(case_ids, ctrl_ids),
                       y = c(rep(1L, length(case_ids)), rep(0L, length(ctrl_ids))))
    base <- merge(samp, cov[, ..cov_cols], by = "primaryid", all.x = FALSE, sort = FALSE)
    for (k in tier2) {
      ex <- unique(drug2[drug_key == k, primaryid])
      base[, exposed := as.integer(primaryid %in% ex)]
      n_exp <- sum(base$exposed[base$y == 1])
      if (n_exp < 10) next
      fml <- as.formula(paste("y ~ exposed +", paste(setdiff(cov_cols, "primaryid"), collapse = " + ")))
      fit <- suppressWarnings(glm(fml, data = base, family = binomial()))
      co <- summary(fit)$coefficients
      est <- exp(co["exposed","Estimate"])
      res50[[length(res50) + 1]] <- data.table(
        seed = seed, pt_key = p, drug_key = k, n_exposed_cases = n_exp,
        aror = est, aror_lci = exp(co["exposed","Estimate"] - 1.96*co["exposed","Std. Error"]),
        aror_uci = exp(co["exposed","Estimate"] + 1.96*co["exposed","Std. Error"]),
        aror_p = co["exposed","Pr(>|z|)"])
    }
  }
}
raw50 <- rbindlist(res50)
fwrite(raw50, file.path(OUT, "all_adc_adjusted_pt_repeated50.csv"))
summ50 <- raw50[, .(n_draws = .N, n_converged = sum(is.finite(aror)),
                    aror_median = median(aror, na.rm = TRUE),
                    aror_iqr_l = quantile(aror, 0.25, na.rm = TRUE),
                    aror_iqr_u = quantile(aror, 0.75, na.rm = TRUE),
                    aror_min = min(aror, na.rm = TRUE),
                    aror_max = max(aror, na.rm = TRUE)),
                by = .(pt_key, drug_key)]
fwrite(summ50, file.path(OUT, "adjusted_50draws_summary.csv"))
print(summ50)

cat("\n== 全部完成 ==\n")
