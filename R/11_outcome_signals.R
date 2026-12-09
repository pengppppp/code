#!/usr/bin/env Rscript
# ============================================================
# 11_outcome_signals.R — 死亡/严重结局层（临床意义）
# 对每个药×PT 计算：DE（死亡）/LT（危及生命）/HO（住院）/serious_any 的
#   ① 结局内 ROR（该药在该结局报告中占比 vs 背景）
#   ② 该药暴露者中的粗结局发生率
#   ③ 肾 PT 报告者的死亡 ROR（药物×肾PT×死亡 三层）
# 输入: 01_clean/{demo_clean,drug_clean,reac_clean,outc_clean}.rds
# 输出: 11_outcome/{outcome_signals.csv, renal_death.csv, 11_summary.md}
# ============================================================
suppressWarnings(suppressMessages({library(data.table); library(bit64)}))
source("R/00_config.R")
DIR_11 <- file.path(OUT_DIR, "11_outcome"); dir.create(DIR_11, recursive = TRUE, showWarnings = FALSE)

demo <- readRDS(file.path(DIR_01, "demo_clean.rds"))
drug <- readRDS(file.path(DIR_01, "drug_clean.rds"))
reac <- readRDS(file.path(DIR_01, "reac_clean.rds"))
outc <- readRDS(file.path(DIR_01, "outc_clean.rds"))
for (.nm in c("demo","drug","reac","outc")) {
  .tb <- get(.nm); .tb[, primaryid := as.character(primaryid)]; assign(.nm, .tb)
}
demo <- demo[grepl("^[0-9]{4}Q[1-4]$", qtr_event) & qtr_event >= START_QUARTER]
ids <- demo$primaryid; N <- length(ids)
drug <- drug[primaryid %in% ids & role_cod %in% ROLE_SET, .(primaryid, drug_key)]
drug <- unique(drug[, .(primaryid, drug_key)])
reac <- unique(reac[primaryid %in% ids, .(primaryid, pt_key)])
outc <- outc[primaryid %in% ids]
cat(sprintf("[base] N=%d, 目标药报告=%d, 结局表覆盖=%d\n", N, uniqueN(drug$primaryid), nrow(outc)))

ENDS <- c("outc_DE","outc_LT","outc_HO","serious_any")
END_LAB <- c(outc_DE = "死亡", outc_LT = "危及生命", outc_HO = "住院", serious_any = "任一严重结局")

# ---------- 1. 药物 × 结局 ROR ----------
res <- list()
for (e in ENDS) {
  ep <- outc[get(e) == 1, primaryid]
  n_e <- length(ep)
  for (k in DRUGS$dkey) {
    dp <- drug[drug_key == k, primaryid]
    a <- length(intersect(dp, ep)); b <- length(dp) - a
    c <- n_e - a; d <- N - a - b - c
    a2 <- a + 0.5; b2 <- b + 0.5; c2 <- c + 0.5; d2 <- d + 0.5
    ror <- (a2 * d2) / (b2 * c2)
    se <- sqrt(1/a2 + 1/b2 + 1/c2 + 1/d2)
    res[[length(res)+1]] <- data.table(
      drug_key = k, outcome = END_LAB[[e]], outcome_code = e,
      n_exposed = length(dp), n_outcome = n_e, a = a, b = b, c = c, d = d,
      ror = ror, ror_lci = exp(log(ror) - 1.96*se), ror_uci = exp(log(ror) + 1.96*se),
      crude_rate = a / length(dp))
  }
}
out_sig <- rbindlist(res)
fwrite(out_sig, file.path(DIR_11, "outcome_signals.csv"))

# ---------- 2. 药物 × 肾PT × 死亡（三层） ----------
RENAL_PTS <- unique(c(PT_RENAL_CORE, "hyperglycaemia", "hypophosphataemia", "hypokalaemia"))
death_ids <- outc[outc_DE == 1, primaryid]
res2 <- list()
for (k in DRUGS$dkey) {
  dp <- drug[drug_key == k, primaryid]
  for (p in RENAL_PTS) {
    pp <- reac[pt_key == p, primaryid]
    both <- intersect(dp, pp)
    if (length(both) < 3) next
    a <- length(intersect(both, death_ids))
    # 在同一 PT 报告者内比较该药与非该药报告的死亡编码：
    # a=该药+PT+死亡, b=该药+PT+非死亡,
    # c=非该药+PT+死亡, d=非该药+PT+非死亡。
    # 原实现把“PT 非该药全部报告”和“该药非 PT 死亡”混入四格表，
    # 估计的不是 PT 内死亡关联，已修正。
    b <- length(both) - a
    other_pt <- setdiff(pp, dp)
    c <- length(intersect(other_pt, death_ids))
    d <- length(other_pt) - c
    a2 <- a+0.5; b2 <- b+0.5; c2 <- c+0.5; d2 <- d+0.5
    ror <- (a2*d2)/(b2*c2); se <- sqrt(1/a2+1/b2+1/c2+1/d2)
    res2[[length(res2)+1]] <- data.table(drug_key = k, pt_key = p,
      n_drug_pt = length(both), n_death_in_pair = a,
      death_rate_in_pair = a / length(both),
      death_ror_vs_other_drugs_in_pt = ror,
      ror_lci = exp(log(ror)-1.96*se), ror_uci = exp(log(ror)+1.96*se))
  }
}
renal_death <- rbindlist(res2)
fwrite(renal_death, file.path(DIR_11, "renal_death.csv"))

# ---------- 3. 摘要 ----------
tab <- out_sig[, .(drug_key, outcome, a, n_exposed, ror, ror_lci, crude_rate)]
tab <- tab[order(outcome, -ror)]
rd <- renal_death[n_death_in_pair > 0][order(-n_death_in_pair), .(drug_key, pt_key, n_drug_pt,
                                                      n_death_in_pair, death_rate_in_pair,
                                                      death_ror_vs_other_drugs_in_pt)][1:20]
lines <- c("# 11 死亡与严重结局 — 结果摘要", "",
  sprintf("- N=%d；死亡报告 %d；危及生命 %d；住院 %d", N,
          outc[outc_DE==1, .N], outc[outc_LT==1, .N], outc[outc_HO==1, .N]),
  "", "## 药物 × 结局 ROR", "")
lines <- c(lines, capture.output(print(tab, row.names = FALSE)), "",
  "## 肾 PT 报告者的死亡信号（前 20）", "")
lines <- c(lines, capture.output(print(rd, row.names = FALSE)), "",
  "## 解释边界", "",
  "- FAERS 死亡报告受 reporter bias 与因果归因限制；ROR 是报告比例失衡，不是死亡风险比。",
  "- 药物×肾PT×死亡三层分析用于识别'有肾信号且死亡报告富集'的组合，不作因果推断。")
con <- file(file.path(DIR_11, "11_summary.md"), open = "wb")
writeLines(enc2utf8(lines), con, useBytes = TRUE); close(con)
cat(paste(lines, collapse = "\n"), "\n")
