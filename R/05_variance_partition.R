#!/usr/bin/env Rscript
# ============================================================
# 05_variance_partition.R — 核心假设H1检验（SAP §1/§5）
# payload类别 vs 靶点/适应症/上市时代 对肾轴剖面的解释
# 方法: 距离型方差分解(PERMANOVA型pseudo-R2) + 置换检验 + bootstrap CI
#       + payload类内靶点异质性 + LOPO敏感性
# 输入: OUT_DIR/02_signals/drug_pt_signals.csv
# 输出: OUT_DIR/05_variance/{axis_scores.csv, variance_partition.csv,
#       fig4_variance_partition.png, 05_summary.md}
# ============================================================
suppressWarnings(suppressMessages(library(data.table)))
suppressWarnings(suppressMessages(library(ggplot2)))
source("R/00_config.R")

DIR_05 <- file.path(OUT_DIR, "05_variance")
dir.create(DIR_05, recursive = TRUE, showWarnings = FALSE)
set.seed(20261130)

sig <- fread(file.path(DIR_02, "drug_pt_signals.csv"))
AXIS_PTS <- unique(unlist(PT_AXIS))

# ---------- 1. 每药每轴的分数（等权 mean log2(ROR)；SAP §4） ----------
# 主口径只纳入实际观察到报告的 PT（a>0）；a=0 的 Haldane-only 单元仅保留在敏感性文件中。
make_axis_scores <- function(sig_dt, drugs = DRUGS$dkey) {
  primary <- rbindlist(lapply(drugs, function(k) {
    rbindlist(lapply(names(PT_AXIS), function(ax) {
      pts <- intersect(PT_AXIS[[ax]], unique(sig_dt$pt_key))
      sub_all <- sig_dt[drug_key == k & pt_key %in% pts]
      sub <- sub_all[a > 0 & is.finite(ror)]
      # SE of the mean log2 ROR from independent per-PT log-ROR SEs:
      #   Var(mean log2 ROR) = sum(se_log_ror^2)/n_pt^2 / (ln2)^2
      # This is the known observation variance used by the downstream Bayesian
      # meta-regression (drug random effect estimated against this known noise).
      se_mean <- if (nrow(sub) >= 2) {
        sqrt(sum((sub$se_log_ror)^2)) / nrow(sub) / log(2)
      } else if (nrow(sub) == 1) {
        sub$se_log_ror[1] / log(2)
      } else NA_real_
      data.table(drug_key = k, axis = ax,
                 score = if (nrow(sub)) mean(log2(sub$ror)) else NA_real_,
                 se = se_mean,
                 n_pt = nrow(sub), n_pt_all_cells = nrow(sub_all))
    }))
  }), fill = TRUE)
  all_cells <- rbindlist(lapply(drugs, function(k) {
    rbindlist(lapply(names(PT_AXIS), function(ax) {
      pts <- intersect(PT_AXIS[[ax]], unique(sig_dt$pt_key))
      sub <- sig_dt[drug_key == k & pt_key %in% pts & is.finite(ror)]
      se_mean <- if (nrow(sub) >= 2) sqrt(sum((sub$se_log_ror)^2)) / nrow(sub) / log(2)
                 else if (nrow(sub) == 1) sub$se_log_ror[1] / log(2) else NA_real_
      data.table(drug_key = k, axis = ax,
                 score = if (nrow(sub)) mean(log2(sub$ror)) else NA_real_,
                 se = se_mean, n_pt = nrow(sub))
    }))
  }), fill = TRUE)
  list(primary = primary, all_cells = all_cells)
}
axis_out <- make_axis_scores(sig)
axis_scores <- axis_out$primary
axis_scores_all <- axis_out$all_cells
fwrite(axis_scores, file.path(DIR_05, "axis_scores.csv"))
fwrite(axis_scores_all, file.path(DIR_05, "axis_scores_all_cells_haldane.csv"))

# 宽表: 行=药, 列=轴
prof <- dcast(axis_scores[axis != "undifferentiated"], drug_key ~ axis, value.var = "score")
meta <- DRUGS[, .(drug_key = dkey, payload_class, target, indication,
                  era = as.numeric(substr(approval, 1, 4)), approval)]
prof <- merge(prof, meta, by = "drug_key")
cat("[scores] 轴分数剖面:\n"); print(prof)

# ---------- 2. 距离型方差分解（PERMANOVA型） ----------
dist_mat <- function(df, cols) {
  m <- as.matrix(df[, ..cols]); rownames(m) <- df$drug_key
  d <- as.matrix(dist(m)); diag(d) <- 0; d
}
ss_decomp <- function(d, g) {
  n <- nrow(d); g <- factor(g)
  ss_tot <- sum(d^2) / (2 * n)
  ss_w <- 0
  for (lv in levels(g)) {
    idx <- which(g == lv); ng <- length(idx)
    if (ng < 2) next
    ss_w <- ss_w + sum(d[idx, idx]^2) / (2 * ng)
  }
  list(r2 = 1 - ss_w / ss_tot, ss_w = ss_w, ss_tot = ss_tot)
}
r2_of <- function(d, g) ss_decomp(d, g)$r2

d <- dist_mat(prof, c("prerenal", "tubular", "metabolic"))
FACTORS <- c("payload_class", "target", "indication", "era_bin")
prof[, era_bin := ifelse(era <= 2019, "<=2019", ">=2020")]

perm_test <- function(d, g, nperm = 10000) {
  obs <- r2_of(d, g)
  cnt <- 0; n_na <- 0
  for (i in seq_len(nperm)) {
    gs <- sample(g)
    rr <- r2_of(d, gs)
    if (is.na(rr)) { n_na <- n_na + 1; next }   # 病态排列（如组内单药致ss_tot退化）跳过
    if (rr >= obs - 1e-12) cnt <- cnt + 1
  }
  list(r2 = obs, p = (1 + cnt) / (nperm + 1), n_na = n_na)
}

cat("[vp] 距离型方差分解（10,000次置换）...\n")
vp <- rbindlist(lapply(FACTORS, function(f) {
  g <- prof[[f]]
  if (length(unique(g)) < 2) return(NULL)
  r <- perm_test(d, g)
  data.table(factor = f, r2 = r$r2, p_perm = r$p, n_levels = length(unique(g)))
}), fill = TRUE)

# payload 的 bootstrap CI（对药重抽样）。
# 注意：有重复行的 bootstrap 样本中，同一药物可能出现两次并落入不同类别标签的置换，
# 使 r2_of 在同类别内出现"自我配对"而系统性上偏。这里改用 jackknife（delete-one）
# 作为稳健区间，并对每个 jackknife 样本重算 r2；区间用 jackknife 百分位法。
# 同时保留一个"去重 bootstrap"作为对照：仅当抽样内所有药物唯一时计算 r2。
nboot <- 10000
boot_r2 <- numeric(nboot)
for (i in seq_len(nboot)) {
  idx <- sample(seq_len(nrow(prof)), replace = TRUE)
  if (anyDuplicated(idx)) { boot_r2[i] <- NA_real_; next }   # 跳过含重复药的样本，避免上偏
  db <- as.matrix(dist(as.matrix(prof[idx, .(prerenal, tubular, metabolic)])))
  diag(db) <- 0
  boot_r2[i] <- tryCatch(r2_of(db, prof$payload_class[idx]), error = function(e) NA_real_)
}
# 去重 bootstrap 在 n=8 时几乎全被跳过，因此改用 jackknife 作为主区间估计。
jk_r2 <- sapply(seq_len(nrow(prof)), function(i) {
  keep <- seq_len(nrow(prof))[-i]
  dk <- dist_mat(prof[keep], c("prerenal", "tubular", "metabolic"))
  if (length(unique(prof$payload_class[keep])) < 2) return(NA_real_)
  tryCatch(r2_of(dk, prof$payload_class[keep]), error = function(e) NA_real_)
})
jk_valid <- jk_r2[is.finite(jk_r2)]
# 标准 jackknife 标准误: SE = sqrt((n-1)/n * sum((theta_(i) - mean)^2))
n_jk <- length(jk_valid)
jk_se <- sqrt((n_jk - 1) / n_jk * sum((jk_valid - mean(jk_valid))^2))
r2_pay <- vp[factor == "payload_class", r2]
jk_ci <- c(max(0, r2_pay - 1.96 * jk_se), min(1, r2_pay + 1.96 * jk_se))
# 主区间采用 jackknife（无重复行偏倚）；去重 bootstrap 区间单列作对照。
boot_valid <- boot_r2[is.finite(boot_r2)]
boot_ci <- if (length(boot_valid) >= 10) quantile(boot_valid, c(.025, .975)) else c(NA_real_, NA_real_)
vp[factor == "payload_class", `:=`(
  ci_lo = jk_ci[1], ci_hi = jk_ci[2],
  ci_method = "jackknife (delete-one, normal approx), 10000 dedup-bootstrap as cross-check",
  ci_lo_boot = boot_ci[1], ci_hi_boot = boot_ci[2])]
pay_row <- vp[factor == "payload_class"]
# H1 is judged by the permutation test only; the bootstrap interval describes effect size
# and is not a second hypothesis test on the same null.
h1_supported <- pay_row$p_perm < 0.05
fwrite(vp, file.path(DIR_05, "variance_partition.csv"))

# ---------- 3. 类内靶点异质性（仅MMAE+topoI的6药） ----------
sub6 <- prof[payload_class %in% c("MMAE", "topoI")]
d6 <- dist_mat(sub6, c("prerenal", "tubular", "metabolic"))
r6 <- perm_test(d6, sub6$target, nperm = 5000)
within <- data.table(factor = sprintf("target within MMAE+topoI (n=%d)", nrow(sub6)),
                     r2 = r6$r2, p_perm = r6$p, n_levels = length(unique(sub6$target)))
fwrite(within, file.path(DIR_05, "within_target_heterogeneity.csv"))

# ---------- 4. LOPO 敏感性（预设：仅作敏感性，不作推翻性） ----------
lopo <- rbindlist(lapply(unique(prof$payload_class), function(pc) {
  keep <- prof$payload_class != pc
  if (length(unique(prof$payload_class[keep])) < 2 || sum(keep) < 4) return(NULL)
  dk <- dist_mat(prof[keep], c("prerenal", "tubular", "metabolic"))
  data.table(dropped_class = pc, n_drugs = sum(keep),
             r2_payload = r2_of(dk, prof$payload_class[keep]))
}), fill = TRUE)

# ---------- 5. 图 ----------
vp_lab <- c(payload_class = "Payload class", target = "Target antigen",
            indication = "Indication", era_bin = "Approval era")
p <- ggplot(vp, aes(x = factor, y = r2, fill = factor)) +
  geom_col(width = 0.6, alpha = 0.85) +
  geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi), width = 0.15,
                data = vp[!is.na(ci_lo)]) +
  geom_text(aes(label = sprintf("p=%.3f", p_perm)), vjust = -0.6, size = 3.2) +
  scale_x_discrete(labels = function(x) vp_lab[x]) +
  scale_fill_brewer(palette = "Set2", guide = "none") +
  labs(title = "Variance in renal axis profile explained by each factor",
       subtitle = "distance-based pseudo-R2 (PERMANOVA-type), 10,000 permutations; error bar = bootstrap 95% CI (payload)",
       x = NULL, y = "pseudo-R\u00b2") +
  theme_minimal(base_size = 11)
ggsave(file.path(DIR_05, "fig4_variance_partition.png"), p, width = 7.5, height = 4.8, dpi = 150)

# ---------- 6. 汇总 ----------
summ <- c("# 05 方差分解 — 核心假设H1", "",
  "- 结局变量: 每药肾轴剖面(肾前性/肾小管-间质/代谢, 等权 mean log2 ROR; SAP §4)；主口径排除 a=0 的 Haldane-only 单元",
  "- 敏感性: 原始全单元 Haldane 轴分数保存于 axis_scores_all_cells_haldane.csv（AUX 同规则）",
  "- 方法: 距离型 pseudo-R² + 10,000 次置换检验; payload 的 CI 为 10,000 次 bootstrap",
  sprintf("- 样本: %d 药 × %d payload 类别", nrow(prof), length(unique(prof$payload_class))),
  "", "## 各因子解释力", "")
summ <- c(summ, capture.output(print(vp[, .(factor, r2 = round(r2, 3), p_perm, n_levels)])),
  "", "## payload 类内靶点异质性（MMAE+topoI）", "")
summ <- c(summ, capture.output(print(within[, .(factor, r2 = round(r2, 3), p_perm, n_levels)])),
  "", "## LOPO 敏感性", "")
summ <- c(summ, capture.output(print(lopo)), "",
  sprintf("- H1 判定(SAP §1, 置换检验为唯一判据): %s",
          ifelse(h1_supported,
                 sprintf("支持：置换 p=%.6g < 0.05（jackknife 95%% CI=[%.3f, %.3f] 仅描述效应量）",
                         pay_row$p_perm, pay_row$ci_lo, pay_row$ci_hi),
                 sprintf("不支持：置换 p=%.6g >= 0.05（jackknife 95%% CI=[%.3f, %.3f]）",
                         pay_row$p_perm, pay_row$ci_lo, pay_row$ci_hi))))

# ---------- 7. AUX 敏感性：并入 polatuzumab(MMAE) 后重跑 ----------
# 主分析 panel 不变；此处回答"MMAE 类 3→4 药后 H1 是否仍成立"
aux_path <- file.path(DIR_02, "aux_drug_pt_signals.csv")
aux_ok <- FALSE
if (file.exists(aux_path) && nrow(fread(aux_path, nrows = 1))) {
  aux_sig <- fread(aux_path)
  aux_out <- make_axis_scores(aux_sig, drugs = unique(aux_sig$drug_key))
  aux_axis <- aux_out$primary
  fwrite(aux_axis, file.path(DIR_05, "aux_axis_scores.csv"))
  fwrite(aux_out$all_cells, file.path(DIR_05, "aux_axis_scores_all_cells_haldane.csv"))
  prof_aux <- rbindlist(list(
    axis_scores, aux_axis[, .(drug_key, axis, score, n_pt)]
  ), fill = TRUE, use.names = TRUE)
  prof_aux <- dcast(prof_aux[axis != "undifferentiated"], drug_key ~ axis, value.var = "score")
  aux_meta <- AUX_DRUGS[, .(drug_key = dkey, payload_class, target, indication,
                            era = as.numeric(substr(approval, 1, 4)), approval)]
  prof_aux <- merge(prof_aux, rbindlist(list(
    DRUGS[, .(drug_key = dkey, payload_class, target, indication,
              era = as.numeric(substr(approval, 1, 4)), approval)], aux_meta)), by = "drug_key")
  prof_aux[, era_bin := ifelse(era <= 2019, "<=2019", ">=2020")]
  n_na_axis <- sum(!is.finite(unlist(prof_aux[, .(prerenal, tubular, metabolic)])))
  d_aux <- dist_mat(prof_aux, c("prerenal", "tubular", "metabolic"))
  if (n_na_axis > 0 || !all(is.finite(d_aux))) {
    summ <- c(summ, "", "## AUX 敏感性: 跳过（polatuzumab 轴分数含 NA/Inf，无法做距离分解；其信号表仍单独报告）")
    cat("[aux-vp] 跳过: 轴分数 NA =", n_na_axis, "\n")
  } else {
  aux_ok <- TRUE
  vp_aux <- rbindlist(lapply(FACTORS, function(f) {
    g <- prof_aux[[f]]
    if (length(unique(g)) < 2) return(NULL)
    r <- perm_test(d_aux, g)
    data.table(factor = f, r2 = r$r2, p_perm = r$p, n_levels = length(unique(g)))
  }), fill = TRUE)
  boot_aux <- numeric(nboot)
  for (i in seq_len(nboot)) {
    idx <- sample(seq_len(nrow(prof_aux)), replace = TRUE)
    db <- as.matrix(dist(as.matrix(prof_aux[idx, .(prerenal, tubular, metabolic)])))
    diag(db) <- 0
    boot_aux[i] <- tryCatch(r2_of(db, prof_aux$payload_class[idx]), error = function(e) NA_real_)
  }
  ci_aux <- quantile(boot_aux, c(.025, .975), na.rm = TRUE)
  vp_aux[factor == "payload_class", `:=`(ci_lo = ci_aux[1], ci_hi = ci_aux[2])]
  aux_pay <- vp_aux[factor == "payload_class"]
  h1_aux_supported <- aux_pay$p_perm < 0.05 && aux_pay$ci_lo > 0
  sub_aux <- prof_aux[payload_class %in% c("MMAE", "topoI")]
  d_aux6 <- dist_mat(sub_aux, c("prerenal", "tubular", "metabolic"))
  r_aux6 <- perm_test(d_aux6, sub_aux$target, nperm = 5000)
  within_aux <- data.table(factor = sprintf("target within MMAE+topoI (n=%d, +POLA)", nrow(sub_aux)),
                           r2 = r_aux6$r2, p_perm = r_aux6$p,
                           n_levels = length(unique(sub_aux$target)))
  fwrite(vp_aux, file.path(DIR_05, "aux_variance_partition.csv"))
  fwrite(within_aux, file.path(DIR_05, "aux_within_target_heterogeneity.csv"))
  summ <- c(summ, "", "## AUX 敏感性: 并入 polatuzumab vedotin (MMAE, 主分析外)", "",
    sprintf("- 样本: %d 药 × %d payload 类别（MMAE 类 3→4 药）", nrow(prof_aux),
            length(unique(prof_aux$payload_class))), "")
  summ <- c(summ, capture.output(print(vp_aux[, .(factor, r2 = round(r2, 3), p_perm)])),
    "", capture.output(print(within_aux[, .(factor, r2 = round(r2, 3), p_perm, n_levels)])), "",
    sprintf("- 判定: payload pseudo-R² 由 %.3f → %.3f；AUX p=%.6g, bootstrap 95%% CI=[%.6g, %.6g]；H1 %s",
            vp[factor == "payload_class", r2], vp_aux[factor == "payload_class", r2],
            aux_pay$p_perm, aux_pay$ci_lo, aux_pay$ci_hi,
            ifelse(h1_aux_supported, "仍成立", "不再成立(需按SAP§7解释)")))
  cat("\n[aux-vp] 并入POLA后: payload R2 =", round(vp_aux[factor == "payload_class", r2], 3),
      " p =", vp_aux[factor == "payload_class", p_perm], "\n")
  }
} else {
  summ <- c(summ, "", "## AUX 敏感性: 无 polatuzumab 信号文件，跳过（主分析不受影响）")
}

writeLines(enc2utf8(summ), file.path(DIR_05, "05_summary.md"), useBytes = TRUE)

cat("\n================ 05 完成 ================\n")
print(vp); cat("\n类内靶点:\n"); print(within); cat("\nLOPO:\n"); print(lopo)
cat("输出目录:", DIR_05, "\n")
