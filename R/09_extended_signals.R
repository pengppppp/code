#!/usr/bin/env Rscript
# ============================================================
# 09_extended_signals.R — 扩展比例失衡算法集（4+2 算法）
# 算法: ROR / PRR / BCPNN(IC025) / MGPS-EBGM / Yates-chi2 / Fisher
#       + BH-FDR + 算法间一致性计数 + 两两秩相关
# 输入: 02_signals/drug_pt_signals.csv
# 输出: 09_extended/{extended_signals.csv, algorithm_concordance.csv, 09_summary.md}
#
# MGPS: 使用 openEBGM 官方实现的 DuMouchel 两成分 Gamma 混合先验。
#   超参 α1,β1,α2,β2,P 由 autoHyper 对 squash 后的全表做最大似然估计；
#   Qn 为各单元来自第一成分的后验概率；
#   EBGM = exp(Qn·[ψ(α1+N)-log(β1+E)] + (1-Qn)·[ψ(α2+N)-log(β2+E)])；
#   EB05 = 混合后验的 5% 分位数（quantBisect 二分求解），不是单 Gamma 分位数。
# 信号判据: EB05 > 2（DuMouchel 惯例），a >= 3。
# ============================================================
suppressWarnings(suppressMessages({
  library(data.table)
  library(openEBGM)
}))
source("R/00_config.R")
DIR_09 <- file.path(OUT_DIR, "09_extended"); dir.create(DIR_09, recursive = TRUE, showWarnings = FALSE)

sig <- fread(file.path(DIR_02, "drug_pt_signals.csv"))
for (cc in c("a","b","c","d")) sig[, (cc) := as.numeric(get(cc))]
N <- unique(sig$a + sig$b + sig$c + sig$d)
if (length(N) != 1) stop("Non-unique N across signal table")
N <- as.numeric(N)

# ---------- 1. MGPS / EBGM — genuine DuMouchel two-component mixture (openEBGM) ----------
# We build the (N, E) table directly from the same 2x2 counts used for ROR/PRR/BCPNN:
#   N = a (observed count);  E = (a+b)(a+c)/N_total (expected under independence).
# This is exactly the quantity DuMouchel's Gamma-Poisson mixture models; openEBGM's
# processRaw is bypassed only because our data are already aggregated report counts.
cat("[MGPS] building N/E table ...\n")
proc <- data.table(
  var1 = sig$drug_key,
  var2 = sig$pt_key,
  N    = as.integer(sig$a),
  E    = as.numeric(sig$a + sig$b) * as.numeric(sig$a + sig$c) / N,
  RR   = as.numeric(sig$a) / (as.numeric(sig$a + sig$b) * as.numeric(sig$a + sig$c) / N)
)

# openEBGM hyperparameter estimation on the full unsquashed table.
# 576 drug-PT cells is small enough that squashData("not enough points") fails,
# so we call autoHyper with squashed=FALSE, zeroes=TRUE, N_star=NULL (the
# reference implementation's supported path for unsquashed tables containing zeros).
theta_init <- data.frame(
  alpha1 = c(0.5, 1.0, 0.2), beta1 = c(0.5, 1.0, 0.1),
  alpha2 = c(2.0, 3.0, 2.0), beta2 = c(2.0, 3.0, 4.0),
  p      = c(0.1, 0.2, 1/3)
)
cat("[MGPS] autoHyper (unsquashed, zeroes=TRUE) ...\n")
auto <- suppressWarnings(openEBGM::autoHyper(
  data = proc, theta_init = theta_init,
  squashed = FALSE, zeroes = TRUE, N_star = NULL))
theta_hat <- as.numeric(auto$estimates)
names(theta_hat) <- c("alpha1","beta1","alpha2","beta2","p")
cat(sprintf("[MGPS] hyperparams: alpha1=%.4f beta1=%.4f alpha2=%.4f beta2=%.4f P=%.4f\n",
            theta_hat[1], theta_hat[2], theta_hat[3], theta_hat[4], theta_hat[5]))

qn <- openEBGM::Qn(theta_hat, N = proc$N, E = proc$E)
ebgm <- openEBGM::ebgm(theta_hat, N = proc$N, E = proc$E, qn = qn, digits = 6)
eb05 <- openEBGM::quantBisect(5, N = proc$N, E = proc$E, theta_hat = theta_hat, qn = qn)
eb95 <- openEBGM::quantBisect(95, N = proc$N, E = proc$E, theta_hat = theta_hat, qn = qn)

sig[, `:=`(ebgm = as.numeric(ebgm), ebgm05 = as.numeric(eb05), ebgm95 = as.numeric(eb95),
           qn_mixture = as.numeric(qn))]
# Persist estimated hyperparameters for the methods section / reproducibility.
mgps_meta <- list(
  method = "DuMouchel two-component Gamma mixture via openEBGM::autoHyper",
  hyperparameters = as.list(theta_hat),
  n_cells = nrow(sig),
  qn_mean = mean(qn),
  ebgm05_threshold = 2
)
saveRDS(mgps_meta, file.path(DIR_09, "mgps_hyperparameters.rds"))
writeLines(jsonlite::toJSON(mgps_meta, auto_unbox = TRUE, digits = 6),
           file.path(DIR_09, "mgps_hyperparameters.json"))

# ---------- 2. Yates 校正卡方 ----------
sig[, `:=`(
  chi2_yates = (pmax(abs(a * d - b * c) - N / 2, 0))^2 * N /
               ((a + b) * (c + d) * (a + c) * (b + d)),
  p_yates = NA_real_
)]
sig[, p_yates := pchisq(chi2_yates, 1, lower.tail = FALSE)]

# ---------- 3. BH-FDR 校正 ----------
bh <- function(p) {
  p <- p[!is.na(p)]; n <- length(p)
  if (!n) return(numeric(0))
  o <- order(p); q <- pmin(1, p[o] * n / seq_len(n))
  q <- rev(cummin(rev(q))); out <- numeric(n); out[o] <- q; out
}
sig[, `:=`(q_fisher = bh(p_fisher), q_yates = bh(p_yates))]

# ---------- 4. 六算法信号判定与一致性计数 ----------
# BCPNN uses ic025 (already computed by 02 via standard E(IC)-2sqrt(V(IC))).
# MGPS uses EB05>2 (DuMouchel convention) with a>=3.
sig[, `:=`(
  sig_ror   = a >= 3 & ror_lci > 1,
  sig_prr   = a >= 3 & prr >= 2 & chi2 >= 4,
  sig_bcpnn = a >= 3 & ic025 > 0,
  sig_mgps  = a >= 3 & ebgm05 > 2,
  sig_fisher= a >= 3 & q_fisher < 0.05,
  sig_yates = a >= 3 & q_yates < 0.05
)]
alg_cols <- c("sig_ror","sig_prr","sig_bcpnn","sig_mgps","sig_fisher","sig_yates")
sig[, n_alg_pos := as.integer(rowSums(.SD)), .SDcols = alg_cols]
sig[, consensus := cut(n_alg_pos, breaks = c(-1, 0, 2, 4, 6),
                       labels = c("none","weak","moderate","strong"))]

# ---------- 5. 算法间秩相关 ----------
metric_cols <- c("ror","prr","ic","ebgm","chi2_yates")
m <- sig[a >= 3, ..metric_cols]
conc <- if (nrow(m) > 10) {
  as.data.table(t(outer(names(m), names(m), Vectorize(function(x, y)
    if (x == y) 1 else cor(m[[x]], m[[y]], method = "spearman", use = "pairwise.complete.obs")))))
} else data.table()
if (nrow(conc)) setnames(conc, names(m))

fwrite(sig, file.path(DIR_09, "extended_signals.csv"))
if (nrow(conc)) fwrite(conc, file.path(DIR_09, "algorithm_concordance.csv"))

# ---------- 6. 摘要 ----------
renal <- sig[pt_key %in% c("acute kidney injury","renal impairment","renal failure",
                           "tubulointerstitial nephritis","fanconi syndrome","nephropathy toxic",
                           "blood creatinine increased","hyperglycaemia","hypophosphataemia",
                           "hypokalaemia","diabetic ketoacidosis","dehydration")]
top <- renal[a >= 3][order(-n_alg_pos, -ror)][, .(drug_key, pt_key, a, ror, prr, ic, ic025, ebgm,
                                                   ebgm05, q_fisher, n_alg_pos, consensus)][1:30]
lines <- c(
  "# 09 扩展算法集 — 结果摘要", "",
  sprintf("- 药物×PT 组合 %d 个；有计数(a>=3) %d 个", nrow(sig), sum(sig$a >= 3)),
  sprintf("- MGPS 超参: alpha1=%.3f beta1=%.3f alpha2=%.3f beta2=%.3f P=%.3f (openEBGM::autoHyper)",
          theta_hat[1], theta_hat[2], theta_hat[3], theta_hat[4], theta_hat[5]),
  sprintf("- 算法数：6 种比例失衡指标（ROR/PRR/BCPNN-IC025/MGPS-EBGM/Yates-chi2/Fisher）+ 2 种 FDR 校正"),
  sprintf("- 六算法全阳性（6/6）组合：%d；强一致(5-6/6)：%d；不一致(1-2/6)：%d",
          sum(sig$n_alg_pos == 6), sum(sig$n_alg_pos >= 5), sum(sig$n_alg_pos %in% 1:2)),
  "", "## 肾 PT 中信号最强的前 30 个组合", ""
)
lines <- c(lines, capture.output(print(top, row.names = FALSE)))
lines <- c(lines, "", "## 说明", "",
  "BCPNN 采用标准 E(IC)-2sqrt(V(IC)) 的 IC025；MGPS 采用 DuMouchel 两成分 Gamma 混合先验，",
  "超参由 openEBGM::autoHyper 估计，EBGM 为混合后验几何均值，EB05 为混合后验 5% 分位数。",
  "六算法一致性计数用于识别稳健信号，避免单算法假阳性。")
con <- file(file.path(DIR_09, "09_summary.md"), open = "wb")
writeLines(enc2utf8(lines), con, useBytes = TRUE); close(con)
cat(paste(lines, collapse = "\n"), "\n")
