#!/usr/bin/env Rscript
# ============================================================
# 24_evalue_qba.R — E-value 与兼容性约束的定量偏倚分析
# E-value 仅用于 drug-PT ROR；不把轴分数或相关系数当作 RR。
# QBA 处理暴露/结局错分：
#   O = Mx T My^T；由观测2x2表反解真实表并重算 OR。
#   由于 FAERS 没有验证子研究，偏倚参数不作为经验分布，
#   而是在与观测表相容的范围内做透明 stress-test。
# 方法依据：Lash et al. 2014 IJE；Newcomer et al. 2019 JAMIA；
#   Johnson et al. 2014 Epidemiology；Yland et al. 2022 AJE。
# ============================================================
suppressWarnings(suppressMessages(library(data.table)))
OUT <- Sys.getenv("FAERS_OUT", "output")
DIR <- file.path(OUT, "24_evalue_qba")
dir.create(DIR, recursive = TRUE, showWarnings = FALSE)
set.seed(20261201)

# ---- E-value ----
evalue_rr <- function(rr, lci = NULL) {
  ev <- function(x) if (x >= 1) x + sqrt(x * (x - 1)) else 1
  if (!is.null(lci)) {
    if (lci > 1) return(c(est = ev(rr), bound = ev(lci)))
    return(c(est = ev(rr), bound = 1))
  }
  ev(rr)
}

sig <- fread(file.path(OUT, "02_signals", "drug_pt_signals.csv"))
key <- data.table(
  signal = c("EV hyperglycaemia","EV AKI","BV AKI","EV renal impairment"),
  drug_key = c("EV","EV","BV","EV"),
  pt_key = c("hyperglycaemia","acute kidney injury","acute kidney injury","renal impairment")
)
signals <- merge(key, sig, by = c("drug_key","pt_key"))
stopifnot(!anyNA(signals$ror), !anyNA(signals$a))
sig_res <- rbindlist(lapply(seq_len(nrow(signals)), function(i) {
  z <- signals[i]
  e1 <- evalue_rr(z$ror, z$ror_lci)
  e2 <- evalue_rr(sqrt(z$ror), sqrt(z$ror_lci))
  data.table(
    signal = z$signal, drug_key = z$drug_key, pt_key = z$pt_key,
    a = z$a, b = z$b, c = z$c, d = z$d,
    ROR = z$ror, ROR_lci = z$ror_lci,
    E_value_RR_as_ROR = round(e1["est"], 2),
    E_value_CI_RR_as_ROR = round(e1["bound"], 2),
    E_value_sqrt_scenario = round(e2["est"], 2),
    E_value_CI_sqrt_scenario = round(e2["bound"], 2)
  )
}))
fwrite(sig_res, file.path(DIR, "evalue_signals.csv"))
cat("[E-value] drug-PT signals:\n"); print(sig_res)

# ---- Misclassification matrices and exact compatibility bounds ----
misclass_matrix <- function(se, sp) {
  matrix(c(se, 1 - sp, 1 - se, sp), nrow = 2, byrow = TRUE)
}
observed_or <- function(a, b, c, d) {
  (as.numeric(a) * as.numeric(d)) / (as.numeric(b) * as.numeric(c))
}

# For exposure misclassification, each observed outcome column is corrected by
# inv(Mx). Non-negativity of both true exposure cells requires:
#   Se >= O11/(O11+O21), Se >= O12/(O12+O22)
#   Sp >= O21/(O11+O21), Sp >= O22/(O12+O22).
exposure_bounds <- function(O) {
  c(se_min = max(O[1,1] / (O[1,1] + O[2,1]),
                 O[1,2] / (O[1,2] + O[2,2]), 0),
    sp_min = max(O[2,1] / (O[1,1] + O[2,1]),
                 O[2,2] / (O[1,2] + O[2,2]), 0))
}
# For outcome misclassification, each observed exposure row is corrected by
# inv(My)^T. The analogous bounds are row-wise.
outcome_bounds <- function(O) {
  c(se_min = max(O[1,1] / (O[1,1] + O[1,2]),
                 O[2,1] / (O[2,1] + O[2,2]), 0),
    sp_min = max(O[1,2] / (O[1,1] + O[1,2]),
                 O[2,2] / (O[2,1] + O[2,2]), 0))
}
column_bounds <- function(x) {
  c(se_min = x[1] / sum(x), sp_min = x[2] / sum(x))
}
row_bounds <- function(x) column_bounds(x)

# Draw only from the feasible part of the rectangle. Se+Sp>1 is required for an
# invertible confusion matrix; conditional truncation avoids high rejection.
draw_feasible <- function(bounds) {
  se <- runif(1, bounds["se_min"], 1)
  sp_lo <- max(bounds["sp_min"], 1 - se + 1e-8)
  if (sp_lo >= 1) return(c(se = 1, sp = 1))
  sp <- runif(1, sp_lo, 1)
  c(se = se, sp = sp)
}

correct_exposure <- function(O, differential = FALSE) {
  if (!differential) {
    p <- draw_feasible(exposure_bounds(O))
    return(solve(misclass_matrix(p["se"], p["sp"]), O))
  }
  # Differential exposure misclassification by true outcome status.
  T <- matrix(NA_real_, nrow = 2, ncol = 2)
  for (j in 1:2) {
    p <- draw_feasible(column_bounds(O[,j]))
    T[,j] <- solve(misclass_matrix(p["se"], p["sp"]), O[,j])
  }
  T
}

correct_outcome <- function(O, differential = FALSE) {
  if (!differential) {
    p <- draw_feasible(outcome_bounds(O))
    return(O %*% solve(t(misclass_matrix(p["se"], p["sp"]))))
  }
  # Differential outcome misclassification by true exposure status.
  T <- matrix(NA_real_, nrow = 2, ncol = 2)
  for (i in 1:2) {
    p <- draw_feasible(row_bounds(O[i,]))
    T[i,] <- O[i,] %*% solve(t(misclass_matrix(p["se"], p["sp"])))
  }
  T
}

qba_one <- function(a, b, c, d, nsim = 50000, scenario = "combined_nondifferential") {
  O <- matrix(c(a, b, c, d), nrow = 2, byrow = TRUE)
  res <- rep(NA_real_, nsim)
  invalid <- rep(FALSE, nsim)
  b1 <- b2 <- NULL
  if (scenario %in% c("exposure_nondifferential","combined_nondifferential")) {
    b1 <- exposure_bounds(O)
  }
  if (scenario == "exposure_differential") {
    b1 <- column_bounds(O[,1]); b2 <- column_bounds(O[,2])
  }
  if (scenario == "outcome_nondifferential") {
    b1 <- outcome_bounds(O)
  }
  if (scenario == "outcome_differential") {
    b1 <- row_bounds(O[1,]); b2 <- row_bounds(O[2,])
  }
  if (scenario == "combined_nondifferential") b2 <- outcome_bounds(O)

  for (i in seq_len(nsim)) {
    if (scenario %in% c("exposure_nondifferential","exposure_differential")) {
      T_hat <- correct_exposure(O, differential = scenario == "exposure_differential")
    } else if (scenario == "outcome_nondifferential") {
      T_hat <- correct_outcome(O, differential = FALSE)
    } else if (scenario == "outcome_differential") {
      T_hat <- correct_outcome(O, differential = TRUE)
    } else {
      # Sequential correction with nested compatibility: first obtain a
      # non-negative exposure-corrected table, then draw outcome parameters
      # feasible for that table. This avoids conditioning on invalid cells.
      U <- correct_exposure(O, differential = FALSE)
      T_hat <- correct_outcome(U, differential = FALSE)
    }
    if (any(!is.finite(T_hat)) || any(T_hat <= 0)) {
      invalid[i] <- TRUE
      next
    }
    res[i] <- (T_hat[1,1] * T_hat[2,2]) / (T_hat[1,2] * T_hat[2,1])
  }
  ok <- !invalid & is.finite(res)
  if (!any(ok)) stop("No compatible QBA draws for scenario ", scenario)
  list(
    observed_or = observed_or(a,b,c,d),
    se_min_1 = if (is.null(b1)) NA_real_ else unname(b1["se_min"]),
    sp_min_1 = if (is.null(b1)) NA_real_ else unname(b1["sp_min"]),
    se_min_2 = if (is.null(b2)) NA_real_ else unname(b2["se_min"]),
    sp_min_2 = if (is.null(b2)) NA_real_ else unname(b2["sp_min"]),
    n_valid = sum(ok), p_invalid = mean(invalid),
    median = median(res[ok]), q2.5 = quantile(res[ok], 0.025),
    q97.5 = quantile(res[ok], 0.975), min = min(res[ok]), max = max(res[ok]),
    p_below_1 = mean(res[ok] < 1)
  )
}

qba_rows <- list()
scenarios <- c("exposure_nondifferential","exposure_differential",
               "outcome_nondifferential","outcome_differential",
               "combined_nondifferential")
for (i in seq_len(nrow(signals))) {
  z <- signals[i]
  for (sc in scenarios) {
    r <- qba_one(z$a, z$b, z$c, z$d, nsim = 50000, scenario = sc)
    qba_rows[[length(qba_rows) + 1L]] <- data.table(
      signal = z$signal, scenario = sc,
      observed_or = r$observed_or,
      se_min_1 = r$se_min_1, sp_min_1 = r$sp_min_1,
      se_min_2 = r$se_min_2, sp_min_2 = r$sp_min_2,
      n_valid = r$n_valid, p_invalid = r$p_invalid,
      median = r$median, q2.5 = r$q2.5, q97.5 = r$q97.5,
      min = r$min, max = r$max, p_below_1 = r$p_below_1
    )
  }
}
qba_res <- rbindlist(qba_rows)
fwrite(qba_res, file.path(DIR, "qba_results.csv"))
cat("\n[QBA] compatibility-restricted probabilistic sensitivity analysis:\n")
print(qba_res)

# Deterministic one-dimensional sensitivity surfaces for the non-differential
# single-bias scenarios. Invalid cells are omitted rather than imputed.
surface_rows <- list()
for (i in seq_len(nrow(signals))) {
  z <- signals[i]
  O <- matrix(c(z$a,z$b,z$c,z$d), nrow = 2, byrow = TRUE)
  for (sc in c("exposure","outcome")) {
    bd <- if (sc == "exposure") exposure_bounds(O) else outcome_bounds(O)
    for (se in seq(bd["se_min"], 1, length.out = 21)) {
      sp_lo <- max(bd["sp_min"], 1 - se + 1e-8)
      if (sp_lo >= 1) next
      for (sp in seq(sp_lo, 1, length.out = 101)) {
        if (sc == "exposure") {
          T_hat <- solve(misclass_matrix(se, sp), O)
        } else {
          T_hat <- O %*% solve(t(misclass_matrix(se, sp)))
        }
        if (any(!is.finite(T_hat)) || any(T_hat <= 0)) next
        surface_rows[[length(surface_rows)+1L]] <- data.table(
          signal=z$signal, scenario=sc, sensitivity=se, specificity=sp,
          corrected_or=(T_hat[1,1]*T_hat[2,2])/(T_hat[1,2]*T_hat[2,1]))
      }
    }
  }
}
surface <- rbindlist(surface_rows)
fwrite(surface, file.path(DIR, "qba_sensitivity_surface.csv"))

summ <- c("# 24 E-value 与定量偏倚分析", "",
  "## E-value (VanderWeele & Ding 2017)", "",
  capture.output(print(sig_res)), "",
  "注: 主场景按罕见结局用 ROR≈RR；另报 sqrt(ROR) 保守场景。轴分数/相关系数不计算 E-value。", "",
  "## QBA 兼容性约束的概率敏感性分析", "",
  "暴露与结局错分均报告非差分和差分 stress-test；参数在数据决定的可行域内条件均匀抽样。",
  "每次模拟由 O = Mx T My^T 反解真实2x2表并重算OR；Se+Sp>1 且所有反解cell必须为正。",
  "联合场景采用嵌套相容抽样：先校正暴露得到非负表，再按该表抽取可行的结局错分参数。",
  "由于没有FAERS验证子研究，这些分布是透明 stress-test，不是经验校准的后验。", "",
  capture.output(print(qba_res)), "",
  "se_min/sp_min = 保持所有反解cell非负所需的最低灵敏度/特异度；_1/_2 对应两个分层。",
  "p_below_1 = 相容模拟中调整后OR降至1以下的比例；p_invalid = 不相容模拟比例。")
con <- file(file.path(DIR, "24_summary.md"), open = "wb")
writeLines(enc2utf8(summ), con, useBytes = TRUE); close(con)
cat("\n==== 24 完成 ====\n")
