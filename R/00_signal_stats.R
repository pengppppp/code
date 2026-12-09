# ============================================================
# 00_signal_stats.R — Standard disproportionality statistics
# Shared by 02_counts_signals.R and 04_jader_replication.R so that
# BCPNN IC025 uses one identical, published implementation everywhere.
#
# References:
#   Bate A et al. (1998) Bayesian confidence propagation neural network.
#   Norén GN et al. (2006) Empirical Bayes versus frequentist methods.
#   DuMouchel W (1999) Bayesian data mining in large frequency tables.
# ============================================================

# Standard BCPNN Information Component with full Bayesian variance.
# Uses the UMC weak-information prior: alpha1=beta1=alpha=beta=gamma11=0.5.
# IC025 = E(IC) - 2*sqrt(V(IC))   (NOT a delta-method approximation of log-ROR).
bcpnn_ic <- function(a, b, c, d) {
  N <- a + b + c + d
  alpha1 <- 0.5; beta1 <- 0.5; alpha <- 0.5; beta <- 0.5; gamma11 <- 0.5
  den_ab <- a + b + alpha1
  den_ac <- a + c + beta1
  gamma <- gamma11 * (N + alpha) * (N + beta) / (den_ab * den_ac)
  EIC <- log2((a + gamma11) * (N + alpha) * (N + beta) /
              ((N + gamma) * den_ab * den_ac))
  VIC <- (1 / log(2)^2) * (
    (N - a + gamma - gamma11) / ((a + gamma11) * (1 + N + gamma)) +
    (N - (a + b) + alpha - alpha1) / (den_ab * (1 + N + alpha)) +
    (N - (a + c) + beta - beta1) / (den_ac * (1 + N + beta))
  )
  list(ic_point = log2(a * N / ((a + b) * (a + c))),
       ic_e     = EIC,
       ic_var   = VIC,
       ic025    = EIC - 2 * sqrt(VIC),
       ic975    = EIC + 2 * sqrt(VIC))
}

# Apply BCPNN to a data.table with raw (un-Haldane-corrected) counts a,b,c,d.
# Adds ic (point, NA when a==0), ic_e, ic_var, ic025, ic975, and ic_lci (alias of ic025).
add_bcpnn <- function(dt) {
  stopifnot(all(c("a", "b", "c", "d") %in% names(dt)))
  aa <- as.numeric(dt$a); bb <- as.numeric(dt$b)
  cc <- as.numeric(dt$c); dd <- as.numeric(dt$d)
  res <- bcpnn_ic(aa, bb, cc, dd)
  dt[, `:=`(ic_e = res$ic_e, ic_var = res$ic_var,
            ic025 = res$ic025, ic975 = res$ic975)]
  icp <- res$ic_point
  icp[!is.finite(icp)] <- NA_real_
  dt[, ic := icp]
  dt[, ic_lci := ic025]
  invisible(dt)
}
