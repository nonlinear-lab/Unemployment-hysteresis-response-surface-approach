# =====================================================================
# CRITICAL VALUES OF FIVE UNIT ROOT TESTS WITH THE SAME AIC GRID SEARCH
# AS THE EMPIRICAL ANALYSIS (Table 3)  --  FAST VERSION
#
#   ADF and ARNN-ADF: lag length p
#   FADF:             frequency k and lag length p
#   ADF-SB:           break date T_B and lag length p
#   FADF-SB:          k, T_B and p
#   p = 1, ..., p_max, with p_max = int{12 (T/100)^(1/4)} (Schwert, 1989) = 17
#   k = 1, 2, 3;  T_B in [0.15T, 0.85T]
#
# Each simulated random walk is analysed exactly like the real data
# (same regressions, same AIC, same grid, same final model). Only the
# arithmetic is faster:
#   1. One decomposition gives the AIC of ALL lag lengths 1..p_max at once
#      (the lag models are nested), instead of p_max lm() calls.
#   2. For the break tests, each break date only adds two columns (pulse
#      and level shift) to the same regression. One QR decomposition per k
#      plus a few matrix products then gives the AIC of all lag lengths for
#      ALL break dates at once, instead of 17 x 301 lm() calls per k.
#   3. The final model is estimated with a QR decomposition, not lm().
#   4. Optional: replications run in parallel on several CPU cores.
# A check against the original lm() code is run before the simulation.
# =====================================================================

setwd("C:/R/arnn")
library(parallel)

# ---------------------------------------------------------------------
# PART 0: Settings
# ---------------------------------------------------------------------
quick_test    <- FALSE          # TRUE: 100 replications to check the code and the time
n_obs         <- 428            # sample size of the study
n_simulations <- if (quick_test) 100 else 25000
p_max         <- floor(12 * (n_obs / 100)^(1/4))   # Schwert (1989): 17 for T = 428
k_values      <- c(1, 2, 3)     # Fourier frequencies
trim          <- 0.15           # 15% trimming: TB in [0.15T, 0.85T]
percentiles   <- c(0.01, 0.05, 0.10)
tests_to_run  <- c("ADF", "FADF", "ADF_SB", "FADF_SB", "ARNN_ADF")

n_cores       <- max(1, detectCores() - 1)   # 1 = same random walks as the original code
block_size    <- 200            # replications per block (results are saved after each block)
check_with_lm <- TRUE           # compare with the original lm() code on 3 series first

out_file      <- "cv_aic_grid_tstats.csv"   # all simulated t-statistics (saved as it runs)

# ---------------------------------------------------------------------
# PART 1: Data Generating Process (DGP) for Unit Root Null Hypothesis
# ---------------------------------------------------------------------
simulate_unit_root_dgp <- function(n, rho = 1) {
  u <- rnorm(n, mean = 0, sd = 1)
  y <- numeric(n)
  y[1] <- u[1]
  for (t in 2:n) {
    y[t] <- rho * y[t-1] + u[t]
  }
  return(y)
}

# ---------------------------------------------------------------------
# PART 2: Fast grid search and final model
# ---------------------------------------------------------------------
# AIC of all lag lengths from a full regressor matrix X (QR; used for the
# tests without a break and as a fallback)
aic_qr <- function(X, y_dep, m, s, N) {
  qx <- qr(X)
  if (qx$rank < ncol(X) || any(qx$pivot != seq_len(ncol(X)))) {   # rare: lm() fallback
    return(sapply(seq_len(p_max), function(LL) {
      fit <- lm(y_dep ~ X[, 1:(m + s + LL)] - 1)
      log(sum(fit$residuals^2) / N) + 2 * sum(!is.na(coef(fit))) / N }))
  }
  qty <- qr.qty(qx, y_dep)
  pX  <- ncol(X)
  r2  <- qty[seq_len(pX)]^2
  tail <- rev(cumsum(rev(r2)))
  ssr <- sum(qty[-seq_len(pX)]^2) + c(tail[(m + s + 2):pX], 0)
  log(ssr / N) + 2 * (m + s + seq_len(p_max)) / N
}

# Deterministic parts (constant, trend, sin, cos, break dummies) are the same
# in every replication: they are prepared once per sample size and k.
det_cache <- new.env()
get_det <- function(n, k, brk) {
  key <- paste(n, k, brk)
  if (!is.null(det_cache[[key]])) return(det_cache[[key]])
  start <- p_max + 2; tt <- 1:n; idx <- start:n
  Dc <- cbind(1, tt[idx] / n)                          # scaling the trend does not change the fit
  if (!is.na(k)) Dc <- cbind(Dc, sin((2 * pi * tt * k) / n)[idx], cos((2 * pi * tt * k) / n)[idx])
  Qc <- qr.Q(qr(Dc))
  d  <- list(Dc = Dc, Qc = Qc)
  if (brk) {
    TB_grid <- max(floor(trim * n), start + 1):ceiling((1 - trim) * n)
    A  <- outer(tt[idx], TB_grid + 1, "==") * 1        # pulse dummies,       N x nTB
    B  <- outer(tt[idx], TB_grid,     ">")  * 1        # level-shift dummies, N x nTB
    At <- A - Qc %*% crossprod(Qc, A)
    Bt <- B - Qc %*% crossprod(Qc, B)
    d  <- c(d, list(TB_grid = TB_grid, At = At, Bt = Bt,
                    aa = colSums(At * At), bb = colSums(Bt * Bt), ab = colSums(At * Bt)))
  }
  det_cache[[key]] <- d
  d
}

grid_search_fast <- function(y, test) {
  n     <- length(y)
  start <- p_max + 2                                   # common sample
  tt    <- 1:n
  dy    <- c(NA, diff(y))
  idx   <- start:n
  N     <- length(idx)
  y_dep <- dy[idx]
  ylag  <- y[idx - 1]
  lags  <- matrix(sapply(1:p_max, function(i) dy[idx - i]), ncol = p_max)
  stoch <- if (test == "ARNN_ADF") cbind(ylag, ylag^2, ylag^3) else cbind(ylag)
  s     <- ncol(stoch)
  k_grid  <- if (test %in% c("FADF", "FADF_SB")) k_values else NA
  brk     <- test %in% c("ADF_SB", "FADF_SB")
  TB_grid <- if (brk) max(floor(trim * n), start + 1):ceiling((1 - trim) * n) else NA

  best <- list(aic = Inf)
  for (k in k_grid) {
    det <- get_det(n, k, brk)
    Dc  <- det$Dc
    m0  <- ncol(Dc)

    if (!brk) {                                        # ADF, FADF, ARNN-ADF: one QR
      aic <- aic_qr(cbind(Dc, stoch, lags), y_dep, m0, s, N)
      LL  <- which.min(aic)
      if (aic[LL] < best$aic) best <- list(aic = aic[LL], LL = LL, k = k, TB = NA)
      next
    }

    # Break tests. Remove Dc once; one QR of the (partialled) lagged regressors
    # gives SSR0(c), the SSR without the break, for every lag length. Adding the
    # pulse a and level shift b reduces the SSR by
    #   [a'M_c y, b'M_c y] (E'M_c E)^{-1} [a'M_c y, b'M_c y]',  E = [a, b],
    # where M_c removes Dc and the first c lagged regressors. All these terms
    # are cumulative sums over the QR columns, computed for all TB at once.
    Qc <- det$Qc
    Xw <- cbind(stoch, lags)
    Xt <- Xw - Qc %*% crossprod(Qc, Xw)
    yt <- drop(y_dep - Qc %*% crossprod(Qc, y_dep))
    nx <- ncol(Xt)
    qx <- qr(Xt)
    fallback_all <- qx$rank < nx || any(qx$pivot != seq_len(nx))
    nTB <- length(TB_grid)
    if (!fallback_all) {
      Q    <- qr.Q(qx)
      qy   <- drop(crossprod(Q, yt))
      ssr0 <- sum(yt^2) - cumsum(qy^2)
      At <- det$At; Bt <- det$Bt; aa <- det$aa; bb <- det$bb; ab <- det$ab
      ay <- drop(crossprod(At, yt)); by <- drop(crossprod(Bt, yt))
      Pa <- crossprod(At, Q); Pb <- crossprod(Bt, Q)   # nTB x nx
      U  <- upper.tri(diag(nx), diag = TRUE) * 1       # X %*% U = cumulative sums along columns
      cl <- (s + 1):nx                                 # lag length 1..p_max
      Qy <- matrix(qy, nTB, nx, byrow = TRUE)
      aac <- aa - ((Pa * Pa) %*% U)[, cl, drop = FALSE]
      bbc <- bb - ((Pb * Pb) %*% U)[, cl, drop = FALSE]
      abc <- ab - ((Pa * Pb) %*% U)[, cl, drop = FALSE]
      ayc <- ay - ((Pa * Qy) %*% U)[, cl, drop = FALSE]
      byc <- by - ((Pb * Qy) %*% U)[, cl, drop = FALSE]
      dt  <- aac * bbc - abc^2
      ssr <- matrix(ssr0[cl], nTB, p_max, byrow = TRUE) -
             (bbc * ayc^2 - 2 * abc * ayc * byc + aac * byc^2) / dt
      K   <- m0 + 2 + s + seq_len(p_max)
      aic <- log(ssr / N) + matrix(2 * K / N, nTB, p_max, byrow = TRUE)
      bad <- which(rowSums(dt <= 1e-10 * aa * bb | ssr <= 0 | !is.finite(ssr)) > 0)
    } else {
      aic <- matrix(NA_real_, nTB, p_max); bad <- seq_len(nTB)
    }
    for (j in bad) {                                   # rare: not of full rank -> QR / lm()
      TB <- TB_grid[j]
      aic[j, ] <- aic_qr(cbind(Dc, as.numeric(tt[idx] == TB + 1), as.numeric(tt[idx] > TB), stoch, lags),
                         y_dep, m0 + 2, s, N)
    }
    # first minimum in the order TB, then lag length
    best_LL <- max.col(-aic, ties.method = "first")
    a_TB    <- aic[cbind(seq_len(nTB), best_LL)]
    j       <- which.min(a_TB)
    if (a_TB[j] < best$aic) best <- list(aic = a_TB[j], LL = best_LL[j], k = k, TB = TB_grid[j])
  }
  best
}

# Final model with the selected LL, k and TB (all available observations):
# t-value of y_{t-1}, computed with a QR decomposition
final_t_fast <- function(y, test, sel) {
  n   <- length(y); LL <- sel$LL
  tt  <- 1:n; dy <- c(NA, diff(y))
  idx <- (LL + 2):n
  ylag <- y[idx - 1]
  D <- cbind(1, tt[idx])
  if (!is.na(sel$k))  D <- cbind(D, sin((2 * pi * tt * sel$k) / n)[idx], cos((2 * pi * tt * sel$k) / n)[idx])
  if (!is.na(sel$TB)) D <- cbind(D, as.numeric(tt[idx] == sel$TB + 1), as.numeric(tt[idx] > sel$TB))
  stoch <- if (test == "ARNN_ADF") cbind(ylag, ylag^2, ylag^3) else cbind(ylag)
  X  <- cbind(D, stoch, matrix(sapply(1:LL, function(i) dy[idx - i]), ncol = LL))
  yd <- dy[idx]
  j  <- ncol(D) + 1                                    # column of y_{t-1}
  qx <- qr(X)
  if (qx$rank < ncol(X) || any(qx$pivot != seq_len(ncol(X)))) {
    fit <- summary(lm(yd ~ X - 1))
    return(fit$coefficients[j, "t value"])
  }
  b   <- qr.coef(qx, yd)
  s2  <- sum(qr.resid(qx, yd)^2) / (length(yd) - ncol(X))
  b[j] / sqrt(s2 * chol2inv(qr.R(qx))[j, j])
}

get_stats_fast <- function(y, tests) {
  out <- c()
  for (test in tests) {
    sel <- grid_search_fast(y, test)
    out[paste0(test, "_t")]  <- final_t_fast(y, test, sel)
    out[paste0(test, "_LL")] <- sel$LL
    out[paste0(test, "_k")]  <- sel$k
    out[paste0(test, "_TB")] <- sel$TB
  }
  out
}

run_block <- function(m) t(replicate(m, get_stats_fast(simulate_unit_root_dgp(n_obs), tests_to_run)))

# ---------------------------------------------------------------------
# PART 3: Original lm() code (used only for the check)
# ---------------------------------------------------------------------
aic_lm <- function(mod) {
  e <- mod$residuals; nobs <- length(e)
  log(sum(e^2) / nobs) + 2 * length(coef(mod)) / nobs
}
prep_data <- function(y, LL, start) {
  n <- length(y); dy <- c(NA, diff(y)); tt <- 1:n; idx <- start:n
  lags <- matrix(sapply(1:LL, function(i) dy[idx - i]), ncol = LL)
  list(n = n, tt = tt, idx = idx, y_dep = dy[idx], trend = tt[idx], ylag = y[idx - 1], lags = lags)
}
reg_any <- function(y, test, LL, start, k = NA, TB = NA) {
  d <- prep_data(y, LL, start)
  y_dep <- d$y_dep; trend <- d$trend; ylag <- d$ylag; lags <- d$lags
  sinf <- sin((2 * pi * d$tt * k) / d$n)[d$idx]; cosf <- cos((2 * pi * d$tt * k) / d$n)[d$idx]
  dbp <- as.numeric(d$tt[d$idx] == TB + 1); du <- as.numeric(d$tt[d$idx] > TB)
  y1y1 <- ylag * ylag; y1y1y1 <- y1y1 * ylag
  switch(test,
    ADF      = lm(y_dep ~ trend + ylag + lags),
    FADF     = lm(y_dep ~ trend + sinf + cosf + ylag + lags),
    ADF_SB   = lm(y_dep ~ trend + dbp + du + ylag + lags),
    FADF_SB  = lm(y_dep ~ trend + sinf + cosf + dbp + du + ylag + lags),
    ARNN_ADF = lm(y_dep ~ trend + ylag + y1y1 + y1y1y1 + lags))
}
get_stats_lm <- function(y, tests) {
  out <- c()
  for (test in tests) {
    n <- length(y); start <- p_max + 2
    k_grid  <- if (test %in% c("FADF", "FADF_SB")) k_values else NA
    TB_grid <- if (test %in% c("ADF_SB", "FADF_SB")) max(floor(trim * n), start + 1):ceiling((1 - trim) * n) else NA
    best <- list(aic = Inf)
    for (LL in 1:p_max) for (k in k_grid) for (TB in TB_grid) {
      a <- aic_lm(reg_any(y, test, LL, start, k, TB))
      if (a < best$aic) best <- list(aic = a, LL = LL, k = k, TB = TB)
    }
    mod <- reg_any(y, test, best$LL, best$LL + 2, best$k, best$TB)
    out[paste0(test, "_t")]  <- summary(mod)$coefficients["ylag", "t value"]
    out[paste0(test, "_LL")] <- best$LL
    out[paste0(test, "_k")]  <- best$k
    out[paste0(test, "_TB")] <- best$TB
  }
  out
}

if (check_with_lm) {
  cat("Checking the fast code against lm() on 3 random walks (takes about a minute) ...\n")
  set.seed(999)
  for (r in 1:3) {
    y <- simulate_unit_root_dgp(n_obs)
    f <- get_stats_fast(y, tests_to_run); l <- get_stats_lm(y, tests_to_run)
    same <- isTRUE(all.equal(f[!grepl("_t$", names(f))], l[!grepl("_t$", names(l))]))
    dif  <- max(abs(f[grepl("_t$", names(f))] - l[grepl("_t$", names(l))]))
    cat(sprintf("  series %d: same LL, k and TB: %s;  max |t difference| = %.1e\n", r, same, dif))
    if (!same || dif > 1e-6) stop("The fast code differs from lm() - please check.")
  }
}

# ---------------------------------------------------------------------
# PART 4: Monte Carlo simulation (in blocks; saved after each block)
# ---------------------------------------------------------------------
if (file.exists(out_file)) file.remove(out_file)
blocks <- c(rep(block_size, n_simulations %/% block_size),
            if (n_simulations %% block_size > 0) n_simulations %% block_size)

cat("========================================================\n")
cat(" CRITICAL VALUES WITH AIC GRID SEARCH (n =", n_obs, ", p_max =", p_max,
    ",", n_simulations, "replications,", n_cores, "core(s))\n")
cat("========================================================\n")

if (n_cores > 1) {
  cl <- makeCluster(n_cores)
  clusterExport(cl, c("simulate_unit_root_dgp", "aic_qr", "det_cache", "get_det", "grid_search_fast",
                      "final_t_fast", "get_stats_fast", "run_block",
                      "n_obs", "p_max", "k_values", "trim", "tests_to_run"))
  clusterSetRNGStream(cl, 123)
} else set.seed(123)

sim_results <- NULL
t0 <- Sys.time()
b  <- 1
while (b <= length(blocks)) {
  wave <- blocks[b:min(b + n_cores - 1, length(blocks))]
  res  <- if (n_cores > 1) parLapply(cl, wave, run_block) else lapply(wave, run_block)
  for (r in res) {
    write.table(r, out_file, sep = ",", row.names = FALSE,
                col.names = is.null(sim_results), append = !is.null(sim_results))
    sim_results <- rbind(sim_results, r)
  }
  b  <- b + length(wave)
  el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  cat(sprintf("replication %d of %d: %.1f minutes (about %.0f minutes left)\n",
              nrow(sim_results), n_simulations, el,
              el / nrow(sim_results) * (n_simulations - nrow(sim_results))))
}
if (n_cores > 1) stopCluster(cl)

# ---------------------------------------------------------------------
# PART 5: Critical values (1%, 5%, 10% quantiles of the t-statistics)
# ---------------------------------------------------------------------
cv_rows <- list()
for (test in tests_to_run) {
  q <- quantile(sim_results[, paste0(test, "_t")], probs = percentiles, na.rm = TRUE, names = FALSE)
  cv_rows[[test]] <- data.frame(test = test, "1%" = q[1], "5%" = q[2], "10%" = q[3],
                                reps = nrow(sim_results), check.names = FALSE)
}
cv_table <- do.call(rbind, cv_rows)
rownames(cv_table) <- NULL

cat("\n=== Critical values (k, T_B and p selected by AIC, as in the empirical analysis) ===\n")
cv_print <- cv_table
cv_print[, 2:4] <- round(cv_print[, 2:4], 3)
print(cv_print, row.names = FALSE)
write.csv(cv_table, "cv_aic_grid.csv", row.names = FALSE)

cat("\n=== Selected lag length p (share of replications) ===\n")
for (test in tests_to_run) {
  cat(test, ": ")
  print(round(table(factor(sim_results[, paste0(test, "_LL")], levels = 1:p_max)) / nrow(sim_results), 3))
}
cat(sprintf("\nTotal time: %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
cat("Done. Critical values saved to cv_aic_grid.csv;",
    "all t-statistics saved to cv_aic_grid_tstats.csv\n")
