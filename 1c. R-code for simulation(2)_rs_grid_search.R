# =====================================================================
# RESPONSE SURFACES FOR THE CRITICAL VALUES OF FIVE UNIT ROOT TESTS
# WITH THE AIC GRID SEARCH (same procedure as the empirical analysis)
#
#   ADF and ARNN-ADF: lag length p chosen by AIC
#   FADF:             frequency k and lag length p
#   ADF-SB:           break date T_B and lag length p
#   FADF-SB:          k, T_B and p
#   p = 1, ..., p_max(n),  p_max(n) = int{12 (n/100)^(1/4)}  (Schwert, 1989)
#   k = 1, 2, 3;  T_B in [0.15n, 0.85n]
#
# Because k, T_B and p are selected by AIC in every replication, each test
# has ONE set of critical values for each sample size. The response
# surface gives them for any sample size:
#     q(T) = theta_inf + theta_1/T + theta_2/T^2 + theta_3/T^3,  T = n - 2
#
# Step 1: for each sample size n, 20 experiments; each experiment simulates
#         n_simulations random walks, runs the full AIC grid search for all
#         five tests and stores the 1%, 5% and 10% quantiles.
#         Results are saved after every experiment; if R stops, run the
#         script again and it continues where it stopped (resume = TRUE).
# Step 2: response-surface regressions (5 tests x 3 levels = 15 regressions,
#         each with 10 sample sizes x 20 experiments = 200 observations).
# Step 3: three tables (1%, 5%, 10%) with the coefficients, goodness of
#         fit, and critical values for n = 428, 427, 426, 348 and 80.
#
# Speed: the grid search uses the exact fast method of
# "cv_aic_grid_fast.R" (one QR decomposition gives the AIC of all lag
# lengths; all break dates are evaluated at once). Selections and
# t-statistics are identical to lm(); a check is run first.
# =====================================================================

setwd("C:/R/arnn")
library(parallel)

# ---------------------------------------------------------------------
# PART 0: Settings
# ---------------------------------------------------------------------
quick_test    <- FALSE    # TRUE: 2 experiments x 200 replications, to check code and time
n_values      <- c(50, 75, 100, 150, 200, 300, 400, 500, 750, 1000)   # 10 sample sizes
n_exp         <- if (quick_test) 2   else 20      # experiments per sample size
n_simulations <- if (quick_test) 200 else 10000   # replications per experiment (25000 = more precise, 2.5x time)
k_values      <- c(1, 2, 3)
trim          <- 0.15
percentiles   <- c(0.01, 0.05, 0.10)
tests         <- c("ADF", "FADF", "ADF_SB", "FADF_SB", "ARNN_ADF")
n_report      <- c(428, 427, 426, 348, 80)          # sample sizes in the empirical analysis

n_cores       <- max(1, detectCores() - 1)
block_size    <- 250      # replications per parallel block
check_with_lm <- TRUE     # compare the fast grid search with lm() on 2 series first
resume        <- TRUE     # TRUE: keep finished experiments in sim_file and continue
sim_file      <- "rs_grid_experiments.csv"
run_simulation <- TRUE    # FALSE: skip Step 1 and use sim_file

# After the full run, the empirical scripts can be run automatically
# (write the file names as saved in C:/R/arnn; "" = do not run)
empirical_script  <- "empirical_analysis_rsgrid.R"
robustness_script <- "robustness_subsamples_rsgrid.R"

schwert <- function(n) floor(12 * (n / 100)^(1 / 4))

# ---------------------------------------------------------------------
# PART 1: DGP under the null: pure random walk  y_t = y_{t-1} + u_t
# ---------------------------------------------------------------------
simulate_unit_root_dgp <- function(n) cumsum(rnorm(n))

# ---------------------------------------------------------------------
# PART 2: Fast grid search (exact), with p_max as an argument
# ---------------------------------------------------------------------
# AIC of all lag lengths 1..p_max from the full regressor matrix X
aic_qr <- function(X, y_dep, m, s, N, p_max) {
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

# Deterministic parts are the same in every replication: prepared once per
# (n, p_max, k, break) and kept in a cache
det_cache <- new.env()
get_det <- function(n, k, brk, p_max) {
  key <- paste(n, p_max, k, brk)
  if (!is.null(det_cache[[key]])) return(det_cache[[key]])
  start <- p_max + 2; tt <- 1:n; idx <- start:n
  Dc <- cbind(1, tt[idx] / n)
  if (!is.na(k)) Dc <- cbind(Dc, sin((2 * pi * tt * k) / n)[idx], cos((2 * pi * tt * k) / n)[idx])
  Qc <- qr.Q(qr(Dc))
  d  <- list(Dc = Dc, Qc = Qc)
  if (brk) {
    TB_grid <- max(floor(trim * n), start + 1):ceiling((1 - trim) * n)
    A  <- outer(tt[idx], TB_grid + 1, "==") * 1        # pulse dummies
    B  <- outer(tt[idx], TB_grid,     ">")  * 1        # level-shift dummies
    At <- A - Qc %*% crossprod(Qc, A)
    Bt <- B - Qc %*% crossprod(Qc, B)
    d  <- c(d, list(TB_grid = TB_grid, At = At, Bt = Bt,
                    aa = colSums(At * At), bb = colSums(Bt * Bt), ab = colSums(At * Bt)))
  }
  det_cache[[key]] <- d
  d
}

grid_search_fast <- function(y, test, p_max) {
  n     <- length(y)
  start <- p_max + 2
  tt    <- 1:n
  dy    <- c(NA, diff(y))
  idx   <- start:n
  N     <- length(idx)
  y_dep <- dy[idx]
  ylag  <- y[idx - 1]
  lags  <- matrix(sapply(1:p_max, function(i) dy[idx - i]), ncol = p_max)
  stoch <- if (test == "ARNN_ADF") cbind(ylag, ylag^2, ylag^3) else cbind(ylag)
  s     <- ncol(stoch)
  k_grid <- if (test %in% c("FADF", "FADF_SB")) k_values else NA
  brk    <- test %in% c("ADF_SB", "FADF_SB")

  best <- list(aic = Inf)
  for (k in k_grid) {
    det <- get_det(n, k, brk, p_max)
    Dc  <- det$Dc; m0 <- ncol(Dc)
    if (!brk) {
      aic <- aic_qr(cbind(Dc, stoch, lags), y_dep, m0, s, N, p_max)
      LL  <- which.min(aic)
      if (aic[LL] < best$aic) best <- list(aic = aic[LL], LL = LL, k = k, TB = NA)
      next
    }
    # break tests: SSR of all lag lengths for all break dates at once
    TB_grid <- det$TB_grid; nTB <- length(TB_grid)
    Qc <- det$Qc
    Xw <- cbind(stoch, lags)
    Xt <- Xw - Qc %*% crossprod(Qc, Xw)
    yt <- drop(y_dep - Qc %*% crossprod(Qc, y_dep))
    nx <- ncol(Xt)
    qx <- qr(Xt)
    if (qx$rank == nx && all(qx$pivot == seq_len(nx))) {
      Q    <- qr.Q(qx)
      qy   <- drop(crossprod(Q, yt))
      ssr0 <- sum(yt^2) - cumsum(qy^2)
      At <- det$At; Bt <- det$Bt; aa <- det$aa; bb <- det$bb; ab <- det$ab
      ay <- drop(crossprod(At, yt)); by <- drop(crossprod(Bt, yt))
      Pa <- crossprod(At, Q); Pb <- crossprod(Bt, Q)
      U  <- upper.tri(diag(nx), diag = TRUE) * 1
      cl <- (s + 1):nx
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
    for (j in bad) {
      TB <- TB_grid[j]
      aic[j, ] <- aic_qr(cbind(Dc, as.numeric(tt[idx] == TB + 1), as.numeric(tt[idx] > TB), stoch, lags),
                         y_dep, m0 + 2, s, N, p_max)
    }
    best_LL <- max.col(-aic, ties.method = "first")
    a_TB    <- aic[cbind(seq_len(nTB), best_LL)]
    j       <- which.min(a_TB)
    if (a_TB[j] < best$aic) best <- list(aic = a_TB[j], LL = best_LL[j], k = k, TB = TB_grid[j])
  }
  best
}

# Final model with the selected LL, k and TB (all available observations)
final_t_fast <- function(y, test, sel) {
  n <- length(y); LL <- sel$LL
  tt <- 1:n; dy <- c(NA, diff(y))
  idx <- (LL + 2):n
  ylag <- y[idx - 1]
  D <- cbind(1, tt[idx])
  if (!is.na(sel$k))  D <- cbind(D, sin((2 * pi * tt * sel$k) / n)[idx], cos((2 * pi * tt * sel$k) / n)[idx])
  if (!is.na(sel$TB)) D <- cbind(D, as.numeric(tt[idx] == sel$TB + 1), as.numeric(tt[idx] > sel$TB))
  stoch <- if (test == "ARNN_ADF") cbind(ylag, ylag^2, ylag^3) else cbind(ylag)
  X  <- cbind(D, stoch, matrix(sapply(1:LL, function(i) dy[idx - i]), ncol = LL))
  yd <- dy[idx]
  j  <- ncol(D) + 1
  qx <- qr(X)
  if (qx$rank < ncol(X) || any(qx$pivot != seq_len(ncol(X))))
    return(summary(lm(yd ~ X - 1))$coefficients[j, "t value"])
  b  <- qr.coef(qx, yd)
  s2 <- sum(qr.resid(qx, yd)^2) / (length(yd) - ncol(X))
  b[j] / sqrt(s2 * chol2inv(qr.R(qx))[j, j])
}

# t-statistics of the five tests for one series
t_stats_fast <- function(y, p_max) {
  sapply(tests, function(test) final_t_fast(y, test, grid_search_fast(y, test, p_max)))
}

# m replications for sample size n (one block)
run_block <- function(m, n, p_max) t(replicate(m, t_stats_fast(simulate_unit_root_dgp(n), p_max)))

# ---------------------------------------------------------------------
# CHECK: fast grid search vs lm() (original code) on 2 random walks
# ---------------------------------------------------------------------
t_stats_lm <- function(y, p_max) {
  n <- length(y); dy <- c(NA, diff(y)); tt <- 1:n
  reg <- function(test, LL, start, k = NA, TB = NA) {
    idx <- start:n; y_dep <- dy[idx]; trend <- tt[idx]; ylag <- y[idx - 1]
    lags <- matrix(sapply(1:LL, function(i) dy[idx - i]), ncol = LL)
    sinf <- sin((2 * pi * tt * k) / n)[idx]; cosf <- cos((2 * pi * tt * k) / n)[idx]
    dbp <- as.numeric(tt[idx] == TB + 1); du <- as.numeric(tt[idx] > TB)
    y1y1 <- ylag * ylag; y1y1y1 <- y1y1 * ylag
    switch(test,
      ADF      = lm(y_dep ~ trend + ylag + lags),
      FADF     = lm(y_dep ~ trend + sinf + cosf + ylag + lags),
      ADF_SB   = lm(y_dep ~ trend + dbp + du + ylag + lags),
      FADF_SB  = lm(y_dep ~ trend + sinf + cosf + dbp + du + ylag + lags),
      ARNN_ADF = lm(y_dep ~ trend + ylag + y1y1 + y1y1y1 + lags))
  }
  sapply(tests, function(test) {
    start <- p_max + 2
    k_grid  <- if (test %in% c("FADF", "FADF_SB")) k_values else NA
    TB_grid <- if (test %in% c("ADF_SB", "FADF_SB")) max(floor(trim * n), start + 1):ceiling((1 - trim) * n) else NA
    best <- list(aic = Inf)
    for (LL in 1:p_max) for (k in k_grid) for (TB in TB_grid) {
      e <- reg(test, LL, start, k, TB)$residuals
      a <- log(sum(e^2) / length(e)) + 2 * (length(coef(reg(test, LL, start, k, TB)))) / length(e)
      if (a < best$aic) best <- list(aic = a, LL = LL, k = k, TB = TB)
    }
    summary(reg(test, best$LL, best$LL + 2, best$k, best$TB))$coefficients["ylag", "t value"]
  })
}

if (check_with_lm && run_simulation) {
  cat("Checking the fast grid search against lm() (n = 75 and 150; about one minute) ...\n")
  set.seed(999)
  for (n_chk in c(75, 150)) {
    y   <- simulate_unit_root_dgp(n_chk)
    dif <- max(abs(t_stats_fast(y, schwert(n_chk)) - t_stats_lm(y, schwert(n_chk))))
    cat(sprintf("  n = %4d: max |fast - lm| over 5 tests = %.1e\n", n_chk, dif))
    if (!(dif < 1e-6)) stop("The fast grid search differs from lm() - please check.")
  }
}

# ---------------------------------------------------------------------
# STEP 1: 20 experiments for each sample size (saved after each experiment)
# ---------------------------------------------------------------------
if (run_simulation) {
  # Old output files (e.g. from the quick test) are deleted, so that the
  # empirical scripts can never read out-of-date critical values
  old_out <- list.files(pattern = "^rs_grid_(coefficients|table_).*\\.csv$")
  if (length(old_out) > 0) {
    file.remove(old_out)
    cat("Deleted old output files:", paste(old_out, collapse = ", "), "\n")
  }
  done <- if (resume && file.exists(sim_file)) read.csv(sim_file) else NULL
  if (!resume && file.exists(sim_file)) file.remove(sim_file)
  # Keep only finished experiments with the same number of replications;
  # experiments from a quick test (or another setting) are removed
  if (!is.null(done)) {
    wrong <- done$reps != n_simulations
    if (any(wrong)) {
      cat(sprintf("Removing %d rows with a different number of replications (e.g. quick test).\n",
                  sum(wrong)))
      done <- done[!wrong, ]
      write.csv(done, sim_file, row.names = FALSE)
      if (nrow(done) == 0) { file.remove(sim_file); done <- NULL }
    }
  }
  if (!is.null(done)) cat(sprintf("Resuming: %d of %d experiments already finished.\n",
                                  nrow(done) / length(tests), length(n_values) * n_exp))

  cat("========================================================\n")
  cat(sprintf(" STEP 1: GRID-SEARCH EXPERIMENTS (%d replications each, %d core(s))\n",
              n_simulations, n_cores))
  cat("========================================================\n")

  cl <- NULL
  if (n_cores > 1) {
    cl <- makeCluster(n_cores)
    clusterExport(cl, c("simulate_unit_root_dgp", "aic_qr", "det_cache", "get_det",
                        "grid_search_fast", "final_t_fast", "t_stats_fast", "run_block",
                        "k_values", "trim", "tests"))
  }
  t_all <- Sys.time()
  for (i in seq_along(n_values)) {
    n <- n_values[i]; p_max <- schwert(n)
    t0 <- Sys.time()
    for (ex in 1:n_exp) {
      if (!is.null(done) && any(done$n == n & done$experiment == ex)) next   # already finished
      seed <- 100000 + 1000 * i + ex           # own seed per experiment: reproducible and resumable
      blocks <- c(rep(block_size, n_simulations %/% block_size),
                  if (n_simulations %% block_size > 0) n_simulations %% block_size)
      if (is.null(cl)) {
        set.seed(seed)
        res <- lapply(blocks, run_block, n = n, p_max = p_max)
      } else {
        clusterSetRNGStream(cl, seed)
        res <- parLapply(cl, blocks, run_block, n = n, p_max = p_max)
      }
      stats <- do.call(rbind, res)
      q <- apply(stats, 2, quantile, probs = percentiles, names = FALSE)
      df <- data.frame(n = n, T_reg = n - 2, p_max = p_max, experiment = ex, test = tests,
                       q01 = q[1, ], q05 = q[2, ], q10 = q[3, ], reps = nrow(stats))
      write.table(df, sim_file, sep = ",", row.names = FALSE,
                  col.names = !file.exists(sim_file), append = file.exists(sim_file))
      el <- as.numeric(difftime(Sys.time(), t_all, units = "mins"))
      cat(sprintf("  n = %4d (p_max = %2d), experiment %2d of %d done  [%.1f minutes so far]\n",
                  n, p_max, ex, n_exp, el))
    }
    cat(sprintf("n = %4d finished (%.1f minutes)\n", n,
                as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  if (!is.null(cl)) stopCluster(cl)
  cat(sprintf("Step 1 total: %.1f minutes\n", as.numeric(difftime(Sys.time(), t_all, units = "mins"))))
}

# ---------------------------------------------------------------------
# STEP 2: Response-surface regressions
#   q = theta_inf + theta_1/T + theta_2/T^2 + theta_3/T^3 + e,  T = n - 2
# ---------------------------------------------------------------------
sim <- read.csv(sim_file, stringsAsFactors = FALSE)
sim <- sim[sim$reps == n_simulations, ]
n_done <- nrow(sim) / length(tests)
if (n_done < length(n_values) * n_exp)
  stop(sprintf("Only %d of %d experiments are finished - run the script again to complete them.",
               n_done, length(n_values) * n_exp))
level_cols <- c(q01 = "1%", q05 = "5%", q10 = "10%")
coef_rows <- list()
for (test in tests) {
  d <- sim[sim$test == test, ]
  for (lc in names(level_cols)) {
    fit <- lm(d[[lc]] ~ I(1 / T_reg) + I(1 / T_reg^2) + I(1 / T_reg^3), data = d)
    b <- coef(fit); se <- summary(fit)$coefficients[, 2]
    coef_rows[[length(coef_rows) + 1]] <- data.frame(
      test = test, level = level_cols[[lc]],
      theta_inf = b[1], theta_1 = b[2], theta_2 = b[3], theta_3 = b[4],
      se_theta_inf = se[1],
      R2 = summary(fit)$r.squared, adj_R2 = summary(fit)$adj.r.squared,
      SER = summary(fit)$sigma, obs = nrow(d),
      reps_per_experiment = n_simulations, quick_test = quick_test)
  }
}
rs_grid <- do.call(rbind, coef_rows)
rownames(rs_grid) <- NULL
write.csv(rs_grid, "rs_grid_coefficients.csv", row.names = FALSE)

# Critical value from the grid-search response surface (use this in the
# empirical and robustness scripts instead of cv_full + correction)
rs_grid_cv <- function(test, n, coefs = rs_grid) {
  r <- coefs[coefs$test == test, ]
  r <- r[match(c("1%", "5%", "10%"), r$level), ]
  T <- n - 2
  setNames(r$theta_inf + r$theta_1 / T + r$theta_2 / T^2 + r$theta_3 / T^3,
           c("cv_1", "cv_5", "cv_10"))
}

# ---------------------------------------------------------------------
# STEP 3: Three tables (1%, 5%, 10%) and critical values for the
#         sample sizes used in the paper
# ---------------------------------------------------------------------
options(width = 200)
num_cols <- c("theta_inf", "theta_1", "theta_2", "theta_3", "se_theta_inf", "R2", "adj_R2", "SER")
for (lv in c("1%", "5%", "10%")) {
  tab <- rs_grid[rs_grid$level == lv, c("test", num_cols, "obs")]
  for (nn in n_report) tab[[paste0("CV_n", nn)]] <- sapply(tab$test, function(t) rs_grid_cv(t, nn)[[match(lv, c("1%", "5%", "10%"))]])
  tab[, num_cols] <- round(tab[, num_cols], 4)
  tab[, grep("^CV_n", names(tab))] <- round(tab[, grep("^CV_n", names(tab))], 3)
  rownames(tab) <- NULL
  write.csv(tab, sprintf("rs_grid_table_%s.csv", sub("%", "pct", lv)), row.names = FALSE)
  cat("\n======================================================================\n")
  cat(sprintf(" Grid-search response surface, %s significance level\n", lv))
  cat(" q(T) = theta_inf + theta_1/T + theta_2/T^2 + theta_3/T^3,  T = n - 2\n")
  cat(" k, T_B and p selected by AIC; p_max = int{12 (n/100)^(1/4)}; 15% trimming\n")
  cat("======================================================================\n")
  print(tab, row.names = FALSE)
}

# Comparison with the direct simulation at n = 428 (25,000 replications)
direct428 <- rbind(ADF      = c(-4.081, -3.481, -3.166),
                   FADF     = c(-5.187, -4.570, -4.278),
                   ADF_SB   = c(-5.200, -4.618, -4.314),
                   FADF_SB  = c(-6.235, -5.644, -5.343),
                   ARNN_ADF = c(-3.626, -2.888, -2.484))
cmp <- t(sapply(tests, rs_grid_cv, n = 428))
cat("\n=== n = 428: response surface vs direct simulation (25,000 replications) ===\n")
print(round(cbind(cmp, direct428), 3))

# ---------------------------------------------------------------------
# STEP 4: Run the empirical analysis (Table 6) and the robustness check
#         (Table 7) with the new grid-search critical values
# ---------------------------------------------------------------------
if (!quick_test) {
  for (sc in c(empirical_script, robustness_script)) {
    if (nchar(sc) > 0 && file.exists(sc)) {
      cat("\n\n################ Running", sc, "################\n")
      source(sc, echo = FALSE)
    } else if (nchar(sc) > 0) {
      cat("\nNote:", sc, "not found in", getwd(), "- run it yourself after this script.\n")
    }
  }
}
