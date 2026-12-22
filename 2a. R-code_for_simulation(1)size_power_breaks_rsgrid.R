# =====================================================================
# MONTE CARLO SIMULATION: SIZE AND POWER WHEN THE DATA CONTAIN
# A STRUCTURAL BREAK AND/OR A SMOOTH (FOURIER) SHIFT
# -- GRID-SEARCH (AIC) VERSION OF THE TESTS, GRID-SEARCH RESPONSE-SURFACE
#    CRITICAL VALUES --
#
# n = 428, theta = 0.24, true break fraction lambda = 0.5, true frequency k = 1
#
# Each simulated series is tested EXACTLY as the real unemployment data:
#   ADF and ARNN-ADF:  lag length p
#   FADF:              frequency k and lag length p
#   ADF-SB:            break date T_B and lag length p
#   FADF-SB:           k, T_B and p
#   p = 1, ..., p_max,  p_max = int{12 (n/100)^(1/4)} (Schwert, 1989) = 17
#   k = 1, 2, 3;  T_B in [0.15 n, 0.85 n] (15% trimming)
#   The model with the smallest AIC is chosen on a common sample
#   (t = p_max + 2, ..., n); the final regression with the chosen p, k, T_B
#   then uses all available observations (t = p + 2, ..., n).
# This is the same procedure used to estimate the grid-search response
# surfaces, so the critical values match the tests.
#
# Critical values: GRID-SEARCH RESPONSE SURFACES (1%, 5%, 10%)
#   q(T) = theta_inf + theta_1/T + theta_2/T^2 + theta_3/T^3,  T = n - 2 = 426
#
# Five DGPs:
#   A: no break
#   B: sudden level break (AO),            delta_AO = 20
#   C: gradual structural break (IO),      delta_IO = 20
#   D: smooth shift (Fourier),             gamma    = 10
#   E: level shift + smooth shift:  y_t = x_t + 40*DU_t + 10*S_t
# Five tests: ADF, FADF, ADF-SB, FADF-SB, ARNN-ADF
#
# Speed: the AIC of all lag lengths (and, for the break tests, of all break
# dates) is obtained from one QR decomposition per frequency instead of
# about 20,000 lm() calls per series. A check against lm() is run first.
# =====================================================================

setwd("C:/R/arnn")
library(parallel)

# ---------------------------------------------------------------------
# PART 1: Settings
# ---------------------------------------------------------------------
quick_test    <- FALSE                 # TRUE: 500 replications per DGP, to check the code and the time
n_obs         <- 428
n_sim         <- if (quick_test) 500 else 25000
theta         <- 0.24                  # MA coefficient of the DGP
k_dgp         <- 1                     # Fourier frequency in the DGP (D and E)
lam           <- 0.5                   # true break fraction in the DGP
TB_dgp        <- floor(lam * n_obs)    # 214
p_max         <- floor(12 * (n_obs / 100)^(1/4))   # 17
k_values      <- c(1, 2, 3)            # frequencies searched by FADF and FADF-SB
trim          <- 0.15                  # T_B in [0.15n, 0.85n]
tests         <- c("ADF", "FADF", "ADF_SB", "FADF_SB", "ARNN_ADF")

n_cores       <- max(1, detectCores() - 1)
block_size    <- 250                   # replications per block (one block = one task)
check_with_lm <- TRUE                  # compare the fast grid search with lm() first
seed          <- 123

# ---------------------------------------------------------------------
# PART 2: Critical values from the grid-search response surfaces
#   (file "6.grid response surface crtical value1.xlsx")
#   columns: theta_inf, theta_1, theta_2, theta_3
# ---------------------------------------------------------------------
rs_grid <- list(
  "1%" = rbind(
    ADF      = c(-3.9481,  -50.0233,   949.7930,    -6989.025),
    FADF     = c(-4.8920, -128.0941,  8083.4793,  -195910.538),
    ADF_SB   = c(-5.0685,  -57.3965,   556.3398,    -3892.932),
    FADF_SB  = c(-5.9295, -134.0177,  8065.9399,  -229262.611),
    ARNN_ADF = c(-3.5018,  -36.9959,   515.3103,   -12817.621)),
  "5%" = rbind(
    ADF      = c(-3.4130,  -25.4263,  -136.6015,     7743.987),
    FADF     = c(-4.3838,  -92.3162,  4183.3936,   -67752.758),
    ADF_SB   = c(-4.5388,  -33.1615,  -697.6134,    29254.972),
    FADF_SB  = c(-5.4189, -108.3486,  5523.7708,  -126986.364),
    ARNN_ADF = c(-2.8115,  -23.4159,   465.3873,   -19370.354)),
  "10%" = rbind(
    ADF      = c(-3.1256,  -21.0162,    82.2963,    -3261.3395),
    FADF     = c(-4.1321,  -67.8548,  1822.5348,      106.7473),
    ADF_SB   = c(-4.2612,  -20.4558, -1109.3249,    34282.513),
    FADF_SB  = c(-5.1653,  -85.2891,  3211.0955,   -49424.7168),
    ARNN_ADF = c(-2.4343,  -20.2691,   669.5749,   -24721.2036)))

rs_grid_cv <- function(n) {                       # 5 x 3 matrix (tests x levels)
  Tn <- n - 2
  sapply(rs_grid, function(co) drop(co[tests, ] %*% c(1, 1 / Tn, 1 / Tn^2, 1 / Tn^3)))
}
cv <- rs_grid_cv(n_obs)
cat(sprintf("Grid-search response-surface critical values, n = %d (T = %d):\n", n_obs, n_obs - 2))
print(round(cv, 3))

# For comparison only: fixed-parameter response surface (Table 2b, k = 1,
# lambda = 0.5, one lag). These assume k, T_B and p are known in advance,
# so they do NOT fit the grid-search tests.
rs_fixed5 <- rbind(
  ADF      = c(-3.4143,  -2.6485, -247.7749,   6983.0123),
  FADF     = c(-4.2641, -10.6173,   74.3361,  -3198.7542),
  ADF_SB   = c(-3.7159,  -4.8559,  -51.8396,    329.5197),
  FADF_SB  = c(-4.4828, -11.5080,  173.7746,  -7052.1331),
  ARNN_ADF = c(-2.7963,  -3.3588,  371.3791, -10552.0970))
cv_fixed5 <- drop(rs_fixed5[tests, ] %*% c(1, 1 / (n_obs - 2), 1 / (n_obs - 2)^2, 1 / (n_obs - 2)^3))

# ---------------------------------------------------------------------
# PART 3: Data generating processes (m series at once, as columns)
#   x_t = rho * x_{t-1} + e_t + theta * e_{t-1},  x_1 = e_1   (ARMA(1,1))
#   y_t = x_t + delta_AO*DU_t + g_t (IO path) + gamma*S_t
# ---------------------------------------------------------------------
tt_dgp <- 1:n_obs
S_dgp  <- sin(2 * pi * k_dgp * tt_dgp / n_obs)       # S_t
DU_dgp <- as.numeric(tt_dgp > TB_dgp)                 # true level-shift dummy

arma11_matrix <- function(n, m, rho, theta) {
  e <- matrix(rnorm(n * m), n, m)
  x <- e
  for (t in 2:n) x[t, ] <- rho * x[t - 1, ] + e[t, ] + theta * e[t - 1, ]
  x
}

io_path <- function(n, rho, delta_IO) {
  if (rho == 1) return(delta_IO * DU_dgp)             # null: one-time jump
  g <- numeric(n)
  for (t in 2:n) g[t] <- rho * g[t - 1] + (1 - rho) * delta_IO * DU_dgp[t]
  g
}

simulate_dgp_matrix <- function(n, m, rho, theta, delta_AO = 0, delta_IO = 0, gamma = 0) {
  y   <- arma11_matrix(n, m, rho, theta)
  det <- delta_AO * DU_dgp + gamma * S_dgp
  if (delta_IO != 0) det <- det + io_path(n, rho, delta_IO)
  y + det                                             # det is added to every column
}

# ---------------------------------------------------------------------
# PART 4: Fast AIC grid search and final regression
#   (same procedure as the grid-search response-surface simulation)
# ---------------------------------------------------------------------
# AIC of all lag lengths 1..p_max from one QR of the full regressor matrix
aic_qr <- function(X, y_dep, m, s, N) {
  qx <- qr(X)
  if (qx$rank < ncol(X) || any(qx$pivot != seq_len(ncol(X)))) {   # rare: lm() fallback
    return(sapply(seq_len(p_max), function(LL) {
      fit <- lm(y_dep ~ X[, 1:(m + s + LL)] - 1)
      log(sum(fit$residuals^2) / N) + 2 * sum(!is.na(coef(fit))) / N }))
  }
  qty  <- qr.qty(qx, y_dep)
  pX   <- ncol(X)
  r2   <- qty[seq_len(pX)]^2
  tail <- rev(cumsum(rev(r2)))
  ssr  <- sum(qty[-seq_len(pX)]^2) + c(tail[(m + s + 2):pX], 0)
  log(ssr / N) + 2 * (m + s + seq_len(p_max)) / N
}

# Deterministic parts (constant, trend, sin, cos, break dummies) are the same
# in every replication: they are prepared once per sample size and k.
det_cache <- new.env()
get_det <- function(n, k, brk) {
  key <- paste(n, k, brk)
  if (!is.null(det_cache[[key]])) return(det_cache[[key]])
  start <- p_max + 2; tt <- 1:n; idx <- start:n
  Dc <- cbind(1, tt[idx] / n)                         # scaling the trend does not change the fit
  if (!is.na(k)) Dc <- cbind(Dc, sin((2 * pi * tt * k) / n)[idx], cos((2 * pi * tt * k) / n)[idx])
  Qc <- qr.Q(qr(Dc))
  d  <- list(Dc = Dc, Qc = Qc)
  if (brk) {
    TB_grid <- max(floor(trim * n), start + 1):ceiling((1 - trim) * n)
    A  <- outer(tt[idx], TB_grid + 1, "==") * 1       # pulse dummies,       N x nTB
    B  <- outer(tt[idx], TB_grid,     ">")  * 1       # level-shift dummies, N x nTB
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
  start <- p_max + 2                                  # common sample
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
    det <- get_det(n, k, brk)
    Dc  <- det$Dc
    m0  <- ncol(Dc)

    if (!brk) {                                       # ADF, FADF, ARNN-ADF: one QR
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
    # are cumulative sums over the QR columns, computed for all T_B at once.
    TB_grid <- det$TB_grid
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
      Pa <- crossprod(At, Q); Pb <- crossprod(Bt, Q)  # nTB x nx
      U  <- upper.tri(diag(nx), diag = TRUE) * 1      # X %*% U = cumulative sums along columns
      cl <- (s + 1):nx                                # lag length 1..p_max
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
    for (j in bad) {                                  # rare: not of full rank -> QR / lm()
      TB <- TB_grid[j]
      aic[j, ] <- aic_qr(cbind(Dc, as.numeric(tt[idx] == TB + 1), as.numeric(tt[idx] > TB), stoch, lags),
                         y_dep, m0 + 2, s, N)
    }
    # first minimum in the order T_B, then lag length
    best_LL <- max.col(-aic, ties.method = "first")
    a_TB    <- aic[cbind(seq_len(nTB), best_LL)]
    j       <- which.min(a_TB)
    if (a_TB[j] < best$aic) best <- list(aic = a_TB[j], LL = best_LL[j], k = k, TB = TB_grid[j])
  }
  best
}

# Final model with the selected p, k and T_B (all available observations):
# t-value of y_{t-1}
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
  j  <- ncol(D) + 1                                   # column of y_{t-1}
  qx <- qr(X)
  if (qx$rank < ncol(X) || any(qx$pivot != seq_len(ncol(X)))) {
    fit <- summary(lm(yd ~ X - 1))
    return(fit$coefficients[j, "t value"])
  }
  b  <- qr.coef(qx, yd)
  s2 <- sum(qr.resid(qx, yd)^2) / (length(yd) - ncol(X))
  b[j] / sqrt(s2 * chol2inv(qr.R(qx))[j, j])
}

get_stats_fast <- function(y) {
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

# One block of m replications. Each block has its own random-number stream
# (L'Ecuyer), so the results are the same for any number of cores.
run_block <- function(m, stream, rho, delta_AO, delta_IO, gamma) {
  assign(".Random.seed", stream, envir = .GlobalEnv)
  Y <- simulate_dgp_matrix(n_obs, m, rho, theta, delta_AO, delta_IO, gamma)
  t(apply(Y, 2, get_stats_fast))
}

# ---------------------------------------------------------------------
# PART 5: Original lm() grid search (used only for the check)
# ---------------------------------------------------------------------
aic_lm <- function(mod) {
  e <- mod$residuals; nobs <- length(e)
  log(sum(e^2) / nobs) + 2 * length(coef(mod)) / nobs
}
reg_any <- function(y, test, LL, start, k = NA, TB = NA) {
  n <- length(y); dy <- c(NA, diff(y)); tt <- 1:n; idx <- start:n
  lags  <- matrix(sapply(1:LL, function(i) dy[idx - i]), ncol = LL)
  y_dep <- dy[idx]; trend <- tt[idx]; ylag <- y[idx - 1]
  sinf <- sin((2 * pi * tt * k) / n)[idx]; cosf <- cos((2 * pi * tt * k) / n)[idx]
  dbp  <- as.numeric(tt[idx] == TB + 1); du <- as.numeric(tt[idx] > TB)
  y1y1 <- ylag * ylag; y1y1y1 <- y1y1 * ylag
  switch(test,
    ADF      = lm(y_dep ~ trend + ylag + lags),
    FADF     = lm(y_dep ~ trend + sinf + cosf + ylag + lags),
    ADF_SB   = lm(y_dep ~ trend + dbp + du + ylag + lags),
    FADF_SB  = lm(y_dep ~ trend + sinf + cosf + dbp + du + ylag + lags),
    ARNN_ADF = lm(y_dep ~ trend + ylag + y1y1 + y1y1y1 + lags))
}
get_stats_lm <- function(y) {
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
  cat("\nChecking the fast grid search against lm() on 2 series (DGP E under the null,\n",
      "DGP C under the alternative); this takes a minute or two ...\n", sep = "")
  set.seed(999)
  Ychk <- cbind(simulate_dgp_matrix(n_obs, 1, 1,     theta, delta_AO = 40, gamma = 10),
                simulate_dgp_matrix(n_obs, 1, 0.975, theta, delta_IO = 20))
  for (r in 1:ncol(Ychk)) {
    f <- get_stats_fast(Ychk[, r]); l <- get_stats_lm(Ychk[, r])
    same <- isTRUE(all.equal(f[!grepl("_t$", names(f))], l[!grepl("_t$", names(l))]))
    dif  <- max(abs(f[grepl("_t$", names(f))] - l[grepl("_t$", names(l))]))
    cat(sprintf("  series %d: same p, k and T_B: %s;  max |t difference| = %.1e\n", r, same, dif))
    if (!same || dif > 1e-6) stop("The fast grid search differs from lm() - please check.")
  }
}

# ---------------------------------------------------------------------
# PART 6: Experiments
# ---------------------------------------------------------------------
dgps <- data.frame(
  label    = c("A: no break",
               "B: sudden break (AO), delta = 20",
               "C: gradual break (IO), delta = 20",
               "D: smooth shift, gamma = 10",
               "E: level shift (delta = 40) + smooth shift (gamma = 10)"),
  delta_AO = c(0, 20,  0,  0, 40),
  delta_IO = c(0,  0, 20,  0,  0),
  gamma    = c(0,  0,  0, 10, 10),
  stringsAsFactors = FALSE)

# Random-number streams: one per block. The same streams are used in every
# experiment (common random numbers), so differences between DGPs and between
# rho = 1 and rho = 0.975 are not due to different random draws.
blocks  <- c(rep(block_size, n_sim %/% block_size), if (n_sim %% block_size > 0) n_sim %% block_size)
RNGkind("L'Ecuyer-CMRG"); set.seed(seed)
streams <- vector("list", length(blocks))
streams[[1]] <- .Random.seed
if (length(blocks) > 1) for (b in 2:length(blocks)) streams[[b]] <- nextRNGStream(streams[[b - 1]])

if (n_cores > 1) {
  cl <- makeCluster(n_cores)
  clusterExport(cl, c("tests", "n_obs", "theta", "p_max", "k_values", "trim",
                      "S_dgp", "DU_dgp", "arma11_matrix", "io_path", "simulate_dgp_matrix",
                      "aic_qr", "det_cache", "get_det", "grid_search_fast", "final_t_fast",
                      "get_stats_fast", "run_block"))
  invisible(clusterEvalQ(cl, det_cache <- new.env()))
}

cat(sprintf("\nSimulation: n = %d, p_max = %d, %d replications per DGP, %d core(s)\n",
            n_obs, p_max, n_sim, n_cores))
out <- list(); out_fixed <- list(); sel_out <- list(); all_stats <- list()
t_start <- Sys.time()
for (rho in c(1, 0.975)) {                              # rho = 1: size; rho = 0.975: power
  for (j in seq_len(nrow(dgps))) {
    args <- list(rho = rho, delta_AO = dgps$delta_AO[j], delta_IO = dgps$delta_IO[j], gamma = dgps$gamma[j])
    res <- if (n_cores > 1) {
      clusterMap(cl, run_block, blocks, streams, MoreArgs = args, SIMPLIFY = FALSE)
    } else {
      mapply(run_block, blocks, streams, MoreArgs = args, SIMPLIFY = FALSE)
    }
    st <- do.call(rbind, res)
    all_stats[[length(all_stats) + 1]] <- data.frame(rho = rho, DGP = substr(dgps$label[j], 1, 1), st)

    tv <- st[, paste0(tests, "_t"), drop = FALSE]
    # rejection rates with the grid-search response-surface critical values
    for (lev in colnames(cv)) {
      r <- colMeans(sweep(tv, 2, cv[, lev], "<"), na.rm = TRUE); names(r) <- tests
      out[[length(out) + 1]] <- data.frame(rho = rho, level = lev, DGP = dgps$label[j],
                                           t(round(r, 3)), check.names = FALSE)
    }
    # for comparison: 5% fixed-parameter response surface (Table 2b)
    r <- colMeans(sweep(tv, 2, cv_fixed5, "<"), na.rm = TRUE); names(r) <- tests
    out_fixed[[length(out_fixed) + 1]] <- data.frame(rho = rho, DGP = dgps$label[j], t(round(r, 3)),
                                                     check.names = FALSE)
    # what the grid search selected
    sel_out[[length(sel_out) + 1]] <- data.frame(
      rho = rho, DGP = substr(dgps$label[j], 1, 1),
      mean_p_ADF       = round(mean(st[, "ADF_LL"]), 2),
      share_k1_FADF    = round(mean(st[, "FADF_k"] == 1), 3),
      share_k1_FADF_SB = round(mean(st[, "FADF_SB_k"] == 1), 3),
      TB_within10_ADF_SB  = round(mean(abs(st[, "ADF_SB_TB"]  - TB_dgp) <= 10), 3),
      TB_within10_FADF_SB = round(mean(abs(st[, "FADF_SB_TB"] - TB_dgp) <= 10), 3))
    el <- as.numeric(difftime(Sys.time(), t_start, units = "mins"))
    cat(sprintf("rho = %.3f, %s: done (%.1f minutes so far)\n", rho, dgps$label[j], el))
  }
}
if (n_cores > 1) stopCluster(cl)
cat(sprintf("Total time: %.1f minutes\n", as.numeric(difftime(Sys.time(), t_start, units = "mins"))))

results       <- do.call(rbind, out)
results_fixed <- do.call(rbind, out_fixed)
selection     <- do.call(rbind, sel_out)
all_stats     <- do.call(rbind, all_stats)

# ---------------------------------------------------------------------
# PART 7: Output
# ---------------------------------------------------------------------
options(width = 200)
show <- function(r, l) print(results[results$rho == r & results$level == l, c("DGP", tests)], row.names = FALSE)
cat(sprintf("\n=== Empirical size (rho = 1), 5%% grid-search response-surface critical values, %d replications ===\n", n_sim))
show(1, "5%")
cat(sprintf("\n=== Empirical power (rho = 0.975), 5%% grid-search response-surface critical values, %d replications ===\n", n_sim))
show(0.975, "5%")
cat("\n=== Size and power at the 1% and 10% levels ===\n")
for (r in c(1, 0.975)) for (l in c("1%", "10%")) {
  cat(sprintf("\n-- %s, %s level --\n", if (r == 1) "Size (rho = 1)" else "Power (rho = 0.975)", l)); show(r, l)
}
cat("\n=== What the AIC grid search selected ===\n")
cat("(mean lag length of ADF; share of replications with k = 1; share with T_B within 10 months of the true break at 214)\n")
print(selection, row.names = FALSE)
cat("\n(For comparison) 5% rejection rates with the FIXED-parameter response surface (Table 2b, k = 1, lambda = 0.5).\n")
cat("These critical values ignore the grid search, so they over-reject for the grid-search tests:\n")
print(results_fixed, row.names = FALSE)

write.csv(results,       "size_power_breaks_5dgp_rsgrid.csv",          row.names = FALSE)
write.csv(results_fixed, "size_power_breaks_5dgp_fixedRS_compare.csv", row.names = FALSE)
write.csv(selection,     "size_power_breaks_5dgp_selection.csv",       row.names = FALSE)
saveRDS(all_stats,       "size_power_breaks_5dgp_rsgrid_tstats.rds")   # all t-values, p, k and T_B
cat("\nDone. Results saved to size_power_breaks_5dgp_rsgrid.csv (all levels),\n",
    "size_power_breaks_5dgp_selection.csv and size_power_breaks_5dgp_rsgrid_tstats.rds.\n", sep = "")
