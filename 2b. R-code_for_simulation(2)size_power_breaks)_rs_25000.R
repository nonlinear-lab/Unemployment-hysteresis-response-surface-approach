# =====================================================================
# MONTE CARLO SIMULATION: SIZE AND POWER WHEN THE DATA CONTAIN
# A STRUCTURAL BREAK AND/OR A SMOOTH (FOURIER) SHIFT  -- FAST VERSION
# T = 428, theta = 0.24, p = 1, k = 1, lambda = 0.5
#
# 5% critical values: from the RESPONSE SURFACES (Table 2b),
#   q(T) = theta_inf + theta_1/T + theta_2/T^2 + theta_3/T^3,  T = n - 2 = 426
#
# Table 2b
# ADF	ADF test (only one row)	   −3.414, −2.65, −247.77, 6983.01
# FADF	k = 1	                   −4.264, −10.62, 74.34, −3198.75
# ADF-SB	λ = 0.5	               −3.716, −4.86, −51.84, 329.52
# FADF-SB	k = 1, λ = 0.5	       −4.483, −11.51, 173.77, −7052.13
# ARNN-ADF	ARNN-ADF test        −2.796, −3.36, 371.38, −10552.10
#
# Five DGPs:
#   A: no break
#   B: sudden level break (AO),            delta_AO = 20
#   C: gradual structural break (IO),      delta_IO = 20
#   D: smooth shift (Fourier),             gamma    = 10
#   E: level shift + smooth shift:  y_t = x_t + 40*DU_t + 10*S_t
# Five tests: ADF, FADF, ADF-SB, FADF-SB, ARNN-ADF
#
# FAST VERSION
#   - All replications of one DGP are simulated together as the columns
#     of a matrix (same random numbers, in the same order, as the
#     original code with the same seed).
#   - The t-values are computed with matrix algebra (Frisch-Waugh-Lovell)
#     instead of 5 lm() calls per series. They are identical to lm();
#     a check against lm() is run before the simulation.
# =====================================================================

setwd("C:/R/arnn")

# ---------------------------------------------------------------------
# PART 1: Settings
# ---------------------------------------------------------------------
set.seed(123)
n_obs      <- 428
n_sim      <- 25000                  # replications (the original code used 5000)
chunk_size <- 5000                   # series computed together; use 2000 if memory is short
theta      <- 0.24
k_test     <- 1                      # Fourier frequency in the DGP and in FADF / FADF-SB
lam        <- 0.5                    # break fraction (true and assumed)
TB         <- floor(lam * n_obs)     # 214
check_with_lm <- TRUE                # compare the fast t-values with lm() first

# Response surface coefficients, 5% level (Table 2b)
rs5 <- rbind(
  ADF      = c(-3.4143,  -2.6485, -247.7749,   6983.0123),
  FADF     = c(-4.2641, -10.6173,   74.3361,  -3198.7542),   # k = 1
  ADF_SB   = c(-3.7159,  -4.8559,  -51.8396,    329.5197),   # lambda = 0.5
  FADF_SB  = c(-4.4828, -11.5080,  173.7746,  -7052.1331),   # k = 1, lambda = 0.5
  ARNN_ADF = c(-2.7963,  -3.3588,  371.3791, -10552.0970))
T_reg <- n_obs - 2
cv5 <- drop(rs5 %*% c(1, 1 / T_reg, 1 / T_reg^2, 1 / T_reg^3))
cv5_old <- c(ADF = -3.450, FADF = -4.293, ADF_SB = -3.699, FADF_SB = -4.498, ARNN_ADF = -2.863)
cat("5% critical values for n = 428 (T = 426):\n")
print(rbind(response_surface = round(cv5, 3), old_Table_A1 = cv5_old))

tt   <- 1:n_obs
sinf <- sin(2 * pi * k_test * tt / n_obs)   # S_t
cosf <- cos(2 * pi * k_test * tt / n_obs)
DU   <- as.numeric(tt > TB)                 # level-shift dummy
DTB  <- as.numeric(tt == TB + 1)            # one-time pulse dummy

# ---------------------------------------------------------------------
# PART 2: Data generating processes (m series at once, as columns)
#   x_t = rho * x_{t-1} + e_t + theta * e_{t-1},  x_1 = e_1   (ARMA(1,1))
#   y_t = x_t + delta_AO*DU_t + g_t (IO path) + gamma*S_t
# ---------------------------------------------------------------------
arma11_matrix <- function(n, m, rho, theta) {
  e <- matrix(rnorm(n * m), n, m)   # column j = the j-th series of the original loop
  x <- e
  for (t in 2:n) x[t, ] <- rho * x[t - 1, ] + e[t, ] + theta * e[t - 1, ]
  x
}

io_path <- function(n, rho, delta_IO) {
  if (rho == 1) return(delta_IO * DU)        # null: one-time jump
  g <- numeric(n)
  for (t in 2:n) g[t] <- rho * g[t-1] + (1 - rho) * delta_IO * DU[t]
  g
}

simulate_dgp_matrix <- function(n, m, rho, theta, delta_AO = 0, delta_IO = 0, gamma = 0) {
  y   <- arma11_matrix(n, m, rho, theta)
  det <- delta_AO * DU + gamma * sinf
  if (delta_IO != 0) det <- det + io_path(n, rho, delta_IO)
  y + det                                    # det (length n) is added to every column
}

# ---------------------------------------------------------------------
# PART 3: Test statistics (p = 1) for all columns of Y at once
#   Same regressions as the original get_stats():
#   ADF:      dy_t ~ const + trend + y_{t-1} + dy_{t-1}
#   FADF:     ... + sin + cos
#   ADF-SB:   ... + DTB + DU
#   FADF-SB:  ... + sin + cos + DTB + DU
#   ARNN-ADF: dy_t ~ const + trend + y_{t-1} + y_{t-1}^2 + y_{t-1}^3 + dy_{t-1}
# ---------------------------------------------------------------------
idx1 <- 3:n_obs
N    <- n_obs - 2
B <- cbind(const = 1, trend = tt[idx1] / n_obs,     # scaling the trend does not change t
           sin = sinf[idx1], cos = cosf[idx1], dtb = DTB[idx1], du = DU[idx1])
det_sets <- list(ADF     = c("const", "trend"),
                 FADF    = c("const", "trend", "sin", "cos"),
                 ADF_SB  = c("const", "trend", "dtb", "du"),
                 FADF_SB = c("const", "trend", "sin", "cos", "dtb", "du"))
# R'R = D'D  =>  Q = D R^{-1} is an orthonormal basis of D and Q'x = R^{-T} D'x
Rchol <- lapply(det_sets, function(cl) chol(crossprod(B[, cl, drop = FALSE])))
Q2    <- qr.Q(qr(B[, c("const", "trend")]))

fast_stats <- function(Y) {
  n  <- nrow(Y)
  yd <- Y[3:n, , drop = FALSE] - Y[2:(n-1), , drop = FALSE]   # dy_t (dependent)
  x1 <- Y[2:(n-1), , drop = FALSE]                            # y_{t-1}
  x2 <- x1 - Y[1:(n-2), , drop = FALSE]                       # dy_{t-1}
  out <- matrix(NA_real_, ncol(Y), 5, dimnames = list(NULL, names(cv5)))

  # ---- ADF, FADF, ADF-SB, FADF-SB ----
  s_yy <- colSums(yd * yd); s_11 <- colSums(x1 * x1); s_22 <- colSums(x2 * x2)
  s_y1 <- colSums(yd * x1); s_y2 <- colSums(yd * x2); s_12 <- colSums(x1 * x2)
  Py <- crossprod(B, yd); P1 <- crossprod(B, x1); P2 <- crossprod(B, x2)
  for (nm in names(det_sets)) {
    cl <- det_sets[[nm]]; R <- Rchol[[nm]]
    zy <- backsolve(R, Py[cl, , drop = FALSE], transpose = TRUE)
    z1 <- backsolve(R, P1[cl, , drop = FALSE], transpose = TRUE)
    z2 <- backsolve(R, P2[cl, , drop = FALSE], transpose = TRUE)
    a  <- s_11 - colSums(z1 * z1); cc <- s_22 - colSums(z2 * z2); b <- s_12 - colSums(z1 * z2)
    p  <- s_y1 - colSums(zy * z1); q  <- s_y2 - colSums(zy * z2); s <- s_yy - colSums(zy * zy)
    det   <- a * cc - b * b
    beta1 <- (cc * p - b * q) / det
    beta2 <- (a * q - b * p) / det
    rss   <- s - beta1 * p - beta2 * q
    out[, nm] <- beta1 / sqrt(rss / (N - length(cl) - 2) * cc / det)
  }

  # ---- ARNN-ADF (Gram-Schmidt across all series, two passes) ----
  resD <- function(X) X - Q2 %*% crossprod(Q2, X)
  proj_out <- function(W, Z) W - Z * rep(colSums(Z * W) / colSums(Z * Z), each = N)
  Z <- list(resD(x2), resD(x1 * x1), resD(x1 * x1 * x1))
  for (j in 2:3) for (pass in 1:2) for (l in 1:(j - 1)) Z[[j]] <- proj_out(Z[[j]], Z[[l]])
  u1 <- resD(x1); uy <- resD(yd)
  for (pass in 1:2) for (l in 1:3) { u1 <- proj_out(u1, Z[[l]]); uy <- proj_out(uy, Z[[l]]) }
  a     <- colSums(u1 * u1)
  beta1 <- colSums(u1 * uy) / a
  rss   <- colSums((uy - u1 * rep(beta1, each = N))^2)
  out[, "ARNN_ADF"] <- beta1 / sqrt(rss / (N - 6) / a)
  out
}

# Original lm() statistics (used only for the check)
get_stats <- function(y) {
  n <- length(y); dy <- diff(y)
  idx1 <- 3:n; idx2 <- 2:(n - 1); idx3 <- 1:(n - 2)
  y_dep <- dy[idx2]; ylag <- y[idx2]; dylag <- dy[idx3]; trend <- tt[idx1]
  t1 <- summary(lm(y_dep ~ trend + ylag + dylag))$coefficients["ylag", "t value"]
  t2 <- summary(lm(y_dep ~ trend + sinf[idx1] + cosf[idx1] + ylag + dylag))$coefficients["ylag", "t value"]
  t3 <- summary(lm(y_dep ~ trend + DTB[idx1] + DU[idx1] + ylag + dylag))$coefficients["ylag", "t value"]
  t4 <- summary(lm(y_dep ~ trend + sinf[idx1] + cosf[idx1] + DTB[idx1] + DU[idx1] + ylag + dylag))$coefficients["ylag", "t value"]
  y2 <- ylag^2; y3 <- ylag^3
  t5 <- summary(lm(y_dep ~ trend + ylag + y2 + y3 + dylag))$coefficients["ylag", "t value"]
  c(ADF = t1, FADF = t2, ADF_SB = t3, FADF_SB = t4, ARNN_ADF = t5)
}

# ---------------------------------------------------------------------
# CHECK: fast t-values vs lm() (does not change the random numbers below)
# ---------------------------------------------------------------------
if (check_with_lm) {
  seed_state <- .Random.seed
  Ychk <- cbind(simulate_dgp_matrix(n_obs, 5, 1, theta, delta_AO = 40, gamma = 10),
                simulate_dgp_matrix(n_obs, 5, 0.975, theta, delta_IO = 20))
  dif <- max(abs(fast_stats(Ychk) - t(apply(Ychk, 2, get_stats))))
  cat(sprintf("Check: max |fast - lm| over 5 tests x 10 series = %.2e\n", dif))
  if (!(dif < 1e-6)) stop("Fast statistics differ from lm() - please check.")
  .Random.seed <- seed_state
}

# ---------------------------------------------------------------------
# PART 4: Experiments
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
  stringsAsFactors = FALSE
)

out <- list(); out_old <- list()
t_start <- Sys.time()
for (rho in c(1, 0.975)) {                 # rho = 1: size; rho = 0.975: power
  for (j in seq_len(nrow(dgps))) {
    stats <- matrix(NA_real_, n_sim, 5)
    done <- 0
    while (done < n_sim) {
      m <- min(chunk_size, n_sim - done)
      stats[done + 1:m, ] <- fast_stats(simulate_dgp_matrix(n_obs, m, rho, theta,
                                       dgps$delta_AO[j], dgps$delta_IO[j], dgps$gamma[j]))
      done <- done + m
    }
    r     <- colMeans(sweep(stats, 2, cv5,     "<"))   # response-surface critical values
    r_old <- colMeans(sweep(stats, 2, cv5_old, "<"))   # old Table A1 critical values
    names(r) <- names(r_old) <- names(cv5)
    out[[length(out) + 1]]         <- data.frame(rho = rho, DGP = dgps$label[j], t(round(r, 3)), check.names = FALSE)
    out_old[[length(out_old) + 1]] <- data.frame(rho = rho, DGP = dgps$label[j], t(round(r_old, 3)), check.names = FALSE)
    cat(sprintf("rho = %.3f, %s: done\n", rho, dgps$label[j]))
  }
}
cat(sprintf("Total time: %.1f seconds\n", as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
results     <- do.call(rbind, out)
results_old <- do.call(rbind, out_old)

options(width = 200)
cat(sprintf("\n=== Empirical size (rho = 1), response-surface 5%% critical values, %d replications ===\n", n_sim))
print(results[results$rho == 1, ], row.names = FALSE)
cat(sprintf("\n=== Empirical power (rho = 0.975), response-surface 5%% critical values, %d replications ===\n", n_sim))
print(results[results$rho == 0.975, ], row.names = FALSE)
cat("\n(For comparison) size and power with the old Table A1 critical values:\n")
print(results_old, row.names = FALSE)

write.csv(results,     "size_power_breaks_5dgp_RS.csv",     row.names = FALSE)
write.csv(results_old, "size_power_breaks_5dgp_oldCV.csv",  row.names = FALSE)
