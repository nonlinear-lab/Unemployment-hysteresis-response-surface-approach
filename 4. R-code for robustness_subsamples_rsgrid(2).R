# =====================================================================
# Robustness check (Table 7): unit root tests on sub-samples
#   Full sample : 1991M01-2026M08
#   Pre-COVID   : 1991M01-2019M12
#   Post-COVID  : 2020M01-2026M08
#
# Same five tests and the same AIC grid search as the main analysis.
# FAST VERSION: one QR decomposition per (k, TB) gives the AIC of all lag
# lengths at once (same selections and AIC values as lm()).
# Critical values are computed from the RESPONSE SURFACE (no simulation):
#   q(T) = theta_inf + theta_1/T + theta_2/T^2 + theta_3/T^3,  T = n - 2
#
# Two sets of critical values are reported:
#   (A) Main: grid-search response surface (coefficients from
#       grid_response_surface_crtical_value1.xlsx, entered in PART 4) at the
#       actual sample size n of each period; allows for the AIC selection
#       of k, T_B and p.
#   (B) Check ("RS"): response-surface value q(n - 2) at the selected
#       k and nearest lambda (fixed-parameter critical values, Panel A type)
# =====================================================================

library(lmtest)

setwd("C:/R/arnn")

# ---------------------------------------------------------------------
# PART 0: Settings
# ---------------------------------------------------------------------
my_data   <- read.csv("OECD(1).csv")
my_data   <- my_data[, c("France", "Germany", "UK", "US")]
countries <- colnames(my_data)

start_year  <- 1991          # row 1 of the CSV = 1991M01
start_month <- 1

k_values <- c(1, 2, 3)       # Fourier frequencies
trim     <- 0.15             # 15% trimming for the break date


tests <- c("ADF", "FADF", "ADF_SB", "FADF_SB", "ARNN_ADF")

# Missing values inside a sample (US 2025M10):
#   "omit"        = drop the month, as na.omit() in the main analysis (Table 6)
#   "interpolate" = fill by linear interpolation between neighbouring months
na_method <- "omit"

# Schwert (1989) maximum lag: floor(12 * (T/100)^(1/4))
schwert <- function(n) floor(12 * (n / 100)^(1 / 4))

# Row number of a given year and month (row 1 = start_year M start_month)
ym_to_row <- function(year, month) {
  (year - start_year) * 12 + (month - start_month) + 1
}

# Calendar date of a row number
row_to_date <- function(r) {
  m <- (start_month - 1) + (r - 1)
  sprintf("%dM%02d", start_year + m %/% 12, m %% 12 + 1)
}

n_rows <- nrow(my_data)
cat("Rows in data:", n_rows, " (", row_to_date(1), "to", row_to_date(n_rows), ")\n")

periods <- list(
  Full       = c(ym_to_row(1991, 1), min(ym_to_row(2026, 8),  n_rows)),
  Pre_COVID  = c(ym_to_row(1991, 1), min(ym_to_row(2019, 12), n_rows)),
  Post_COVID = c(ym_to_row(2020, 1), min(ym_to_row(2026, 8),  n_rows))
)


# ---------------------------------------------------------------------
# PART 2: AIC and the five test regressions (same as main analysis)
# ---------------------------------------------------------------------
aic_lm <- function(mod) {
  e    <- mod$residuals
  nobs <- length(e)
  K    <- sum(!is.na(coef(mod)))       # estimated coefficients (drops aliased ones)
  ssr  <- sum(e^2)
  log(ssr / nobs) + 2 * K / nobs
}

prep_data <- function(y, LL, start) {
  n     <- length(y)
  dy    <- c(NA, diff(y))
  tt    <- 1:n
  idx   <- start:n
  lags  <- matrix(sapply(1:LL, function(i) dy[idx - i]), ncol = LL)
  list(n = n, tt = tt, idx = idx,
       y_dep = dy[idx], trend = tt[idx], ylag = y[idx - 1], lags = lags)
}

reg_adf <- function(y, LL, start) {
  d <- prep_data(y, LL, start)
  y_dep <- d$y_dep; trend <- d$trend; ylag <- d$ylag; lags <- d$lags
  lm(y_dep ~ trend + ylag + lags)
}

reg_fadf <- function(y, LL, start, k) {
  d <- prep_data(y, LL, start)
  y_dep <- d$y_dep; trend <- d$trend; ylag <- d$ylag; lags <- d$lags
  sinf <- sin((2 * pi * d$tt * k) / d$n)[d$idx]
  cosf <- cos((2 * pi * d$tt * k) / d$n)[d$idx]
  lm(y_dep ~ trend + sinf + cosf + ylag + lags)
}

reg_adf_sb <- function(y, LL, start, TB) {
  d <- prep_data(y, LL, start)
  y_dep <- d$y_dep; trend <- d$trend; ylag <- d$ylag; lags <- d$lags
  dbp <- as.numeric(d$tt[d$idx] == TB + 1)
  du  <- as.numeric(d$tt[d$idx] >  TB)
  lm(y_dep ~ trend + dbp + du + ylag + lags)
}

reg_fadf_sb <- function(y, LL, start, k, TB) {
  d <- prep_data(y, LL, start)
  y_dep <- d$y_dep; trend <- d$trend; ylag <- d$ylag; lags <- d$lags
  sinf <- sin((2 * pi * d$tt * k) / d$n)[d$idx]
  cosf <- cos((2 * pi * d$tt * k) / d$n)[d$idx]
  dbp  <- as.numeric(d$tt[d$idx] == TB + 1)
  du   <- as.numeric(d$tt[d$idx] >  TB)
  lm(y_dep ~ trend + sinf + cosf + dbp + du + ylag + lags)
}

reg_arnn <- function(y, LL, start) {
  d <- prep_data(y, LL, start)
  y_dep <- d$y_dep; trend <- d$trend; ylag <- d$ylag; lags <- d$lags
  y1y1   <- ylag * ylag
  y1y1y1 <- y1y1 * ylag
  lm(y_dep ~ trend + ylag + y1y1 + y1y1y1 + lags)
}

t_ylag <- function(mod) summary(mod)$coefficients["ylag", "t value"]

# ---------------------------------------------------------------------
# PART 3: Grid search (p_max depends on the sample size)
#   For each k and TB the regressors are put in one matrix in nested order
#     [deterministic terms, y_{t-1} (and y^2, y^3 for ARNN), dy_{t-1}, ..., dy_{t-p_max}]
#   One QR decomposition then gives the SSR of ALL lag lengths 1..p_max:
#     SSR(LL) = SSR(p_max) + sum of squared Q'y elements beyond column c(LL).
#   This replaces p_max separate lm() calls and gives the same AIC values.
#   If a regressor matrix is not of full rank (rare), lm() is used instead.
# ---------------------------------------------------------------------
grid_search <- function(y, test, p_max) {
  n     <- length(y)
  start <- p_max + 2                                        # common sample
  k_grid  <- if (test %in% c("FADF", "FADF_SB")) k_values else NA
  TB_low  <- max(floor(trim * n), start + 1)                # break inside the sample
  TB_grid <- if (test %in% c("ADF_SB", "FADF_SB")) TB_low:ceiling((1 - trim) * n) else NA

  tt    <- 1:n
  dy    <- c(NA, diff(y))
  idx   <- start:n
  N     <- length(idx)
  y_dep <- dy[idx]
  ylag  <- y[idx - 1]
  lags  <- matrix(sapply(1:p_max, function(i) dy[idx - i]), ncol = p_max)
  stoch <- if (test == "ARNN_ADF") cbind(ylag, ylag^2, ylag^3) else cbind(ylag)

  best <- list(aic = Inf)
  for (k in k_grid) {
    for (TB in TB_grid) {
      D <- cbind(1, tt[idx])
      if (!is.na(k))  D <- cbind(D, sin((2 * pi * tt * k) / n)[idx], cos((2 * pi * tt * k) / n)[idx])
      if (!is.na(TB)) D <- cbind(D, as.numeric(tt[idx] == TB + 1), as.numeric(tt[idx] > TB))
      X  <- cbind(D, stoch, lags)
      c0 <- ncol(D) + ncol(stoch)                           # columns before the lags
      qx <- qr(X)
      if (qx$rank == ncol(X) && all(qx$pivot == seq_len(ncol(X)))) {
        qty  <- qr.qty(qx, y_dep)
        ssr_full <- sum(qty[-seq_len(ncol(X))]^2)
        q2   <- qty[seq_len(ncol(X))]^2
        tail <- rev(cumsum(rev(q2)))                        # tail[j] = sum(q2[j:ncol])
        ssr  <- ssr_full + c(tail[(c0 + 2):ncol(X)], 0)     # LL = 1..p_max
        K    <- c0 + 1:p_max                                # number of coefficients
        aic  <- log(ssr / N) + 2 * K / N
      } else {                                              # fallback: lm() for each LL
        aic <- sapply(1:p_max, function(LL) {
          m <- lm(y_dep ~ X[, 1:(c0 + LL)] - 1)
          log(sum(m$residuals^2) / N) + 2 * sum(!is.na(coef(m))) / N })
      }
      LL <- which.min(aic)
      if (aic[LL] < best$aic) best <- list(aic = aic[LL], LL = LL, k = k, TB = TB)
    }
  }
  best
}

final_model <- function(y, test, sel) {
  start <- sel$LL + 2
  switch(test,
    ADF      = reg_adf(y, sel$LL, start),
    FADF     = reg_fadf(y, sel$LL, start, sel$k),
    ADF_SB   = reg_adf_sb(y, sel$LL, start, sel$TB),
    FADF_SB  = reg_fadf_sb(y, sel$LL, start, sel$k, sel$TB),
    ARNN_ADF = reg_arnn(y, sel$LL, start))
}


# ---------------------------------------------------------------------
# PART 4: Critical values
# Fixed-parameter response-surface coefficients (Appendix, Table 2 a-c;
#   25,000 replications) - used only for the comparison column signif_RS
#   q(T) = th_inf + th_1/T + th_2/T^2 + th_3/T^3,  T = n - 2
#   level: 1, 5, 10 (%);  k = Fourier frequency;  omega = break fraction
# ---------------------------------------------------------------------
rs_coef <- read.table(header = TRUE, text = "
test      k  omega level   th_inf      th_1        th_2          th_3
ADF       NA    NA    1   -3.9598    -7.2676   -331.9530     9937.3081
ADF       NA    NA    5   -3.4143    -2.6485   -247.7749     6983.0123
ADF       NA    NA   10   -3.1292    -1.8355   -111.1596     2782.1325
FADF       1    NA    1   -4.7884   -18.7754    175.9460    -7331.2980
FADF       1    NA    5   -4.2641   -10.6173     74.3361    -3198.7542
FADF       1    NA   10   -3.9929    -7.0690    -24.9867      603.9739
FADF       2    NA    1   -4.5594    -7.3439   -916.1725    26967.4263
FADF       2    NA    5   -3.9784    -5.9978   -146.2753     2849.8478
FADF       2    NA   10   -3.6694    -4.0631    -59.4559     1133.7291
FADF       3    NA    1   -4.3539    -7.6336   -128.6984     4016.3587
FADF       3    NA    5   -3.7515    -1.2016    -90.0568     4487.4565
FADF       3    NA   10   -3.4302     1.1884    -10.5306     2353.1071
ADF_SB    NA   0.1    1   -4.2063   -10.4665    595.5815   -15432.3046
ADF_SB    NA   0.1    5   -3.6456    -3.1904    533.3056   -15381.6542
ADF_SB    NA   0.1   10   -3.3505    -1.6313    627.0201   -19362.1372
ADF_SB    NA   0.2    1   -4.2989    -8.4409   -395.4815    12567.9322
ADF_SB    NA   0.2    5   -3.7429    -4.1595    -13.5843     -361.8178
ADF_SB    NA   0.2   10   -3.4531    -1.4427    -41.7027     1220.6715
ADF_SB    NA   0.3    1   -4.3078   -10.6546    -74.1393    -1161.7173
ADF_SB    NA   0.3    5   -3.7590    -2.3543   -390.2020    10429.9383
ADF_SB    NA   0.3   10   -3.4632    -2.4013   -126.9232     3417.5126
ADF_SB    NA   0.4    1   -4.2884    -9.2056   -311.3002     6849.9809
ADF_SB    NA   0.4    5   -3.7318    -4.1706   -189.2604     4725.5530
ADF_SB    NA   0.4   10   -3.4390    -1.5262   -212.2079     5552.1322
ADF_SB    NA   0.5    1   -4.2798    -9.3433   -217.8228     4531.5615
ADF_SB    NA   0.5    5   -3.7159    -4.8559    -51.8396      329.5197
ADF_SB    NA   0.5   10   -3.4203    -2.7227    -64.2534     1838.9705
ADF_SB    NA   0.6    1   -4.2902    -9.0992   -239.7298     3977.2572
ADF_SB    NA   0.6    5   -3.7303    -4.3212   -159.9741     4387.9680
ADF_SB    NA   0.6   10   -3.4355    -2.6726    -95.7139     3002.4925
ADF_SB    NA   0.7    1   -4.3075   -11.9057     65.1158    -4024.4836
ADF_SB    NA   0.7    5   -3.7506    -5.7633    -57.1558     2115.9744
ADF_SB    NA   0.7   10   -3.4592    -3.7551    -12.1383      931.4953
ADF_SB    NA   0.8    1   -4.2932   -12.9458    167.8744    -6743.8120
ADF_SB    NA   0.8    5   -3.7433    -4.7821     25.7426    -2958.7370
ADF_SB    NA   0.8   10   -3.4503    -3.5358    143.9473    -5329.5250
ADF_SB    NA   0.9    1   -4.2218    -1.8288   -867.7407    29342.7311
ADF_SB    NA   0.9    5   -3.6536     1.3536   -501.1090    17611.3460
ADF_SB    NA   0.9   10   -3.3605     4.4321   -604.2482    20868.0738
FADF_SB    1   0.1    1   -5.0067   -19.2892    465.0539   -11534.4573
FADF_SB    1   0.1    5   -4.4714   -12.2495    681.1428   -17724.2314
FADF_SB    1   0.1   10   -4.1933    -8.2695    616.3647   -16452.0889
FADF_SB    2   0.1    1   -4.8463   -20.6410    984.3774   -29868.3811
FADF_SB    2   0.1    5   -4.2767    -9.5747    611.8284   -17180.2162
FADF_SB    2   0.1   10   -3.9723    -5.7681    615.3817   -17909.1898
FADF_SB    3   0.1    1   -4.6375   -13.2965    829.8680   -21714.9142
FADF_SB    3   0.1    5   -4.0312    -4.5785    871.5395   -22996.1230
FADF_SB    3   0.1   10   -3.7045    -0.2107    816.4482   -21643.1245
FADF_SB    1   0.2    1   -5.0011   -19.5831    271.9421   -11143.1968
FADF_SB    1   0.2    5   -4.4647   -11.3562    282.3245    -9292.4592
FADF_SB    1   0.2   10   -4.1852    -6.7155    122.2838    -3339.8614
FADF_SB    2   0.2    1   -4.9201   -16.2014   -350.5083     8855.7412
FADF_SB    2   0.2    5   -4.3571    -9.4822   -201.0700     5983.3222
FADF_SB    2   0.2   10   -4.0605    -6.9824      0.6893     -579.7243
FADF_SB    3   0.2    1   -4.7159   -11.5598     75.4856    -4097.9480
FADF_SB    3   0.2    5   -4.1196    -3.5799     71.6989     -838.9155
FADF_SB    3   0.2   10   -3.8021    -0.7310    233.4282    -5336.9012
FADF_SB    1   0.3    1   -5.0271   -17.4535     38.1171    -6577.9558
FADF_SB    1   0.3    5   -4.4932    -8.9597    -32.3430    -1048.4215
FADF_SB    1   0.3   10   -4.2117    -6.5130     91.4767    -4175.4868
FADF_SB    2   0.3    1   -4.9127   -14.2554   -455.2322    10721.0625
FADF_SB    2   0.3    5   -4.3540    -6.0822   -439.0325    11604.7776
FADF_SB    2   0.3   10   -4.0536    -4.3072   -271.2580     7565.4258
FADF_SB    3   0.3    1   -4.7225   -11.1354   -103.8296     1040.6490
FADF_SB    3   0.3    5   -4.1335    -4.0599    -26.2484      798.0352
FADF_SB    3   0.3   10   -3.8197    -0.3662   -103.0011     4753.3214
FADF_SB    1   0.4    1   -5.0346   -15.0356   -415.9037     7804.5799
FADF_SB    1   0.4    5   -4.4918   -13.3077    333.0844   -11263.2935
FADF_SB    1   0.4   10   -4.2162    -7.9392     98.8046    -3714.8853
FADF_SB    2   0.4    1   -4.8419   -10.6225   -525.4847    12886.6844
FADF_SB    2   0.4    5   -4.2646    -4.2076   -344.4996     9494.6010
FADF_SB    2   0.4   10   -3.9521    -3.8763     33.8676    -1615.1850
FADF_SB    3   0.4    1   -4.7234    -6.5626   -691.4090    17072.5957
FADF_SB    3   0.4    5   -4.1148    -5.1980    -22.5397      173.3606
FADF_SB    3   0.4   10   -3.7959    -1.6989    -64.6748     2364.3460
FADF_SB    1   0.5    1   -5.0234   -17.9770     98.2124    -8484.3216
FADF_SB    1   0.5    5   -4.4828   -11.5080    173.7746    -7052.1331
FADF_SB    1   0.5   10   -4.2063    -7.1682     83.3567    -3829.6142
FADF_SB    2   0.5    1   -4.7617    -7.4970   -491.9290    13594.4986
FADF_SB    2   0.5    5   -4.1634    -2.6697   -136.9975     4619.5227
FADF_SB    2   0.5   10   -3.8410    -1.4929    144.7704    -3153.4481
FADF_SB    3   0.5    1   -4.7096   -13.6725     51.3522    -2902.7732
FADF_SB    3   0.5    5   -4.1165    -5.2181     21.7519     -986.5215
FADF_SB    3   0.5   10   -3.7983    -1.0026    -56.8481     1711.9769
FADF_SB    1   0.6    1   -5.0269   -20.6741    254.8689   -11809.8897
FADF_SB    1   0.6    5   -4.4937   -12.2165    234.2450    -9037.1052
FADF_SB    1   0.6   10   -4.2161    -8.1561    149.0408    -5449.0232
FADF_SB    2   0.6    1   -4.8388   -11.4512   -361.2845    11098.7600
FADF_SB    2   0.6    5   -4.2636    -3.0970   -345.7066    11492.3494
FADF_SB    2   0.6   10   -3.9523    -1.8878    -47.4492     2663.5016
FADF_SB    3   0.6    1   -4.7105   -11.1548   -193.1651     2322.2930
FADF_SB    3   0.6    5   -4.1151    -4.2671   -122.5550     3385.2741
FADF_SB    3   0.6   10   -3.7958    -1.5027    -71.3075     3322.0041
FADF_SB    1   0.7    1   -5.0296   -15.6478   -287.7793     5436.3522
FADF_SB    1   0.7    5   -4.4896   -10.2355     37.7807    -3191.7511
FADF_SB    1   0.7   10   -4.2112    -5.8589    -96.0898     1922.7863
FADF_SB    2   0.7    1   -4.9060   -18.2235    213.1620   -10266.7768
FADF_SB    2   0.7    5   -4.3473    -9.8321    150.7171    -6519.2659
FADF_SB    2   0.7   10   -4.0462    -8.3532    378.0076   -12602.5032
FADF_SB    3   0.7    1   -4.7165   -15.3044    263.4849    -9091.9095
FADF_SB    3   0.7    5   -4.1302    -4.6237    -99.2419     4883.6157
FADF_SB    3   0.7   10   -3.8173    -0.9994   -104.9104     4734.0635
FADF_SB    1   0.8    1   -5.0087   -14.7105   -322.6550     7672.6022
FADF_SB    1   0.8    5   -4.4680    -9.0373      8.1449    -1067.2619
FADF_SB    1   0.8   10   -4.1846    -6.5647    103.6934    -2569.5004
FADF_SB    2   0.8    1   -4.9182   -17.8944    -78.2971    -1856.7684
FADF_SB    2   0.8    5   -4.3626    -8.2121   -301.9103     7934.5935
FADF_SB    2   0.8   10   -4.0609    -7.4664      9.0644     -722.6659
FADF_SB    3   0.8    1   -4.7161   -10.7491    -67.1749      -90.7487
FADF_SB    3   0.8    5   -4.1203    -3.4312    -18.5528     1867.9835
FADF_SB    3   0.8   10   -3.8048     1.6014   -140.7962     5634.5134
FADF_SB    1   0.9    1   -5.0166   -14.4945   -311.2515     9185.3111
FADF_SB    1   0.9    5   -4.4789    -7.2779   -148.9735     6062.6858
FADF_SB    1   0.9   10   -4.2016    -2.6521   -325.5098    12670.9605
FADF_SB    2   0.9    1   -4.8619    -9.9810   -783.4719    23233.2281
FADF_SB    2   0.9    5   -4.2883    -3.3584   -637.3096    21504.4125
FADF_SB    2   0.9   10   -3.9808    -0.9537   -477.7766    16286.1785
FADF_SB    3   0.9    1   -4.6538    -3.5326   -875.6108    31214.2834
FADF_SB    3   0.9    5   -4.0446     3.9913   -707.7958    27049.3503
FADF_SB    3   0.9   10   -3.7167     6.9139   -582.2910    23333.6709
ARNN_ADF  NA    NA    1   -3.4997    -1.9732   -247.5995     6894.5835
ARNN_ADF  NA    NA    5   -2.7963    -3.3588    371.3791   -10552.0970
ARNN_ADF  NA    NA   10   -2.4260    -0.1821    198.2397    -5903.6171
")

# Response-surface critical values (1%, 5%, 10%) for sample size n
rs_cv <- function(test, n, k = NA, omega = NA) {
  Tn  <- n - 2                                   # T = n - 2, as in the response surface
  sel <- rs_coef$test == test
  if (test %in% c("FADF", "FADF_SB"))   sel <- sel & rs_coef$k == k
  if (test %in% c("ADF_SB", "FADF_SB")) sel <- sel & abs(rs_coef$omega - omega) < 1e-8
  r <- rs_coef[sel, ]
  r <- r[order(r$level), ]
  stopifnot(nrow(r) == 3)
  q <- r$th_inf + r$th_1 / Tn + r$th_2 / Tn^2 + r$th_3 / Tn^3
  setNames(q, c("cv_1", "cv_5", "cv_10"))
}

# Nearest break fraction omega in 0.1, ..., 0.9
nearest_omega <- function(TB, n) min(max(round(10 * TB / n), 1), 9) / 10


# ---------------------------------------------------------------------
# Grid-search response surface: critical values for the tests WITH the
# AIC grid search (k, T_B and p selected by AIC; p_max = int{12 (n/100)^(1/4)};
# 15% trimming), for any sample size n
#   q(T) = theta_inf + theta_1/T + theta_2/T^2 + theta_3/T^3,  T = n - 2
# Coefficients: file "grid_response_surface_crtical_value1.xlsx"
#   (OLS on 200 observations per level: 10 sample sizes x 20 experiments)
# ---------------------------------------------------------------------
rs_grid <- read.table(header = TRUE, stringsAsFactors = FALSE, text = "
test      level  theta_inf    theta_1      theta_2         theta_3
ADF       1%     -3.9481     -50.0233     949.7930      -6989.0250
ADF       5%     -3.4130     -25.4263    -136.6015       7743.9870
ADF       10%    -3.1256     -21.0162      82.2963      -3261.3395
FADF      1%     -4.8920    -128.0941    8083.4793    -195910.5380
FADF      5%     -4.3838     -92.3162    4183.3936     -67752.7580
FADF      10%    -4.1321     -67.8548    1822.5348        106.7473
ADF_SB    1%     -5.0685     -57.3965     556.3398      -3892.9320
ADF_SB    5%     -4.5388     -33.1615    -697.6134      29254.9720
ADF_SB    10%    -4.2612     -20.4558   -1109.3249      34282.5130
FADF_SB   1%     -5.9295    -134.0177    8065.9399    -229262.6110
FADF_SB   5%     -5.4189    -108.3486    5523.7708    -126986.3640
FADF_SB   10%    -5.1653     -85.2891    3211.0955     -49424.7168
ARNN_ADF  1%     -3.5018     -36.9959     515.3103     -12817.6210
ARNN_ADF  5%     -2.8115     -23.4159     465.3873     -19370.3540
ARNN_ADF  10%    -2.4343     -20.2691     669.5749     -24721.2036
")
rs_grid_cv <- function(test, n) {
  r <- rs_grid[rs_grid$test == test, ]
  r <- r[match(c("1%", "5%", "10%"), r$level), ]
  T <- n - 2
  setNames(r$theta_inf + r$theta_1 / T + r$theta_2 / T^2 + r$theta_3 / T^3,
           c("cv_1", "cv_5", "cv_10"))
}
# ---------------------------------------------------------------------
# Critical values for the three sample sizes of Table 7
#   Full sample : n = 428 (T = 426)
#   Pre-COVID   : n = 348 (T = 346), 1991M01-2019M12
#   Post-COVID  : n =  80 (T =  78), 2020M01-2026M08
#   q(T) = theta_inf + theta_1/T + theta_2/T^2 + theta_3/T^3,  T = n - 2
# Check against the Excel file (columns CV_n428, CV_n348, CV_n80), 5% level:
#   n = 428: ADF -3.473, FADF -4.578, ADF-SB -4.620, FADF-SB -5.644, ARNN-ADF -2.864
#   n = 348: ADF -3.487, FADF -4.617, ADF-SB -4.640, FADF-SB -5.689, ARNN-ADF -2.876
#   n =  80: ADF -3.745, FADF -5.022, ADF-SB -5.017, FADF-SB -6.168, ARNN-ADF -3.076
# Note: the tests below use the actual n of each series. The US has one
# missing month (2025M10), so its n is 427 (full) and 79 (post-COVID);
# its critical values are computed at those n.
# ---------------------------------------------------------------------
cv_sizes <- c(Full = 428, Pre_COVID = 348, Post_COVID = 80)
cv_by_period <- do.call(rbind, lapply(names(cv_sizes), function(p) {
  n <- cv_sizes[[p]]
  m <- t(sapply(tests, rs_grid_cv, n = n))
  data.frame(period = p, n = n, T = n - 2, test = tests,
             cv_1 = round(m[, "cv_1"], 3), cv_5 = round(m[, "cv_5"], 3),
             cv_10 = round(m[, "cv_10"], 3), row.names = NULL)
}))
cat("\n=== Grid-search response-surface critical values by period ===\n")
print(cv_by_period, row.names = FALSE)
write.csv(cv_by_period, "C:/R/arnn/critical_values_rsgrid_by_period.csv", row.names = FALSE)

# The same values in the layout of the paper (rows = tests; columns = n and level)
cv_wide <- reshape(cv_by_period[, c("test", "n", "cv_1", "cv_5", "cv_10")],
                   idvar = "test", timevar = "n", direction = "wide")
rownames(cv_wide) <- NULL
cat("\n(Columns: cv_1.n, cv_5.n, cv_10.n for n = 428, 348, 80)\n")
print(cv_wide, row.names = FALSE)

# Both sets of critical values for the selected k and TB
#   main: grid-search response surface at the actual sample size n
#         (the same rule for the full sample and both sub-samples)
#   rs  : fixed-parameter response surface (comparison only)
get_cvs <- function(test, n, k, TB, period) {
  om <- if (is.na(TB)) NA else nearest_omega(TB, n)
  list(main = rs_grid_cv(test, n), rs = rs_cv(test, n, k, om))
}

stars_fun <- function(t, cvs) {
  if (t < cvs[1]) "***" else if (t < cvs[2]) "**" else if (t < cvs[3]) "*" else ""
}


# ---------------------------------------------------------------------
# PART 5: Run the tests for each period and country
# ---------------------------------------------------------------------
results <- list()
t_start <- Sys.time()

for (p in names(periods)) {
  r1 <- periods[[p]][1]; r2 <- periods[[p]][2]
  cat("\n#####", p, ":", row_to_date(r1), "-", row_to_date(r2), "#####\n")

  for (country in countries) {
    x    <- my_data[[country]][r1:r2]
    rows <- r1:r2
    ok   <- which(!is.na(x))
    if (length(ok) == 0) next

    # Missing values inside the sample (e.g. US 2025M10)
    gaps <- setdiff(ok[1]:ok[length(ok)], ok)
    if (length(gaps) > 0) {
      cat(sprintf("  Note: %s has missing value(s) inside the sample: %s (%s)\n",
                  country, paste(row_to_date(rows[gaps]), collapse = ", "), na_method))
      if (na_method == "interpolate") {
        span   <- ok[1]:ok[length(ok)]
        x[span] <- approx(ok, x[ok], xout = span)$y   # linear interpolation
        ok     <- span
      }
      # na_method == "omit": drop the month, as na.omit() in the main analysis
    }

    y         <- x[ok]
    rows_kept <- rows[ok]                  # calendar row of each observation
    first_row <- rows_kept[1]
    n         <- length(y)
    p_max     <- schwert(n)

    cat(sprintf("\n=== %s  (T = %d, %s-%s, p_max = %d) ===\n", country, n,
                row_to_date(first_row), row_to_date(rows_kept[n]), p_max))

    for (test in tests) {
      sel    <- grid_search(y, test, p_max)
      mod    <- final_model(y, test, sel)
      t_stat <- t_ylag(mod)
      cv2    <- get_cvs(test, n, sel$k, sel$TB, p)
      cvs    <- cv2$main
      stars  <- stars_fun(t_stat, cvs)
      stars_rs <- stars_fun(t_stat, cv2$rs)
      lb     <- Box.test(mod$residuals, lag = 12, type = "Ljung-Box")
      bg     <- bgtest(mod, order = 12)
      brk    <- if (is.na(sel$TB)) "" else row_to_date(rows_kept[sel$TB])

      cat(sprintf("%-9s t = %7.3f %-3s (RS: %-3s) cv5 = %6.3f  LL = %2d  k = %s  break = %s\n",
                  test, t_stat, stars, stars_rs, cvs[2], sel$LL,
                  ifelse(is.na(sel$k), "-", sel$k), ifelse(brk == "", "-", brk)))

      results[[length(results) + 1]] <- data.frame(
        period = p, country = country, test = test, T = n,
        t_stat = round(t_stat, 3), signif = stars,
        reject_5 = t_stat < cvs[2],
        LL = sel$LL, k = ifelse(is.na(sel$k), NA, sel$k),
        break_date = brk,
        cv_1 = round(cvs[1], 3), cv_5 = round(cvs[2], 3), cv_10 = round(cvs[3], 3),
        signif_RS = stars_rs,
        rs_cv_1 = round(cv2$rs[1], 3), rs_cv_5 = round(cv2$rs[2], 3), rs_cv_10 = round(cv2$rs[3], 3),
        LB12_p = round(lb$p.value, 3), BG12_p = round(bg$p.value, 3))
    }
  }
}

cat(sprintf("\nTotal time: %.1f seconds\n", as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
results_table <- do.call(rbind, results)
rownames(results_table) <- NULL
options(width = 250)
print(results_table)
write.csv(results_table, "C:/R/arnn/unit_root_results_subsamples.csv", row.names = FALSE)

# ---------------------------------------------------------------------
# PART 6: Side-by-side comparison of the three periods
#         cell = t-statistic with significance stars
#         consistent_5 = same 5% decision in all periods
# ---------------------------------------------------------------------
results_table$cell <- paste0(sprintf("%.3f", results_table$t_stat), results_table$signif)

comparison <- reshape(results_table[, c("period", "country", "test", "cell")],
                      idvar = c("country", "test"), timevar = "period",
                      direction = "wide")
names(comparison) <- sub("^cell\\.", "", names(comparison))

decisions <- tapply(results_table$reject_5,
                    paste(results_table$country, results_table$test),
                    function(z) length(unique(z)) == 1)
comparison$consistent_5 <- decisions[paste(comparison$country, comparison$test)]
rownames(comparison) <- NULL

cat("\n===== Comparison across periods =====\n")
print(comparison)
write.csv(comparison, "C:/R/arnn/unit_root_comparison_periods.csv", row.names = FALSE)

# Notes:
# critical_values_rsgrid_by_period.csv : grid-search response-surface critical
#                values for n = 428, 348 and 80 (1%, 5%, 10%)
# *** / ** / * : unit root rejected at the 1% / 5% / 10% level
# signif       : grid-search response-surface critical values at sample size n
# signif_RS    : fixed-parameter response-surface critical values at the
#                selected k and nearest lambda (for comparison only)
# break_date   : last observation before the break (level shift starts the next month)
