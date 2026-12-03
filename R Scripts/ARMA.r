## =====================================================================
##  WEAK ARMA MODEL FOR THE VOLATILITY OF DAILY 10Y TREASURY YIELD CHANGES
##
##  Part A  ARMA on a volatility proxy (main model)
##          A1 look at the data      A2 choose (p,q)      A3 fit
##          A4 residual checks (Ljung-Box + robust version)
##          A5 one-day-ahead forecasts on the TEST set
##          A6 RMSE / MAE vs benchmarks     A7 Diebold-Mariano tests
##  Part B  (control) AR(1) on the yield changes d_bps vs random walk
##
##  Run from the project root (the folder that contains "Data Files").
##  Packages: install.packages(c("forecast", "lmtest", "sandwich"))
## =====================================================================
rm(list = ls())
suppressPackageStartupMessages(library(forecast))   # Arima(), dm.test()

## ---- Settings -------------------------------------------------------
PROXY <- "v"        # "v" = squared change d_bps^2 (main, as FARIMA)
                    # "v_abs" = |d_bps| (as gradient boosting)
MAX_P <- 3; MAX_Q <- 3
dir.create("Figures", showWarnings = FALSE)

train <- read.csv("Data Files/Train_Data.csv")   # 1966-01 -> 2019-11
test  <- read.csv("Data Files/Test_Data.csv")    # 2019-12 -> 2026
train$date <- as.Date(train$date, format = "%m/%d/%Y")
test$date  <- as.Date(test$date,  format = "%m/%d/%Y")

v_tr <- train[[PROXY]]; v_te <- test[[PROXY]]
n_tr <- length(v_tr);   n_te <- length(v_te)

rmse <- function(e) sqrt(mean(e^2))
mae  <- function(e) mean(abs(e))

## =====================================================================
## A1. Look at the volatility proxy
## =====================================================================
## Expected: big bursts (Volcker 1979-82) and an ACF that is small
## (~0.15-0.2) but dies out VERY slowly = volatility is persistent.
par(mfrow = c(3, 1))
plot(train$date, v_tr, type = "l", main = paste("Volatility proxy:", PROXY),
     xlab = "", ylab = PROXY)
acf(v_tr, lag.max = 60, main = "ACF")
pacf(v_tr, lag.max = 60, main = "PACF")
par(mfrow = c(1, 1))

## =====================================================================
## A2. Choose (p, q) with AIC / BIC
## =====================================================================
grid <- expand.grid(p = 0:MAX_P, q = 0:MAX_Q)
fits <- list(); tab <- NULL
for (i in seq_len(nrow(grid))) {
  p <- grid$p[i]; q <- grid$q[i]; nm <- sprintf("ARMA(%d,%d)", p, q)
  f <- tryCatch(Arima(v_tr, order = c(p, 0, q), method = "ML"),
                error = function(e) NULL)              # some orders may not converge
  if (is.null(f)) next
  fits[[nm]] <- f
  tab <- rbind(tab, data.frame(model = nm, p = p, q = q, AIC = f$aic, BIC = f$bic))
}
tab[order(tab$BIC), ][1:8, ]
tab[order(tab$AIC), ][1:8, ]
## For PROXY = "v": AIC and BIC both pick ARMA(3,1); ARMA(1,1) is ~11 BIC
## points behind. We keep ARMA(1,1): it IS a GARCH(1,1) for the squares,
## and ARMA(3,1) does not forecast better on the test set (DM p = 0.82).

## =====================================================================
## A3. Main model: ARMA(1,1), plus the BIC winner as a check
## =====================================================================
## Why ARMA(1,1)? If d_bps follows a GARCH(1,1),
##     eps_t^2 = omega + (alpha+beta) eps_{t-1}^2 + u_t - beta u_{t-1}
## i.e. the SQUARED changes follow exactly an ARMA(1,1) with
##     phi = alpha + beta  (persistence)   and   theta = -beta.
## The innovation u_t = eps_t^2 - sigma_t^2 is uncorrelated but strongly
## heteroskedastic -> it is WEAK noise, not i.i.d.: this is a weak ARMA.
m11 <- fits[["ARMA(1,1)"]]
bic_name <- tab$model[which.min(tab$BIC)]
m_bic <- fits[[bic_name]]
m11
m_bic

phi <- coef(m11)["ar1"]; theta <- coef(m11)["ma1"]
cat(sprintf("Implied GARCH(1,1): alpha+beta = %.3f, beta = %.3f, alpha = %.3f\n",
            phi, -theta, phi + theta))
cat(sprintf("Half-life of a volatility shock: %.0f days\n", log(0.5) / log(phi)))
## The usual s.e. printed by Arima() assume i.i.d. noise -> too small here.
## Point estimates are still consistent (Francq & Zakoian, 1998).

## =====================================================================
## A4. Residual checks: is anything linear left?
## =====================================================================
## Ljung-Box: H0 = residual autocorrelations at lags 1..20 are all zero.
## fitdf = p + q removes the degrees of freedom used by the estimation.
e11  <- as.numeric(residuals(m11))
ebic <- as.numeric(residuals(m_bic))
Box.test(e11,  lag = 20, fitdf = 2, type = "Ljung-Box")
Box.test(ebic, lag = 20, fitdf = sum(m_bic$arma[1:2]), type = "Ljung-Box")

## Caveat: the chi-square reference of Ljung-Box assumes i.i.d. residuals.
## The residuals of a volatility model are very heteroskedastic, so we also
## use the robust autocorrelation test (same function as in the mean model).
robust_acf <- function(e, max_lag = 40) {
  e <- e - mean(e); n <- length(e); s2 <- sum(e^2)
  out <- t(sapply(1:max_lag, function(h) {
    a <- e[(h + 1):n]; b <- e[1:(n - h)]
    rho <- sum(a * b) / s2                  # autocorrelation at lag h
    se  <- sqrt(sum(a^2 * b^2)) / s2        # heteroskedasticity-robust s.e.
    c(lag = h, rho = rho, se = se, z = rho / se)
  }))
  as.data.frame(out)
}
r11 <- robust_acf(e11)
r11[abs(r11$z) > 1.96, ]                                # lags still significant
pchisq(sum(r11$z[1:20]^2), df = 20 - 2, lower.tail = FALSE)   # approx. joint test

acf(e11, lag.max = 60, main = "ACF of ARMA(1,1) residuals")

## =====================================================================
## A4b. Which type of noise? strong / semi-strong / weak
## =====================================================================
## Done AFTER the model is chosen, on its residuals. A4 showed they are
## uncorrelated, so the noise is at least WEAK. Can we say more?
suppressPackageStartupMessages({ library(lmtest); library(sandwich) })

## (1) Strong (i.i.d.)? McLeod-Li = Ljung-Box on the SQUARED residuals.
Box.test(e11^2, lag = 10, type = "Ljung-Box")
Box.test(e11^2, lag = 20, type = "Ljung-Box")
## p < 0.001 -> the size of the errors clusters -> NOT strong.

## (2) Semi-strong (martingale difference)? Then nothing from the past can
## predict e_t, not even nonlinear functions. Robust Wald test on lags.
X  <- embed(e11, 6)                     # col 1 = e_t, cols 2:6 = e_{t-1..t-5}
et <- X[, 1]
waldtest(lm(et ~ 1), lm(et ~ I(X[, -1]^2)),        # lagged squares
         vcov = function(m) vcovHC(m, type = "HC1"))
waldtest(lm(et ~ 1), lm(et ~ abs(X[, -1])),        # lagged absolute values
         vcov = function(m) vcovHC(m, type = "HC1"))
## Squares: p ~ 0.001 (even stronger without the Volcker years);
## absolute values: p ~ 0.6. Some nonlinear predictability remains
## -> NOT semi-strong -> the noise is WEAK: this is a weak ARMA.

## (3) Valid inference under weak noise: HAC sandwich J^-1 I J^-1
## (Francq & Zakoian, 1998). I = long-run (Newey-West) variance of the
## score, J = mean outer product of the residual derivatives.
weak_arma11_se <- function(m, x) {
  b <- coef(m); phi <- b["ar1"]; th <- b["ma1"]; mu <- b["intercept"]
  y <- x - mu; n <- length(y)
  e <- dphi <- dth <- dmu <- numeric(n)
  for (t in 2:n) {                       # residuals and their derivatives
    e[t]    <- y[t] - phi * y[t - 1] - th * e[t - 1]
    dphi[t] <- -y[t - 1] - th * dphi[t - 1]
    dth[t]  <- -e[t - 1] - th * dth[t - 1]
    dmu[t]  <- -(1 - phi) - th * dmu[t - 1]
  }
  D <- cbind(ar1 = dphi, ma1 = dth, intercept = dmu)[-1, ]
  e <- e[-1]; n <- length(e)
  S <- D * e                             # score of the least-squares criterion
  J <- crossprod(D) / n
  L <- floor(4 * (n / 100)^(2 / 9))      # Newey-West bandwidth
  I <- crossprod(S) / n
  for (l in 1:L) {
    G <- crossprod(S[-(1:l), ], S[1:(n - l), ]) / n
    I <- I + (1 - l / (L + 1)) * (G + t(G))
  }
  V <- solve(J) %*% I %*% solve(J) / n
  out <- data.frame(estimate = b[colnames(D)],
                    se_classical = sqrt(diag(m$var.coef))[colnames(D)],
                    se_HAC_weak  = sqrt(diag(V)))
  out$t_HAC <- out$estimate / out$se_HAC_weak
  out
}
se_tab <- weak_arma11_se(m11, v_tr)
print(se_tab, digits = 3)
## HAC s.e. are ~2.5x the classical ones; phi and theta stay very significant.

## =====================================================================
## A5. One-day-ahead forecasts on the TEST set
## =====================================================================
## Parameters are estimated on the TRAIN set only and then frozen.
## Arima(..., model = m) re-runs the SAME model on train + test without
## re-estimating: its fitted value at day t uses information up to t-1,
## so on the test days these are honest one-step-ahead forecasts.
one_step <- function(m) {
  full <- Arima(c(v_tr, v_te), model = m)
  pmax(as.numeric(fitted(full))[(n_tr + 1):(n_tr + n_te)], 0)  # variance >= 0
}
f_arma11 <- one_step(m11)
f_armabic <- one_step(m_bic)

## Benchmarks (all use only past information)
v_all  <- c(v_tr, v_te)
f_mean  <- rep(mean(v_tr), n_te)                        # constant train mean
f_naive <- v_all[n_tr:(n_tr + n_te - 1)]                # tomorrow = today
ewma <- function(x, lambda = 0.94) {                    # RiskMetrics
  s <- numeric(length(x)); s[1] <- mean(x[1:250])
  for (t in 2:length(x)) s[t] <- lambda * s[t - 1] + (1 - lambda) * x[t - 1]
  s
}
f_ewma <- ewma(v_all)[(n_tr + 1):(n_tr + n_te)]         # forecast of day t made at t-1

fc <- list("Train mean" = f_mean, "Naive (v_{t-1})" = f_naive,
           "EWMA 0.94" = f_ewma, "ARMA(1,1)" = f_arma11)
if (bic_name != "ARMA(1,1)") fc[[bic_name]] <- f_armabic

## =====================================================================
## A6. Accuracy on the test set
## =====================================================================
err <- lapply(fc, function(f) v_te - f)
acc <- data.frame(RMSE = sapply(err, rmse), MAE = sapply(err, mae))
acc$R2_oos_vs_mean <- 1 - sapply(err, function(e) sum(e^2)) / sum(err[["Train mean"]]^2)
print(round(acc, 3))
## Note: v is a very noisy proxy of the true variance. RMSE (squared loss)
## still ranks forecasts correctly with a noisy proxy (Patton, 2011);
## MAE does not, so RMSE is the main criterion.

## =====================================================================
## A7. Diebold-Mariano: is the RMSE difference significant?
## =====================================================================
## d_t = e_bench,t^2 - e_arma,t^2.  H0: E[d_t] = 0 (same accuracy).
## alternative = "greater": H1 = ARMA is MORE accurate than the benchmark.
## dm.test uses a HAC variance, so it is valid with heteroskedastic errors.
dm_vs <- function(bench, model = "ARMA(1,1)") {
  d <- dm.test(err[[bench]], err[[model]], h = 1, power = 2, alternative = "greater")
  data.frame(model = model, benchmark = bench,
             DM = unname(d$statistic), p_value = d$p.value)
}
dm_tab <- rbind(dm_vs("Train mean"), dm_vs("Naive (v_{t-1})"), dm_vs("EWMA 0.94"))
if (bic_name != "ARMA(1,1)")            # skip if BIC already picks ARMA(1,1)
  dm_tab <- rbind(dm_tab, dm_vs(bic_name), dm_vs("Train mean", bic_name))
print(dm_tab, digits = 3)
## Two-sided version (if you just want "different or not"):
dm.test(err[["EWMA 0.94"]], err[["ARMA(1,1)"]], h = 1, power = 2)

## ---- Figure for the slides (3 panels, ARMA-specific) ---------------
## (b) robust residual ACF  -> the model is adequate (link to Ljung-Box)
## (a) test-set forecast vs realised volatility
## (c) cumulative gain in squared error vs the train mean -> where the
##     RMSE gain comes from (link to RMSE / Diebold-Mariano)
plot_summary <- function() {
  layout(matrix(c(2, 2, 1, 3), 2, byrow = TRUE))   # (a) on top, (b) and (c) below
  par(mar = c(4, 4.5, 3, 1))

  # (b) robust residual autocorrelations with robust 95% bands
  plot(r11$lag, r11$rho, type = "h", lwd = 2, xlab = "lag", ylab = "autocorrelation",
       ylim = range(c(r11$rho, 1.96 * r11$se, -1.96 * r11$se)),
       main = "(b) Residual check: robust ACF of ARMA(1,1) residuals")
  lines(r11$lag,  1.96 * r11$se, lty = 2, col = "red")
  lines(r11$lag, -1.96 * r11$se, lty = 2, col = "red")
  abline(h = 0)
  legend("topleft", sprintf("robust joint test: p = %.2f",
         pchisq(sum(r11$z[1:20]^2), df = 18, lower.tail = FALSE)), bty = "n", cex = 0.9)

  # (a) forecast vs realised on the test set
  rm22 <- as.numeric(stats::filter(v_te, rep(1 / 22, 22), sides = 2))
  plot(test$date, v_te, type = "l", col = "grey85", xlab = "", ylab = PROXY,
       ylim = c(0, quantile(v_te, 0.995)),
       main = "(a) Test set 2019-2026: one-day-ahead ARMA(1,1) forecast")
  lines(test$date, rm22, lwd = 1.5)
  lines(test$date, f_arma11, col = "red", lwd = 1.3)
  abline(h = mean(v_tr), lty = 3, col = "grey40")
  legend("topright", c("Realised (daily)", "Realised (22-day mean)",
                       "ARMA(1,1) forecast", "Train mean"),
         col = c("grey75", "black", "red", "grey40"), lty = c(1, 1, 1, 3),
         lwd = c(1, 1.5, 1.3, 1), bty = "n", cex = 0.85)

  # (c) cumulative squared-error gain over the constant forecast
  gain <- cumsum(err[["Train mean"]]^2 - err[["ARMA(1,1)"]]^2)
  plot(test$date, gain, type = "l", lwd = 1.5, col = "darkgreen", xlab = "",
       ylab = "cumulative gain", main = sprintf(
       "(c) Cumulative gain in squared error vs train mean\n(RMSE %.1f%% lower, DM p = %.1g)",
       100 * (1 - rmse(err[["ARMA(1,1)"]]) / rmse(err[["Train mean"]])),
       dm_tab$p_value[dm_tab$benchmark == "Train mean" & dm_tab$model == "ARMA(1,1)"]))
  abline(h = 0, lty = 2)
  layout(1)
}
plot_summary()
png(sprintf("Figures/arma_volatility_%s.png", PROXY),
    width = 13.33, height = 7.5, units = "in", res = 200)
plot_summary(); dev.off()

## =====================================================================
## B. Control: AR(1) on the changes d_bps vs random walk (zero change)
## =====================================================================
## The mean model chosen earlier (AR(1), phi ~ 0.07). Does it beat
## "tomorrow's change = 0" out of sample?
y_tr <- train$d_bps; y_te <- test$d_bps
ar1  <- Arima(y_tr, order = c(1, 0, 0))
f_ar1 <- as.numeric(fitted(Arima(c(y_tr, y_te), model = ar1)))[(n_tr + 1):(n_tr + n_te)]
e_ar1 <- y_te - f_ar1; e_rw <- y_te - 0
round(c(RMSE_AR1 = rmse(e_ar1), RMSE_RW = rmse(e_rw),
        MAE_AR1 = mae(e_ar1), MAE_RW = mae(e_rw)), 4)
dm.test(e_rw, e_ar1, h = 1, power = 2, alternative = "greater")
## Expected: almost no gain -> the mean is (nearly) unpredictable,
## which is why the project focuses on volatility.