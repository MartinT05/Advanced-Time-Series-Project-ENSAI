## ===================================================================
## FARIMA(p,d,q) on SQUARED daily 10Y yield changes: modelling and forecasting volatility
## Question: is volatility short-memory (GARCH-like, d = 0) or long-memory (d > 0)?
## ===================================================================
## Why the squares: the mean of dy is ~0, so dy_t^2 ~ eps_t^2 and E_{t-1}[dy_t^2] = sigma_t^2.
## A GARCH(1,1) implies an ARMA(1,1) for eps_t^2:
##   eps_t^2 = omega + (alpha + beta) eps_{t-1}^2 + nu_t - beta nu_{t-1},  nu_t = eps_t^2 - sigma_t^2
## nu_t is uncorrelated but heteroskedastic (weak noise). So FARIMA(p,d,q) on dy^2:
##   (1 - a_1 L - ... - a_p L^p)(1 - L)^d (v_t - mu) = (1 + b_1 L + ... + b_q L^q) nu_t
##   d = 0  ->  short memory: the squares behave as under GARCH
##   d > 0  ->  long memory: volatility shocks die out hyperbolically, not geometrically
## Its one-step forecast of v_t = dy_t^2 is a forecast of tomorrow's variance.
## Estimation: least squares (nlminb). Inference: sandwich (nu_t is not iid).
## Order: FARIMA(1,d,1), the ARMA(1,1) of Model 1 plus d, so that H0: d = 0 is exactly
##        "ARMA(1,1) is enough". The grid in section 3 checks that d does not depend on (p,q).
## Caveat: the ACF of the squares needs E[dy^4] < inf; dy is fat-tailed, so re-run the
## whole script with v <- abs(x) as a robustness check (one line to change, see below).

library(sandwich)   # vcovHC, NeweyWest
library(lmtest)     # coeftest

train <- read.csv("Data Files/Train_Data.csv")
x  <- train$d_bps                        # daily changes in bp
v  <- x^2                                # squared changes (bp^2)   <- or abs(x) for robustness
n  <- length(v)
mu <- mean(v)                            # training mean of the squares

## ---- 1. Identification: plot, ACF, PACF -------------------------------------
par(mfrow = c(3, 1))
plot(v, type = "l", main = "Squared yield changes", xlab = "t", ylab = "bp^2")
acf(v, lag.max = 100, main = "ACF of squared changes")
pacf(v, lag.max = 100, main = "PACF of squared changes")
par(mfrow = c(1, 1))
## A slow, hyperbolic ACF decay is the long-memory signature: no finite (p,q) fits it
## without d. So p and q are kept small and d is estimated jointly in a grid.

## ---- 2. Residuals nu_t(theta) ---------------------------------------------------
## (1 - L)^d (v_t - mu), truncated at the sample start, computed by FFT.
## Centred with the TRAINING mean mu, so test data never enter the fit or forecasts.
frac_diff <- function(z, d) {
  N <- length(z); M <- nextn(2 * N - 1)
  w <- c(1, cumprod((seq_len(N - 1) - 1 - d) / seq_len(N - 1)))   # alpha_j(d)
  Re(fft(fft(c(w, rep(0, M - N))) * fft(c(z, rep(0, M - N))), inverse = TRUE)[1:N]) / M
}
## theta = (a_1..a_p, b_1..b_q, d)
resid_farima <- function(theta, v, p, q) {
  d <- theta[p + q + 1]
  u <- frac_diff(v - mu, d)
  if (p > 0) u <- u - as.numeric(stats::filter(c(rep(0, p), u), c(0, theta[1:p]),
                                               sides = 1))[-(1:p)]       # AR part
  if (q > 0) u <- as.numeric(stats::filter(u, -theta[(p + 1):(p + q)],
                                           method = "recursive"))        # MA part
  u
}
## Qn, restricted to stationary AR and invertible MA parts (all roots outside the unit
## circle); otherwise the filters explode, which matters once p or q exceed 1
Qn <- function(theta, v, p, q) {
  if (p > 0 && min(Mod(polyroot(c(1, -theta[1:p])))) <= 1.001) return(1e10)
  if (q > 0 && min(Mod(polyroot(c(1, theta[(p + 1):(p + q)])))) <= 1.001) return(1e10)
  r <- mean(resid_farima(theta, v, p, q)^2)
  if (is.finite(r)) r else 1e10
}

## ---- 3. Grid search over (p, q), d estimated in every model --------------------
fit_farima <- function(p, q) {
  k  <- p + q + 1
  lo <- c(rep(-0.99, p + q), -0.49); up <- c(rep(0.99, p + q), 0.49)
  starts <- list(c(rep(0, p + q), 0.2), c(rep(0.3, p), rep(-0.3, q), 0.3))
  fits <- lapply(starts, function(s) nlminb(s, Qn, v = v, p = p, q = q, lower = lo, upper = up))
  f <- fits[[which.min(sapply(fits, `[[`, "objective"))]]
  list(p = p, q = q, theta = f$par, Q = f$objective,
       AIC = n * log(f$objective) + 2 * k,            # Gaussian quasi-likelihood criteria
       BIC = n * log(f$objective) + log(n) * k)
}
grid  <- expand.grid(p = 0:2, q = 0:2)
fits  <- lapply(seq_len(nrow(grid)), function(i) fit_farima(grid$p[i], grid$q[i]))
names(fits) <- sprintf("FARIMA(%d,d,%d)", grid$p, grid$q)

robust_acf <- function(e, max_lag = 40) {               # heteroskedasticity-robust ACF
  e <- e - mean(e); n <- length(e); s2 <- sum(e^2)
  out <- t(sapply(1:max_lag, function(h) {
    a <- e[(h + 1):n]; b <- e[1:(n - h)]
    rho <- sum(a * b) / s2
    se  <- sqrt(sum(a^2 * b^2)) / s2
    c(lag = h, rho = rho, se = se, z = rho / se)
  }))
  as.data.frame(out)
}
jac <- function(theta, p, q) sapply(seq_along(theta), function(i) {   # d eps_t / d theta
  h <- 1e-5; tp <- tm <- theta; tp[i] <- tp[i] + h; tm[i] <- tm[i] - h
  (resid_farima(tp, v, p, q) - resid_farima(tm, v, p, q)) / (2 * h)
})
results <- t(sapply(fits, function(f) {
  k  <- f$p + f$q + 1
  e  <- resid_farima(f$theta, v, f$p, f$q)
  r  <- robust_acf(e)
  se_d <- unname(sqrt(diag(NeweyWest(lm(e ~ jac(f$theta, f$p, f$q) - 1))))[k])
  c(d = f$theta[k], z_d = f$theta[k] / se_d, AIC = f$AIC, BIC = f$BIC,
    robust_LB_p = pchisq(sum(r$z[1:20]^2), df = 20 - k, lower.tail = FALSE))
}))
round(results, 3)
## d is significant in every specification (z between 5.8 and 9.5): the long-memory
## finding does not depend on the order. BIC alone would pick FARIMA(2,d,1).

## ---- 4. Chosen model: FARIMA(1,d,1) = ARMA(1,1) of Model 1 + d --------------------
best <- fits[["FARIMA(1,d,1)"]]
p <- best$p; q <- best$q; k <- p + q + 1
theta_hat <- setNames(best$theta, c(if (p) paste0("phi", 1:p), if (q) paste0("theta", 1:q), "d"))
round(theta_hat, 4)

## ---- 5. Residual checks -------------------------------------------------------------
e <- resid_farima(theta_hat, v, p, q)
## (a) standard Ljung-Box (chi^2 assumes iid residuals: too strict here)
Box.test(e, lag = 20, type = "Ljung-Box", fitdf = k)
## (b) heteroskedasticity-robust residual autocorrelations (as in the ARIMA analysis)
r1 <- robust_acf(e)
r1[abs(r1$z) > 1.96, ]                                   # lags still significant
pchisq(sum(r1$z[1:20]^2), df = 20 - k, lower.tail = FALSE)   # approximate joint test

## ---- 6. Standard errors and the test of H0: d = 0 ------------------------------------
G  <- jac(theta_hat, p, q)
gn <- lm(e ~ G - 1)
se <- cbind(classical = sqrt(diag(vcov(gn))),
            HC1       = sqrt(diag(vcovHC(gn, type = "HC1"))),
            HAC       = sqrt(diag(NeweyWest(gn))))
rownames(se) <- names(theta_hat)
round(cbind(estimate = theta_hat, se), 4)
z <- theta_hat["d"] / se["d", ]
round(rbind(z = z, p_value = 2 * pnorm(-abs(z))), 4)

## ---- 7. Forecasts of the variance on the test data ------------------------------------
## Same parameters, filter run over train + test: forecast of v_t = v_t - nu_t.
test   <- read.csv("Data Files/Test_Data.csv")
x_test <- test$d_bps
v_test <- x_test^2                                    # <- abs(x_test) if v <- abs(x) above
nu_all <- resid_farima(theta_hat, c(v, v_test), p, q)
idx    <- (n + 1):(n + length(v_test))
v_fc   <- v_test - nu_all[idx]                        # variance forecast (bp^2)
v_fc   <- pmax(v_fc, 0.01)                            # a linear model can go below 0: floor it

c(RMSE  = sqrt(mean((v_test - v_fc)^2)),              # bps^2
  QLIKE = mean(log(v_fc) + v_test / v_fc))            # log(PV) + TV / PV
c(RMSE_mean  = sqrt(mean((v_test - mu)^2)),           # benchmark: training mean
  QLIKE_mean = mean(log(mu) + v_test / mu))
inside <- abs(x_test) <= 1.96 * sqrt(v_fc)            # 95% band, assuming E[dy] = 0
c(coverage_95 = mean(inside))

## ---- 8. Plot --------------------------------------------------------------------------
parse_dates <- function(s) {
  for (f in c("%Y-%m-%d", "%m/%d/%Y", "%d/%m/%Y")) {
    d <- as.Date(s, format = f)
    if (!anyNA(d) && all(diff(d) > 0)) return(d)
  }
  stop("unrecognised date format, e.g. ", s[1])
}
dates <- parse_dates(test$date)
v_roll <- stats::filter(v_test, rep(1 / 22, 22), sides = 1)   # 22-day trailing mean
plot(dates, v_test, type = "l", col = "grey85", xlab = "", ylab = expression(bps^2),
     ylim = c(0, 250),
     main = "Test set (Dec 2019 - 2026): one-day-ahead forecast of the variance")
lines(dates, v_roll, col = "black", lwd = 1.5)
lines(dates, v_fc,   col = "blue",  lwd = 1.5)
legend("topright", c("Realised (daily)", "Realised (22-day mean)", "FARIMA(1,d,1)"),
       col = c("grey85", "black", "blue"), lwd = c(1, 1.5, 1.5), bty = "n", cex = 0.9)

## ---- 9. Regime hint: long-lag ACF the fitted model can produce at our sample size -------
## Under long memory the sample ACF is biased down, so compare the data with the sample ACF
## of the fitted FARIMA simulated at n = 13,466, not with its theoretical ACF.
library(fracdiff)
set.seed(1)
sim250 <- replicate(100, acf(fracdiff.sim(n, ar = theta_hat["phi1"], ma = -theta_hat["theta1"],
                                          d = theta_hat["d"])$series,
                             lag.max = 250, plot = FALSE)$acf[251])
round(c(data = acf(v, lag.max = 250, plot = FALSE)$acf[251],
        model_mean = mean(sim250), model_95pct = unname(quantile(sim250, 0.95))), 3)