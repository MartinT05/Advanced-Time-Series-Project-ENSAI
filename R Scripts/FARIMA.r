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
Qn <- function(theta, v, p, q) mean(resid_farima(theta, v, p, q)^2)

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
results <- data.frame(d = sapply(fits, function(f) f$theta[length(f$theta)]),
                      AIC = sapply(fits, `[[`, "AIC"), BIC = sapply(fits, `[[`, "BIC"))
results[order(results$AIC), ]
results[order(results$BIC), ]

## ---- 4. Chosen model: lowest BIC (parsimony, as for the ARIMA) -----------------
best <- fits[[which.min(results$BIC)]]
p <- best$p; q <- best$q; k <- p + q + 1
theta_hat <- setNames(best$theta, c(if (p) paste0("a", 1:p), if (q) paste0("b", 1:q), "d"))
c(p = p, q = q); round(theta_hat, 4)

## ---- 5. Residual checks -------------------------------------------------------------
e <- resid_farima(theta_hat, v, p, q)
## (a) standard Ljung-Box (chi^2 assumes iid residuals: too strict here)
Box.test(e, lag = 20, type = "Ljung-Box", fitdf = k)
## (b) heteroskedasticity-robust residual autocorrelations (as in the ARIMA analysis)
robust_acf <- function(e, max_lag = 40) {
  e <- e - mean(e); n <- length(e); s2 <- sum(e^2)
  out <- t(sapply(1:max_lag, function(h) {
    a <- e[(h + 1):n]; b <- e[1:(n - h)]
    rho <- sum(a * b) / s2
    se  <- sqrt(sum(a^2 * b^2)) / s2
    c(lag = h, rho = rho, se = se, z = rho / se)
  }))
  as.data.frame(out)
}
r1 <- robust_acf(e)
r1[abs(r1$z) > 1.96, ]                                   # lags still significant
pchisq(sum(r1$z[1:20]^2), df = 20 - k, lower.tail = FALSE)   # approximate joint test

## ---- 6. Standard errors and the test of H0: d = 0 ------------------------------------
G <- sapply(1:k, function(i) {
  h <- 1e-5; tp <- tm <- theta_hat; tp[i] <- tp[i] + h; tm[i] <- tm[i] - h
  (resid_farima(tp, v, p, q) - resid_farima(tm, v, p, q)) / (2 * h)
})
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

c(MSE   = mean((v_test - v_fc)^2),                    # as in the QF paper: (TV - PV)^2
  QLIKE = mean(log(v_fc) + v_test / v_fc))            # log(PV) + TV / PV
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
plot(dates, abs(x_test), type = "h", col = "grey70", xlab = "", ylab = "bp",
     main = sprintf("FARIMA(%d,d,%d) on dy^2: forecast volatility vs |actual change|", p, q))
lines(dates, sqrt(v_fc), col = "red", lwd = 2)

plot(dates, (x_test)^2, type = "h", col = "grey70", xlab = "", ylab = "bp",
     main = sprintf("FARIMA(%d,d,%d) on dy^2: forecast volatility vs actual volatility (squared change)", p, q))
lines(dates, sqrt(v_fc), col = "red", lwd = 2)

v_roll <- stats::filter(v_test, rep(1 / 22, 22), sides = 1)   # 22-day trailing mean
plot(dates, v_test, type = "l", col = "grey80", xlab = "", ylab = "bp^2",
     ylim = c(0, quantile(v_test, 0.995)),                    # cut the extreme outliers
     main = sprintf("Test set: FARIMA(%d,d,%d) one-day-ahead variance forecasts", p, q))
lines(dates, v_roll, col = "black", lwd = 1.5)
lines(dates, v_fc,   col = "red",   lwd = 1.5)                # v_fc, NOT sqrt(v_fc)
legend("topright", c("Realised (daily)", "Realised (22-day mean)", sprintf("FARIMA(%d,d,%d)", p, q)),
       col = c("grey80", "black", "red"), lty = 1, lwd = c(1, 1.5, 1.5), bty = "n")




## ===================================================================
## ADDITION to farima_volatility.R (run that script first, in the same R session)
## AR(1)-FIGARCH(1,d,1): long memory inside the GARCH variance equation
## ===================================================================
## Why FIGARCH and not "FARIMA in the mean + GARCH": we showed d = 0 in the mean, so that
## model collapses to ARMA-GARCH. The long memory is in the variance, so the fractional
## operator goes there (Baillie, Bollerslev and Mikkelsen, 1996):
##   dy_t = mu + phi_m (dy_{t-1} - mu) + eps_t,    eps_t = sigma_t z_t
##   sigma_t^2 = omega + beta sigma_{t-1}^2 + [1 - beta L - (1 - phi L)(1 - L)^d] eps_t^2
## Equivalently, eps_t^2 follows a FARIMA(1,d,1): (1 - phi L)(1 - L)^d eps_t^2 = omega + (1 - beta L) nu_t
## So it is the FARIMA-on-squares model, but estimated by QML on dy (variance always > 0,
## days weighted by 1/sigma_t^2) instead of least squares on dy^2.
##   d = 0  ->  GARCH(1,1);   d = 1  ->  IGARCH(1,1)

s2_tr <- var(x)                         # pre-sample value for eps^2 (training only)
burn  <- 1000                           # pre-sample length for the fractional filter

## frac_diff() from farima_volatility.R: (1 - L)^d z_t, truncated, via FFT
## theta = (mu, phi_m, omega, d, phi, beta)
figarch_filter <- function(theta, y) {
  mu <- theta[1]; phim <- theta[2]; omega <- theta[3]; d <- theta[4]; phi <- theta[5]; beta <- theta[6]
  e  <- (y - mu) - phim * c(0, y[-length(y)] - mu)           # AR(1) mean residuals
  e2 <- c(rep(s2_tr, burn), e^2)                              # fill the pre-sample with s2_tr
  w  <- frac_diff(e2, d)                                      # (1 - L)^d eps^2
  g  <- e2 - (w - phi * c(0, w[-length(w)]))                  # [1 - (1 - phi L)(1 - L)^d] eps^2
  g  <- g - beta * c(s2_tr, e2[-length(e2)])                  # ... - beta eps_{t-1}^2
  s2 <- as.numeric(stats::filter(omega + g, beta, method = "recursive", init = s2_tr))
  list(e = e, s2 = s2[-(1:burn)])
}
loglik_fig <- function(theta, y) {
  f <- figarch_filter(theta, y)
  if (any(!is.finite(f$s2)) || any(f$s2 <= 0)) return(rep(-1e6, length(y)))   # positivity
  -0.5 * (log(2 * pi) + log(f$s2) + f$e^2 / f$s2)
}
negLL_fig <- function(theta, y) -sum(loglik_fig(theta, y))

## ---- 9. QML estimation (several starts, keep the best) ------------------------------
lo <- c(-5, -0.99, 1e-6, 0, -0.99, 0); up <- c(5, 0.99, 20, 0.99, 0.99, 0.99)
starts <- list(c(0, 0.08, 0.5, 0.4, 0.2, 0.5), c(0, 0.08, 0.2, 0.3, 0.1, 0.3),
               c(0, 0.08, 1.0, 0.5, 0.3, 0.7))
fits_fig <- lapply(starts, function(s) nlminb(s, negLL_fig, y = x, lower = lo, upper = up))
fit_fig  <- fits_fig[[which.min(sapply(fits_fig, `[[`, "objective"))]]
theta_fig <- setNames(fit_fig$par, c("mu", "phi_m", "omega", "d", "phi", "beta"))

## robust (Bollerslev-Wooldridge) standard errors
k <- length(theta_fig); h <- 1e-5
sc <- sapply(1:k, function(i) {
  tp <- tm <- theta_fig; tp[i] <- tp[i] + h; tm[i] <- tm[i] - h
  (loglik_fig(tp, x) - loglik_fig(tm, x)) / (2 * h)
})
Hi <- solve(-optimHess(theta_fig, function(t) sum(loglik_fig(t, x))))
se_fig <- sqrt(diag(Hi %*% crossprod(sc) %*% Hi))
round(rbind(estimate = theta_fig, robust_se = se_fig), 4)
z_d <- theta_fig["d"] / se_fig[4]
c(z_d = unname(z_d), p_value = unname(2 * pnorm(-abs(z_d))))   # H0: d = 0 (GARCH)

## ---- 10. Variance forecasts on the test data ------------------------------------------
f_all  <- figarch_filter(theta_fig, c(x, x_test))
s2_fig <- f_all$s2[(n + 1):(n + length(x_test))]              # one-step variance forecasts

## same target (dy^2) and losses as for FARIMA on the squares
loss <- function(pv) c(MSE = mean((v_test - pv)^2), QLIKE = mean(log(pv) + v_test / pv))
round(rbind(FARIMA_squares = loss(v_fc), FIGARCH = loss(s2_fig)), 4)

## Diebold-Mariano: FIGARCH vs FARIMA on the squares (negative = FIGARCH better)
dm <- function(l1, l2) { m <- lm(I(l1 - l2) ~ 1); unname(coef(m) / sqrt(sandwich::NeweyWest(m)[1, 1])) }
c(DM_MSE   = dm((v_test - s2_fig)^2, (v_test - v_fc)^2),
  DM_QLIKE = dm(log(s2_fig) + v_test / s2_fig, log(v_fc) + v_test / v_fc))
z <- c(DM_MSE   = dm((v_test - s2_fig)^2, (v_test - v_fc)^2),
       DM_QLIKE = dm(log(s2_fig) + v_test / s2_fig, log(v_fc) + v_test / v_fc))
round(rbind(z = z, p_value = 2 * pnorm(-abs(z))), 4)

## ---- 11. Plot together ---------------------------------------------------------------
v_roll <- stats::filter(v_test, rep(1 / 22, 22), sides = 1)   # 22-day trailing mean
plot(dates, v_test, type = "l", col = "grey80", xlab = "", ylab = "bp^2",
     ylim = c(0, quantile(v_test, 0.995)),
     main = "Test set: one-day-ahead variance forecasts")
lines(dates, v_roll, col = "black", lwd = 1.5)
lines(dates, v_fc,   col = "red",       lwd = 1.5)
lines(dates, s2_fig, col = "steelblue", lwd = 1.5)
legend("topright", c("Realised (daily)", "Realised (22-day mean)",
                     sprintf("FARIMA(%d,d,%d) on dy^2", p, q), "AR(1)-FIGARCH(1,d,1)"),
       col = c("grey80", "black", "red", "steelblue"), lty = 1, lwd = c(1, 1.5, 1.5, 1.5), bty = "n")

