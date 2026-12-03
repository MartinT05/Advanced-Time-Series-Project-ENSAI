# Infinitesimal gradient boosting: 10Y Treasury variance forecast

# ---- 1. Settings ----
FILE   <- "Data Files/dgs10_clean.csv"    # columns: date, v_abs
H      <- 1                               # forecast horizon (days)
D_VAL  <- as.Date("2013-01-01")           # validation start
D_TEST <- as.Date("2019-01-01")           # test start
M_RFF  <- 400                             # number of random Fourier features
NU_REL <- 0.05                            # relative ridge penalty
T_GRID <- 10^seq(-1, 5, length.out = 100) # grid for t
set.seed(2026)

# ---- 2. Data and features ----
dat   <- read.csv(FILE)
dates <- as.Date(dat$date)
v     <- dat$v_abs^2                      # target series (bp^2)
n     <- length(v)

roll_mean <- function(x, w) as.numeric(stats::filter(x, rep(1 / w, w), sides = 1))

lags <- sapply(0:4, function(k) c(rep(NA, k), head(v, n - k)))
mas  <- sapply(c(5, 22, 66, 250), function(w) roll_mean(v, w))
X    <- cbind(lags, mas)
y    <- c(v[-seq_len(H)], rep(NA, H))     # value at t + H

# ---- 3. Train / validation / test split ----
t  <- seq_len(n)
ok <- complete.cases(X) & !is.na(y)
iv <- which(dates >= D_VAL)[1]
it <- which(dates >= D_TEST)[1]

tr   <- ok & (t + H < iv)
va   <- ok & (t >= iv) & (t + H < it)
te   <- ok & (t >= it)
trva <- tr | va

y_te <- y[te]
d_te <- dates[which(te) + H]

# ---- 4. Random Fourier features ----
Z <- scale(X, center = colMeans(X[tr, ]), scale = apply(X[tr, ], 2, sd))

h <- median(dist(Z[sample(which(tr), 500), ]))     # kernel width
W <- matrix(rnorm(ncol(Z) * M_RFF, sd = 1 / h), ncol(Z), M_RFF)
b <- runif(M_RFF, 0, 2 * pi)
Phi <- sqrt(2 / M_RFF) * cos(sweep(Z %*% W, 2, b, "+"))

# ---- 5. Infinitesimal gradient boosting ----
fit_boost <- function(Phi, y) {
  s  <- svd(Phi)
  nu <- NU_REL * max(s$d)^2
  list(V = s$v, d = s$d, mu = s$d^2 / (s$d^2 + nu),
       ybar = mean(y), uty = drop(crossprod(s$u, y - mean(y))))
}

predict_boost <- function(fit, Phi_new, t_) {
  g    <- 1 - exp(-t_ * fit$mu)
  coef <- ifelse(fit$d > 1e-10 * max(fit$d), g / fit$d, 0)
  beta <- fit$V %*% (coef * fit$uty)
  fit$ybar + drop(Phi_new %*% beta)
}

rmse <- function(pred, y) sqrt(mean((pred - y)^2))

# ---- 6. Select t on validation ----
fit_tr <- fit_boost(Phi[tr, ], y[tr])
err    <- sapply(T_GRID, function(t_) rmse(predict_boost(fit_tr, Phi[va, ], t_), y[va]))
t_opt  <- T_GRID[which.min(err)]
print(t_opt)

# ---- 7. Refit and forecast the test set ----
fit_trva <- fit_boost(Phi[trva, ], y[trva])
pred     <- predict_boost(fit_trva, Phi[te, ], t_opt)

# ---- 8. Forecast plot ----
y_22 <- as.numeric(stats::filter(y_te, rep(1 / 22, 22), sides = 2))   # centered average
top  <- 1.05 * max(quantile(y_te, 0.99), y_22, na.rm = TRUE)

plot(d_te, y_te, type = "l", col = "grey80", ylim = c(min(0, pred), top),
     xlab = "", ylab = "Squared daily change (bp^2), axis clipped",
     main = sprintf("1-day-ahead forecast: infinitesimal boosting (t* = %.3g)", t_opt))
lines(d_te, y_22, col = "black", lwd = 1.5)
lines(d_te, pred, col = "red", lwd = 1.3)
legend("topright", c("Actual (daily)", "Actual (22-day average)", "Forecast"),
       col = c("grey80", "black", "red"), lwd = 2, bty = "n")

# ---- 9. Results ----
floor_f <- min(roll_mean(y[trva], 22), na.rm = TRUE)   # positive floor for QLIKE
stopifnot(floor_f > 0)
f <- pmax(pred, floor_f)

results <- data.frame(
  Model     = "Infinitesimal boosting",
  QLIKE     = mean(log(f) + y_te / f),
  RMSE      = rmse(pred, y_te),
  R_squared = 1 - sum((y_te - pred)^2) / sum((y_te - mean(y[trva]))^2)
)
print(results, row.names = FALSE)
