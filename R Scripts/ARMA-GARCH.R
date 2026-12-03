# =====================================================================
#  ARMA-GARCH model - US 10-year Treasury yield (DGS10)
# =====================================================================

# 0. Packages ---------------------------------------------------------
pkgs <- c("tseries", "forecast", "rugarch")
missing_pkgs <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(missing_pkgs)) install.packages(missing_pkgs)
library(tseries); library(forecast); library(rugarch)

# 1. Import -----------------------------------------------------------
train <- read.csv("C:/Users/user/Downloads/Train_Data.csv")
test  <- read.csv("C:/Users/user/Downloads/Test_Data.csv")
head(train)
y_train <- train[, 2]   # column 2 = DGS10
y_test  <- test[, 2]

# 2. Level + stationarity tests ---------------------------------------
plot(y_train, type = "l", main = "DGS10 - train")
adf.test(y_train)       # H0: non-stationary
kpss.test(y_train)      # H0: stationary

# 3. Daily changes in basis points ------------------------------------
r_train <- diff(y_train) * 100
r_test  <- diff(c(tail(y_train, 1), y_test)) * 100
plot(r_train, type = "l", main = "Daily changes (bp)")
adf.test(r_train)

# 4. ACF / PACF -------------------------------------------------------
par(mfrow = c(1, 2)); acf(r_train); pacf(r_train)

# 5. ARMA model -------------------------------------------------------
arma <- auto.arima(r_train, d = 0, seasonal = FALSE)
summary(arma)
checkresiduals(arma)

# 6. ARCH effect test -------------------------------------------------
Box.test(residuals(arma)^2, lag = 10, type = "Ljung-Box")
par(mfrow = c(1, 1)); acf(residuals(arma)^2, main = "ACF of squared ARMA residuals")

# 7. AR(1)-GARCH(1,1) with Student-t ----------------------------------
ord  <- arimaorder(arma)
spec <- ugarchspec(variance.model = list(model = "sGARCH", garchOrder = c(1, 1)),
                   mean.model = list(armaOrder = c(ord[1], ord[3])),
                   distribution.model = "std")
fit <- ugarchfit(spec, r_train)
fit

# 8. Diagnostics ------------------------------------------------------
z <- residuals(fit, standardize = TRUE)
Box.test(z,   lag = 10, type = "Ljung-Box")   # weak white noise
Box.test(z^2, lag = 10, type = "Ljung-Box")   # semi-strong white noise
plot(fit, which = 3)                          # conditional volatility
plot(fit, which = 9)                          # QQ-plot

# 9. Out-of-sample forecast on the test set ---------------------------
fit2 <- ugarchfit(spec, c(r_train, r_test), out.sample = length(r_test))
fc   <- ugarchforecast(fit2, n.ahead = 1, n.roll = length(r_test) - 1)

mu_hat  <- as.numeric(fitted(fc))
sig_hat <- as.numeric(sigma(fc))
actual  <- as.numeric(r_test)
e       <- actual - mu_hat

plot(r_test^2, type = "h", col = "grey", ylim = c(0, 400),
     main = "Test: squared changes vs forecast variance",
     xlab = "Day (test set)", ylab = "bp²")
lines(sig_hat^2, col = "red", lwd = 2)
legend("topright", legend = c("Squared daily change", "Forecast variance (σ²)"),
       col = c("grey", "red"), lwd = c(1, 2), bty = "n")

# 10. RMSE vs benchmarks ----------------------------------------------
round(data.frame(
  GARCH     = c(sqrt(mean(e^2)),                        sqrt(mean((abs(e) - sig_hat)^2))),
  Benchmark = c(sqrt(mean((actual - mean(r_train))^2)), sqrt(mean((abs(e) - sd(r_train))^2))),
  row.names = c("Mean (bp)", "Volatility (bp)")), 3)

# 11. Diebold-Mariano tests -------------------------------------------
dm.test(e, actual - mean(r_train), h = 1, power = 2)                  # mean
dm.test(abs(e) - sig_hat, abs(e) - sd(r_train), h = 1, power = 2)     # volatility

# 12. Save all plots as PNG -------------------------------------------
out <- file.path(Sys.getenv("USERPROFILE"), "Documents", "garch_plots")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
print(out)                          # where the plots will be saved
print(file.access(out, 2) == 0)     # TRUE = R can write there
f <- function(name) file.path(out, name)

png(f("1_level_train.png"), 1000, 600);  plot(y_train, type = "l", main = "DGS10 - train"); dev.off()
png(f("2_daily_changes.png"), 1000, 600); plot(r_train, type = "l", main = "Daily changes (bp)"); dev.off()
png(f("3_acf_pacf.png"), 1200, 500); par(mfrow = c(1, 2)); acf(r_train); pacf(r_train); dev.off()
png(f("4_arma_residuals.png"), 1000, 700); print(checkresiduals(arma, test = FALSE)); dev.off()
png(f("5_acf_squared_residuals.png"), 1000, 600)
acf(residuals(arma)^2, main = "ACF of squared ARMA residuals"); dev.off()
png(f("6_conditional_volatility.png"), 1000, 600); plot(fit, which = 3); dev.off()
png(f("7_qqplot.png"), 800, 800); plot(fit, which = 9); dev.off()
png(f("8_test_forecast_variance.png"), 1000, 600)
plot(r_test^2, type = "h", col = "grey", ylim = c(0, 400),
     main = "Test: squared changes vs forecast variance",
     xlab = "Day (test set)", ylab = "bp²")
lines(sig_hat^2, col = "red", lwd = 2)
legend("topright", legend = c("Squared daily change", "Forecast variance (σ²)"),
       col = c("grey", "red"), lwd = c(1, 2), bty = "n")
dev.off()

