## =====================================================================
##  FINAL COMPARISON OF THE VOLATILITY MODELS (test set, one day ahead)
##
##  Target: v_t = (Delta i_t)^2 (bps^2), the same for every model.
##  Test days: Dec 2019 - Nov 2026, parameters estimated on the train set.
##  Benchmark: the weak ARIMA, i.e. ARMA(1,1) on v_t (Model 1).
##
##  Each model has ONE file in the folder "Forecasts", with two columns
##      date (YYYY-MM-DD) , forecast (bps^2)
##  EWMA (lambda = 0.94) needs no file: it is computed here.
##
##  Losses:  QLIKE  L = log(f) + v / f   (MAIN: relative errors, not driven
##                                        by a few extreme days)
##           squared error L = (v - f)^2 (robustness; its mean is the MSE)
##  Both rank forecasts correctly with a noisy proxy (Patton, 2011).
##
##  Diebold-Mariano: d_t = L(model) - L(ARIMA), Newey-West (HAC) long-run
##  variance with Bartlett weights, Harvey-Leybourne-Newbold correction,
##  Holm adjustment over the 7 comparisons.
##
##  Run from the project root (the folder that contains "Data Files").
##  No extra package needed.
## =====================================================================
rm(list = ls())
dir.create("Figures", showWarnings = FALSE)

## ---- 0. The models, in the order of the slides ------------------------
models <- data.frame(
  id   = c("ARMA_GARCH", "GJR_GARCH", "EWMA", "PGARCH", "ARIMA", "FARIMA", "GB", "GB_infinitesimal"),
  name = c("ARMA-GARCH", "GJR-GARCH", "EWMA", "PGARCH (d=1)", "ARIMA (benchmark)",
           "FARIMA", "Gradient Boosting", "Infinitesimal GB"),
  stringsAsFactors = FALSE)
BENCH <- "ARIMA"

## ---- 1. Realised values -------------------------------------------------
train <- read.csv("Data Files/Train_Data.csv")
test  <- read.csv("Data Files/Test_Data.csv")
test$date <- as.Date(test$date, format = "%m/%d/%Y")

## ---- 2. Read the forecasts (stop with a clear message if one is missing) --
need <- setdiff(models$id, "EWMA")
path <- file.path("Forecasts", paste0(need, ".csv"))
if (any(!file.exists(path)))
  stop("Missing in '", file.path(getwd(), "Forecasts"), "': ",
       paste(basename(path[!file.exists(path)]), collapse = ", "),
       "\nCheck that R is in the project root and that the CSV files are in Forecasts/.")

dat <- data.frame(date = test$date, v = test$v)
for (i in seq_along(need)) {
  f <- read.csv(path[i]); f$date <- as.Date(f$date)
  dat <- merge(dat, setNames(f[, c("date", "forecast")], c("date", need[i])), by = "date")
}
## EWMA, RiskMetrics: forecast for day t uses squared changes up to t-1
v_all <- c(train$v, test$v); n_tr <- nrow(train)
ew <- numeric(length(v_all)); ew[1] <- mean(v_all[1:250])
for (t in 2:length(v_all)) ew[t] <- 0.94 * ew[t - 1] + 0.06 * v_all[t - 1]
dat <- merge(dat, data.frame(date = test$date, EWMA = ew[n_tr + seq_len(nrow(test))]), by = "date")

y <- dat$v; n <- nrow(dat); id <- models$id
cat("Test period:", format(min(dat$date)), "to", format(max(dat$date)), "-", n, "days\n")

## ---- 3. Daily losses ------------------------------------------------------
qfloor <- 0.01                                    # QLIKE needs f > 0 (never binds here)
L_ql <- sapply(id, function(m) { f <- pmax(dat[[m]], qfloor); log(f) + y / f })
L_sq <- sapply(id, function(m) (y - dat[[m]])^2)

## ---- 4. Diebold-Mariano with Newey-West (HAC) long-run variance ----------
dm_hac <- function(d, h = 1) {
  n <- length(d); u <- d - mean(d)
  L <- max(h - 1, floor(4 * (n / 100)^(2 / 9)))    # Newey-West rule: 6 lags here
  lrv <- sum(u^2) / n
  for (k in 1:L) lrv <- lrv + 2 * (1 - k / (L + 1)) * sum(u[-(1:k)] * u[1:(n - k)]) / n
  stat <- mean(d) / sqrt(lrv / n) * sqrt((n + 1 - 2 * h + h * (h - 1) / n) / n)   # HLN
  c(DM = stat, p = 2 * pt(-abs(stat), df = n - 1))
}

## ---- 5. Each model vs ARIMA (DM < 0: the model beats ARIMA) ---------------
others <- setdiff(id, BENCH)
res <- data.frame(model = models$name,
  QLIKE   = colMeans(L_ql),
  dQLIKE  = 1000 * (mean(L_ql[, BENCH]) - colMeans(L_ql)),   # x 1e-3, > 0: better than ARIMA
  RMSE    = sqrt(colMeans(L_sq)),
  dMSE    = 100 * (1 - colMeans(L_sq) / mean(L_sq[, BENCH])), # %,      > 0: better than ARIMA
  row.names = id)
dm_ql <- t(sapply(others, function(m) dm_hac(L_ql[, m] - L_ql[, BENCH])))
dm_sq <- t(sapply(others, function(m) dm_hac(L_sq[, m] - L_sq[, BENCH])))
res[others, "DM_ql"] <- dm_ql[, "DM"]; res[others, "p_ql"] <- dm_ql[, "p"]
res[others, "Holm_ql"] <- p.adjust(dm_ql[, "p"], "holm")
res[others, "DM_sq"] <- dm_sq[, "DM"]; res[others, "p_sq"] <- dm_sq[, "p"]
res[others, "Holm_sq"] <- p.adjust(dm_sq[, "p"], "holm")
cat("\nAccuracy and Diebold-Mariano vs ARIMA (two-sided, HAC):\n")
print(cbind(round(res[, 2:5], 4), round(res[, 6:11], 3)))

## ---- 6. Pairwise DM, QLIKE (Appendix H): row vs column, DM < 0 = row better
P <- S <- matrix(NA, length(id), length(id), dimnames = list(models$name, models$name))
for (i in seq_along(id)) for (j in seq_along(id)) if (i != j) {
  r <- dm_hac(L_ql[, id[i]] - L_ql[, id[j]]); S[i, j] <- r["DM"]; P[i, j] <- r["p"]
}
cat("\nPairwise DM statistics (QLIKE):\n"); print(round(S, 2))
cat("\nPairwise p-values (QLIKE):\n");     print(round(P, 3))

## ---- 7. Figures (Beamer blue) -------------------------------------------
BLUE <- "#3333B2"; LIGHT <- "#B8B8E6"

## (a) main slide: QLIKE gain vs ARIMA, models in the slide order (top to bottom)
png("Figures/model_ranking.png", width = 10, height = 4.6, units = "in", res = 200)
par(mar = c(4.2, 11, 1.6, 1), cex.axis = 1.05)
r <- res[rev(id), ]
cols <- ifelse(rownames(r) == BENCH, "grey60", BLUE)
lim <- c(1.15 * min(r$dQLIKE, 0), max(r$dQLIKE, 0) + 0.55 * max(abs(r$dQLIKE)))
bp <- barplot(r$dQLIKE, names.arg = r$model, horiz = TRUE, las = 1, col = cols, border = NA,
              xlim = lim, xlab = expression("Reduction in average QLIKE vs ARIMA (" %*% 10^-3 * ")"))
abline(v = 0, col = "grey30")
mtext(c("<- worse than ARIMA", "better than ARIMA ->"), side = 3, line = -0.2,
      at = c(lim[1] / 2, lim[2] / 2), cex = 0.95, col = "grey30")
off <- 0.02 * diff(lim)
text(ifelse(r$dQLIKE >= 0, r$dQLIKE + off, off), bp,
     sprintf("QLIKE %.4f", r$QLIKE), adj = 0, cex = 0.9)
dev.off()

## (b) pairwise p-values (QLIKE), significant pairs in light blue
png("Figures/dm_comparison.png", width = 9, height = 6.5, units = "in", res = 200)
par(mar = c(9, 10, 3, 1)); K <- length(id)
Pm <- P[rev(seq_len(K)), ]
Z  <- ifelse(is.na(Pm), NA, ifelse(Pm < 0.05, 1, 0))
image(1:K, 1:K, t(Z), col = c("white", LIGHT), zlim = c(0, 1), axes = FALSE, xlab = "", ylab = "",
      main = "Pairwise Diebold-Mariano p-values (QLIKE, HAC; blue: p < 0.05)")
axis(1, 1:K, models$name, las = 2, cex.axis = 0.9)
axis(2, 1:K, rev(models$name), las = 1, cex.axis = 0.9)
abline(h = 0.5 + 0:K, v = 0.5 + 0:K, col = "grey85")
for (i in 1:K) for (j in 1:K) if (!is.na(Pm[j, i]))
  text(i, j, sprintf("%.2f", Pm[j, i]), cex = 0.9, font = if (Pm[j, i] < 0.05) 2 else 1)
box(); dev.off()

write.csv(res, "Figures/comparison_results.csv")
cat("\nDone: Figures/model_ranking.png, Figures/dm_comparison.png, Figures/comparison_results.csv\n")