## =====================================================================
##  FINAL COMPARISON OF ALL VOLATILITY MODELS (test set, one day ahead)
##
##  Every model saves its one-day-ahead forecasts of v_t = (d_bps)^2 in
##  Forecasts/<MODEL>.csv with two columns:  date (YYYY-MM-DD), forecast
##  This script compares them on the SAME days and the SAME target:
##    1. accuracy: RMSE (main), QLIKE (robustness), out-of-sample R2
##    2. Diebold-Mariano tests (squared loss, Newey-West HAC variance,
##       Harvey-Leybourne-Newbold correction) for every pair of models
##    3. "set of best models": models NOT significantly worse than the
##       best one (Holm-adjusted DM p-value >= 5%)
##  Run from the project root. Package: none beyond base R.
## =====================================================================
rm(list = ls())
dir.create("Figures", showWarnings = FALSE)

## ---- 1. Realised values on the common test period --------------------
train <- read.csv("Data Files/Train_Data.csv")
test  <- read.csv("Data Files/Test_Data.csv")
test$date <- as.Date(test$date, format = "%m/%d/%Y")
real <- data.frame(date = test$date, v = test$v)

## ---- 2. Read every forecast file --------------------------------------
cat("Working directory:", getwd(), "\n")
files <- list.files("Forecasts", pattern = "\\.csv$", full.names = TRUE, recursive = TRUE)
if (length(files) == 0)
  stop("No forecast files found in '", file.path(getwd(), "Forecasts"), "'.\n",
       "Unzip Forecasts.zip in the project root (the folder that contains 'Data Files'),\n",
       "so that you get Forecasts/ARMA.csv, Forecasts/FARIMA.csv, ...")
cat("Forecast files found:", basename(files), "\n")
fc <- lapply(files, function(f) {
  d <- read.csv(f); d$date <- as.Date(d$date)
  setNames(d[, c("date", "forecast")], c("date", sub("\\.csv$", "", basename(f))))
})
## Simple benchmarks (only past information)
v_all <- c(train$v, test$v); n_tr <- nrow(train); n_te <- nrow(test)
ewma <- numeric(length(v_all)); ewma[1] <- mean(v_all[1:250])
for (t in 2:length(v_all)) ewma[t] <- 0.94 * ewma[t - 1] + 0.06 * v_all[t - 1]
fc[[length(fc) + 1]] <- data.frame(date = test$date, Train_mean = mean(train$v))
fc[[length(fc) + 1]] <- data.frame(date = test$date, EWMA = ewma[(n_tr + 1):(n_tr + n_te)])

## Keep only the days where EVERY model has a forecast
dat <- Reduce(function(a, b) merge(a, b, by = "date"), c(list(real), fc))
models <- setdiff(names(dat), c("date", "v"))
cat("Common test period:", format(min(dat$date)), "to", format(max(dat$date)),
    "-", nrow(dat), "days\n")
y <- dat$v

## ---- 3. Accuracy ------------------------------------------------------
floor_q <- 1                                         # QLIKE needs f > 0 (bp^2)
acc <- data.frame(model = models,
  RMSE  = sapply(models, function(m) sqrt(mean((y - dat[[m]])^2))),
  QLIKE = sapply(models, function(m) { f <- pmax(dat[[m]], floor_q); mean(log(f) + y / f) }))
acc$R2_oos <- 1 - acc$RMSE^2 / acc$RMSE[acc$model == "Train_mean"]^2
acc <- acc[order(acc$RMSE), ]
print(acc, digits = 4, row.names = FALSE)

## ---- 4. Diebold-Mariano with HAC variance -----------------------------
## d_t = L(model 1) - L(model 2); H0: E[d_t] = 0. Negative stat = model 1 better.
## NOTE: forecast::dm.test(h = 1) uses NO autocorrelation correction by
## default; volatility losses are autocorrelated, so Newey-West is used here.
dm_hac <- function(l1, l2, h = 1) {
  d <- l1 - l2; n <- length(d); u <- d - mean(d)
  L <- max(h - 1, floor(4 * (n / 100)^(2 / 9)))      # Newey-West bandwidth
  lrv <- sum(u^2) / n
  for (k in 1:L) lrv <- lrv + 2 * (1 - k / (L + 1)) * sum(u[-(1:k)] * u[1:(n - k)]) / n
  stat <- mean(d) / sqrt(lrv / n) * sqrt((n + 1 - 2 * h + h * (h - 1) / n) / n)   # HLN
  c(stat = stat, p = 2 * pt(-abs(stat), df = n - 1))
}
sq <- sapply(models, function(m) (y - dat[[m]])^2)    # squared-error losses

K <- length(models); ord <- acc$model
P <- S <- matrix(NA, K, K, dimnames = list(ord, ord))
for (i in ord) for (j in ord) if (i != j) {
  r <- dm_hac(sq[, i], sq[, j]); S[i, j] <- r["stat"]; P[i, j] <- r["p"]
}
cat("\nDM statistics (row vs column, negative = row better):\n"); print(round(S, 2))
cat("\nDM p-values (two-sided):\n"); print(round(P, 3))

## ---- 5. Each model vs the best (lowest RMSE), Holm correction ---------
best <- ord[1]
vs_best <- data.frame(model = ord[-1],
  DM     = S[ord[-1], best],                          # > 0: model worse than best
  p      = sapply(ord[-1], function(m) pt(-S[m, best], df = nrow(dat) - 1)))  # one-sided
vs_best$p_Holm <- p.adjust(vs_best$p, method = "holm")
vs_best$in_best_set <- vs_best$p_Holm >= 0.05
cat("\nBest model by RMSE:", best, "\n"); print(vs_best, digits = 3, row.names = FALSE)
cat("Set of best models (not significantly worse than", best, "):",
    paste(c(best, vs_best$model[vs_best$in_best_set]), collapse = ", "), "\n")

## ---- 6. Figures for the slides ------------------------------------------
lab <- c(FIGARCH = "AR(1)-FIGARCH(1,d,1)", FARIMA = "FARIMA(2,d,1)", ARMA = "ARMA(1,1)",
         GARCH = "AR(1)-GARCH(1,1)", GB_infinitesimal = "GB infinitesimal",
         GB_trees = "GB trees", EWMA = "EWMA (benchmark)", Train_mean = "Train mean (benchmark)")
nice <- function(m) ifelse(m %in% names(lab), lab[m], m)
best_set <- c(best, vs_best$model[vs_best$in_best_set])

## (a) ranking: gain in squared error vs the constant forecast
png("Figures/model_ranking.png", width = 10, height = 4.6, units = "in", res = 200)
par(mar = c(4.2, 13, 1, 1), cex.axis = 1.05)
a <- acc[rev(seq_len(nrow(acc))), ]
cols <- ifelse(a$model %in% best_set, "#3333B2", "grey60")
bp <- barplot(100 * a$R2_oos, names.arg = nice(a$model), horiz = TRUE, las = 1, col = cols,
              border = NA, xlim = c(0, 14.5),
              xlab = "Reduction in squared forecast error vs train mean (%)")
text(100 * a$R2_oos + 0.15, bp, sprintf("RMSE %.1f", a$RMSE), adj = 0, cex = 0.95)
legend("bottomright", c("not significantly worse than the best (DM, Holm)", "significantly worse"),
       fill = c("#3333B2", "grey60"), border = NA, bty = "n", cex = 0.95)
dev.off()

## (b) pairwise DM p-values: only significant pairs (p < 5%) are coloured
png("Figures/dm_comparison.png", width = 9, height = 6.5, units = "in", res = 200)
par(mar = c(10, 12, 3, 1))
Pm <- P[rev(ord), ord]
Z  <- ifelse(is.na(Pm), NA, ifelse(Pm < 0.05, 1, 0))
image(1:K, 1:K, t(Z), col = c("white", "#B8B8E6"), zlim = c(0, 1), axes = FALSE,
      xlab = "", ylab = "", main = "Pairwise Diebold-Mariano p-values (blue: p < 0.05)")
axis(1, 1:K, nice(ord), las = 2, cex.axis = 0.9); axis(2, 1:K, nice(rev(ord)), las = 1, cex.axis = 0.9)
abline(h = 0.5 + 0:K, v = 0.5 + 0:K, col = "grey85")
for (i in 1:K) for (j in 1:K) if (!is.na(Pm[j, i]))
  text(i, j, sprintf("%.2f", Pm[j, i]), cex = 0.9, font = if (Pm[j, i] < 0.05) 2 else 1)
box(); dev.off()
