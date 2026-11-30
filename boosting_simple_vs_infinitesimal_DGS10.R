## =====================================================================
##  GRADIENT BOOSTING SIMPLE  vs  GRADIENT BOOSTING INFINITÉSIMAL (λ → 0)
##  Application : volatilité du rendement du Treasury 10 ans (DGS10)
##
##  Référence : Dombry & Esstafa (2024), ESAIM: PS 28, 227-257.
##
##  Méthodes comparées
##   (S1) Gradient boosting SIMPLE, learner = arbres (package gbm), λ fixé
##        -> boosting de Friedman (2001) / stochastique si bag < 1
##   (S2) Gradient boosting SIMPLE, learner LINÉAIRE (ridge sur random
##        Fourier features), λ in {1, 0.5, 0.1, 0.01}, m itérations
##        -> cadre du papier (Hyp. 2.1), formule exacte (Prop. 2.2)
##   (I)  Gradient boosting INFINITÉSIMAL (λ -> 0), même learner linéaire
##        -> formule limite (Prop. 2.6) : beta_t = V diag((1-e^{-t mu})/d) U' ytilde
##   (B)  Benchmarks : moyenne, EWMA, HAR (OLS), FARIMA(0,d,0)
##
##  Entrée : "Data Files/dgs10_clean.csv" (produit par le script de cleaning)
##  Packages : install.packages(c("dplyr","lubridate","gbm","fracdiff"))
## =====================================================================
suppressPackageStartupMessages({
  library(dplyr); library(lubridate); library(gbm); library(fracdiff)
})
set.seed(2026)

FILE <- "Data Files/dgs10_clean.csv"
stopifnot(file.exists(FILE))
dat   <- read.csv(FILE) %>%
  mutate(date = as.Date(date),
         across(c(DGS10, d_bps, v, v_abs), as.numeric))   # évite les colonnes 'integer'
dates <- dat$date

## ---------------------------------------------------------------------
## 0. Outils de score
## ---------------------------------------------------------------------
rmse  <- function(a, b) sqrt(mean((a - b)^2))
mae   <- function(a, b) mean(abs(a - b))
r2oos <- function(pred, y, bench) 1 - sum((y - pred)^2) / sum((y - bench)^2)

## ---------------------------------------------------------------------
## 1. Variables explicatives (uniquement le passé) et cible v_{t+H}
##    lags v_t..v_{t-4} + moyennes glissantes 5, 22, 66, 250 jours
## ---------------------------------------------------------------------
make_dataset <- function(v, H = 1, nlag = 5, wins = c(5, 22, 66, 250)) {
  n  <- length(v); cs <- c(0, cumsum(v))
  roll <- function(w) {
    out <- rep(NA_real_, n); i <- w:n
    out[i] <- (cs[i + 1] - cs[i - w + 1]) / w; out
  }
  lags <- sapply(0:(nlag - 1), function(k) c(rep(NA, k), v[1:(n - k)]))
  X <- cbind(lags, sapply(wins, roll))
  colnames(X) <- c(paste0("lag", 0:(nlag - 1)), paste0("ma", wins))
  y <- c(v[(1 + H):n], rep(NA, H))                  # cible v_{t+H}
  list(X = X, y = y, t = seq_len(n), ok = complete.cases(X) & !is.na(y))
}

## ---------------------------------------------------------------------
## 2. Learner linéaire faible : random Fourier features + ridge
##    f(x) = phi(x)' (Phi'Phi + nu I)^-1 Phi' Y   (de la forme sum_j Y_j g_j(x))
## ---------------------------------------------------------------------
rff_map <- function(q, m, h) list(W = matrix(rnorm(q * m, sd = 1 / h), q, m),
                                  b = runif(m, 0, 2 * pi), m = m)
rff_phi <- function(X, rf) sqrt(2 / rf$m) * cos(sweep(X %*% rf$W, 2, rf$b, "+"))

## SVD : Phi = U D V'  ->  S = U diag(mu) U',  mu_i = d_i^2/(d_i^2 + nu)
inf_boost_fit <- function(Phi, y, nu_rel = 0.05) {
  s  <- svd(Phi)
  nu <- nu_rel * s$d[1]^2                         # learner faible : nu grand
  list(V = s$v, d = s$d, nu = nu, mu = s$d^2 / (s$d^2 + nu),
       ybar = mean(y), utilde = crossprod(s$u, y - mean(y)))
}

## (I) Limite lambda -> 0 :  beta_t = V diag((1 - e^{-t mu})/d) U' ytilde
beta_t <- function(fit, t, tol = 1e-10) {
  keep <- fit$d > tol * max(fit$d)
  as.numeric(fit$V %*% (ifelse(keep, (1 - exp(-t * fit$mu)) / fit$d, 0) * fit$utilde))
}
## (S2) Boosting discret (forme close, Prop. 2.2) : (1 - e^{-t mu}) -> 1 - (1 - lambda mu)^m
beta_discrete <- function(fit, lambda, m, tol = 1e-10) {
  keep <- fit$d > tol * max(fit$d)
  as.numeric(fit$V %*% (ifelse(keep, (1 - (1 - lambda * fit$mu)^m) / fit$d, 0) * fit$utilde))
}
predict_beta <- function(fit, Phinew, beta) fit$ybar + as.numeric(Phinew %*% beta)
df_t <- function(fit, t) 1 + sum(1 - exp(-t * fit$mu))      # degrés de liberté

## Boosting simple écrit "à la main" (la vraie boucle F_{m+1} = F_m + lambda f(residus))
## -> sert à vérifier la formule close du boosting discret
boost_loop <- function(Phi, y, nu, lambda, m) {
  P  <- solve(crossprod(Phi) + nu * diag(ncol(Phi)), t(Phi))  # (Phi'Phi + nu I)^-1 Phi'
  yt <- y - mean(y); beta <- numeric(ncol(Phi))
  for (k in seq_len(m)) beta <- beta + lambda * as.numeric(P %*% (yt - Phi %*% beta))
  beta
}

## ---------------------------------------------------------------------
## 3. (S1) Gradient boosting simple avec arbres (gbm)
##     Tmax = lambda * M fixé : M = Tmax / lambda arbres (même "temps" t = lambda*m)
## ---------------------------------------------------------------------
gb_trees <- function(Xtr, ytr, Xva, yva, Xtrva, ytrva, Xte, lambda,
                     Tmax = 20, depth = 3, bag = 0.5, minobs = 20) {
  M   <- round(Tmax / lambda)
  mod <- gbm.fit(x = Xtr, y = ytr, distribution = "gaussian", n.trees = M,
                 shrinkage = lambda, interaction.depth = depth,
                 bag.fraction = bag, n.minobsinnode = minobs,
                 keep.data = FALSE, verbose = FALSE)
  grid  <- unique(round(seq(1, M, length.out = 200)))
  Pva   <- predict(mod, Xva, n.trees = grid)                     # matrice n_va x length(grid)
  err   <- apply(Pva, 2, function(p) rmse(p, yva))
  m_opt <- grid[which.min(err)]
  mod2  <- gbm.fit(x = Xtrva, y = ytrva, distribution = "gaussian", n.trees = m_opt,
                   shrinkage = lambda, interaction.depth = depth,
                   bag.fraction = bag, n.minobsinnode = minobs,
                   keep.data = FALSE, verbose = FALSE)
  list(lambda = lambda, grid = grid, err = err, m_opt = m_opt,
       pred = as.numeric(predict(mod2, Xte, n.trees = m_opt)))
}

## ---------------------------------------------------------------------
## 4. Benchmarks
## ---------------------------------------------------------------------
ewma_pred <- function(v, lambda = 0.94)                          # RiskMetrics
  as.numeric(stats::filter((1 - lambda) * v, lambda, method = "recursive"))

alpha_d <- function(d, J) {                                      # coef. de (1-L)^d
  a <- numeric(J + 1); a[1] <- 1
  for (j in 1:J) a[j + 1] <- a[j] * (j - 1 - d) / j; a
}
farima_pred1 <- function(v, i_end, idx, J = 500) {               # FARIMA(0,d,0), horizon 1
  d  <- fracdiff(v[max(1, i_end - 4999):i_end], nar = 0, nma = 0)$d   # 5000 dernières obs. (rapidité)
  mu <- mean(v[1:i_end]); al <- alpha_d(d, J); xc <- v - mu
  list(d = d, pred = sapply(idx, function(t) mu - sum(al[2:(J + 1)] * xc[t:(t - J + 1)])))
}

## ---------------------------------------------------------------------
## 5. Pipeline complet pour un horizon H
## ---------------------------------------------------------------------
run_all <- function(v, dates, H = 1, m_rff = 400, nu_rel = 0.05,
                    t_grid       = 10^seq(-1, 5, length.out = 100),
                    lambdas_lin  = c(1, 0.5, 0.1, 0.01),
                    lambdas_tree = c(0.1, 0.01), Tmax_tree = 20,
                    d_val  = as.Date("2013-01-01"), d_test = as.Date("2019-01-01"),
                    with_farima = (H == 1), verify = (H == 1), plot = TRUE) {

  D  <- make_dataset(v, H); y <- D$y
  iv <- which(dates >= d_val)[1]; it <- which(dates >= d_test)[1]
  tr   <- D$ok & (D$t + H < iv)                    # entraînement (purgé)
  va   <- D$ok & D$t >= iv & (D$t + H < it)        # validation  (purgée)
  te   <- D$ok & D$t >= it                         # test
  trva <- tr | va
  cat(sprintf("n_train = %d | n_val = %d | n_test = %d\n", sum(tr), sum(va), sum(te)))

  ## --- standardisation et noyau (estimés sur l'entraînement) ---
  mu_x <- colMeans(D$X[tr, ]); sd_x <- apply(D$X[tr, ], 2, sd)
  Z    <- scale(D$X, center = mu_x, scale = sd_x)
  h    <- median(dist(Z[sample(which(tr), 500), ]))
  rf   <- rff_map(ncol(Z), m_rff, h); Phi <- rff_phi(Z, rf)
  fit_tr   <- inf_boost_fit(Phi[tr, ],   y[tr],   nu_rel)
  fit_trva <- inf_boost_fit(Phi[trva, ], y[trva], nu_rel)

  ## --- (I) infinitésimal : t* par validation temporelle ---
  err_inf <- sapply(t_grid, function(t)
    rmse(predict_beta(fit_tr, Phi[va, ], beta_t(fit_tr, t)), y[va]))
  t_opt <- t_grid[which.min(err_inf)]
  cat(sprintf("[Infinitésimal] t* = %.3g | df(t*) = %.1f | RMSE val = %.4f\n",
              t_opt, df_t(fit_tr, t_opt), min(err_inf)))

  ## --- (S2) simple, learner linéaire : m* par validation pour chaque lambda ---
  disc <- lapply(lambdas_lin, function(lam) {
    m_grid <- unique(pmax(1, round(t_grid / lam)))
    e <- sapply(m_grid, function(m)
      rmse(predict_beta(fit_tr, Phi[va, ], beta_discrete(fit_tr, lam, m)), y[va]))
    list(lambda = lam, m_grid = m_grid, err = e, m_opt = m_grid[which.min(e)])
  })
  for (d in disc) cat(sprintf("[Simple linéaire] lambda = %-5g | m* = %-8d | t = lambda*m* = %.3g | RMSE val = %.4f\n",
                              d$lambda, d$m_opt, d$lambda * d$m_opt, min(d$err)))

  ## --- (S1) simple, arbres gbm ---
  Xdf <- as.data.frame(D$X)
  trees <- lapply(lambdas_tree, function(lam) {
    set.seed(2026 + H)
    r <- gb_trees(Xdf[tr, ], y[tr], Xdf[va, ], y[va], Xdf[trva, ], y[trva], Xdf[te, ],
                  lam, Tmax = Tmax_tree)
    cat(sprintf("[Simple arbres ] lambda = %-5g | M* = %-8d | t = lambda*M* = %.3g | RMSE val = %.4f\n",
                lam, r$m_opt, lam * r$m_opt, min(r$err)))
    r
  })

  ## --- prédictions test ---
  Phi_te <- Phi[te, ]; y_te <- y[te]
  preds  <- list()
  preds[["Moyenne (train+val)"]] <- rep(mean(y[trva]), sum(te))
  preds[["EWMA 0.94"]]           <- ewma_pred(v)[D$t[te]]
  har <- lm(y ~ ., data = data.frame(y = y[trva], Xdf[trva, ]))
  preds[["HAR (OLS)"]]           <- as.numeric(predict(har, newdata = Xdf[te, ]))
  if (with_farima) {
    ff <- farima_pred1(v, i_end = max(D$t[trva]), idx = D$t[te])
    preds[["FARIMA(0,d,0)"]] <- ff$pred
    cat("d estimé (fracdiff) =", round(ff$d, 3), "\n")
  }
  for (r in trees)
    preds[[sprintf("GB simple arbres  lambda=%g (M*=%d)", r$lambda, r$m_opt)]] <- r$pred
  for (d in disc)
    preds[[sprintf("GB simple linéaire lambda=%g (m*=%d)", d$lambda, d$m_opt)]] <-
      predict_beta(fit_trva, Phi_te, beta_discrete(fit_trva, d$lambda, d$m_opt))
  preds[[sprintf("GB INFINITÉSIMAL (t*=%.3g)", t_opt)]] <-
    predict_beta(fit_trva, Phi_te, beta_t(fit_trva, t_opt))

  p_ref <- preds[["Moyenne (train+val)"]]
  res <- t(sapply(preds, function(p) c(RMSE = rmse(p, y_te), MAE = mae(p, y_te),
                                       R2_oos = r2oos(p, y_te, p_ref))))
  cat(sprintf("\n--- Résultats TEST (>= %s), horizon H = %d ---\n", d_test, H))
  print(round(res, 4))

  ## --- Convergence discret -> limite (Prop. 2.6) sur le test ---
  lim <- predict_beta(fit_trva, Phi_te, beta_t(fit_trva, t_opt))
  cat("\n--- Convergence vers la limite (t = t*) : max |F^lambda - F_t| sur le test ---\n")
  conv <- sapply(c(1, 0.5, 0.1, 0.01, 0.001), function(lam) {
    m <- floor(t_opt / lam)
    max(abs(predict_beta(fit_trva, Phi_te, beta_discrete(fit_trva, lam, m)) - lim))
  })
  names(conv) <- paste0("lambda=", c(1, 0.5, 0.1, 0.01, 0.001)); print(signif(conv, 3))

  ## --- Vérification : boucle de boosting vs formule close ---
  if (verify) {
    b_loop <- boost_loop(Phi[tr, ], y[tr], fit_tr$nu, lambda = 0.1, m = 50)
    b_cls  <- beta_discrete(fit_tr, 0.1, 50)
    cat(sprintf("\nVérif. boucle vs formule close (lambda=0.1, m=50) : max|diff| = %.2e\n",
                max(abs(b_loop - b_cls))))
  }

  ## --- Graphiques ---
  if (plot) {
    op <- par(mfrow = c(2, 3)); on.exit(par(op))
    cols <- c("red", "orange", "darkgreen", "blue")
    yl <- range(c(err_inf, unlist(lapply(disc, `[[`, "err"))), na.rm = TRUE)
    plot(log10(t_grid), err_inf, type = "l", lwd = 2, ylim = yl, xlab = "log10(t), t = lambda*m",
         ylab = "RMSE validation", main = "Linéaire : discret vs limite")
    for (k in seq_along(disc))
      lines(log10(disc[[k]]$lambda * disc[[k]]$m_grid), disc[[k]]$err, col = cols[k], lty = 2)
    legend("topright", c("lambda -> 0", paste0("lambda=", lambdas_lin)), lwd = c(2, rep(1, 4)),
           lty = c(1, rep(2, 4)), col = c("black", cols), cex = 0.7)
    abline(v = log10(t_opt), lty = 3)

    plot(log10(trees[[1]]$lambda * trees[[1]]$grid), trees[[1]]$err, type = "l", col = 1,
         ylim = range(unlist(lapply(trees, `[[`, "err"))), xlab = "log10(t), t = lambda*M",
         ylab = "RMSE validation", main = "Arbres (gbm) : effet de lambda")
    for (k in seq_along(trees)[-1])
      lines(log10(trees[[k]]$lambda * trees[[k]]$grid), trees[[k]]$err, col = k)
    legend("topright", paste0("lambda=", sapply(trees, `[[`, "lambda")),
           col = seq_along(trees), lty = 1, cex = 0.7)

    plot(log10(t_grid), sapply(t_grid, function(t) df_t(fit_tr, t)), type = "l",
         xlab = "log10(t)", ylab = "df(t)", main = "Degrés de liberté (infinitésimal)")
    abline(v = log10(t_opt), lty = 3)

    plot(log10(fit_tr$mu), type = "l", xlab = "indice i", ylab = "log10(mu_i)",
         main = "Spectre de S")

    plot(dates[D$t[te]], y_te, type = "l", col = "grey75", xlab = "", ylab = "|d_bps|",
         main = sprintf("Test (H = %d)", H))
    lines(dates[D$t[te]], preds[[length(preds)]], col = "red")
    lines(dates[D$t[te]], trees[[length(trees)]]$pred, col = "blue")
    legend("topright", c("réel", "infinitésimal", "arbres"), col = c("grey75", "red", "blue"),
           lty = 1, cex = 0.7)

    barplot(res[, "R2_oos"], las = 2, cex.names = 0.5, main = "R2 hors échantillon")
  }
  invisible(list(table = res, t_opt = t_opt, disc = disc, trees = trees, conv = conv))
}

## =====================================================================
## 6. EXPÉRIENCES
## =====================================================================
## B (principale) : prévision de la volatilité |d_bps|, horizons 1 / 5 / 22 jours
QUICK <- TRUE        # TRUE : test rapide (H = 1, arbres lambda = 0.1 seulement)
                     # FALSE : expériences complètes (H = 1, 5, 22 ; arbres 0.1 et 0.01) -> plus long
Hs <- if (QUICK) 1 else c(1, 5, 22)
lt <- if (QUICK) 0.1 else c(0.1, 0.01)

res_B <- lapply(Hs, function(H) {
  cat("\n=================  Volatilité |d_bps|, H =", H, " =================\n")
  run_all(dat$v_abs, dates, H = H, lambdas_tree = lt)
})
names(res_B) <- paste0("H", Hs)

## A (contrôle) : moyenne des variations d_bps (résultat nul attendu)
cat("\n=================  Contrôle : d_bps (moyenne), H = 1  =================\n")
res_A <- run_all(dat$d_bps, dates, H = 1, with_farima = FALSE, lambdas_tree = lt)

## Récapitulatif : tableaux de test par horizon (volatilité)
for (nm in names(res_B)) { cat("\n#####", nm, "#####\n"); print(round(res_B[[nm]]$table, 4)) }



rm(list = ls())
setwd("chemin/vers/ton/projet")
QUICK <- FALSE
source("boosting_simple_vs_infinitesimal_DGS10.R", echo = FALSE)
res_B$H5$table     # tableau du test à 5 jours
res_B$H22$table    # idem à 22 jours
res_B$H1$conv      # convergence discret → limite
res_B$H5  <- run_all(dat$v_abs, dates, H = 5)
res_B$H22 <- run_all(dat$v_abs, dates, H = 22)






=====================================================================
## Graphe : prevision a 1 jour (boosting infinitesimal) vs valeurs reelles du test (2019+)
## A lancer APRES :  source("boosting_simple_vs_infinitesimal_DGS10.R", echo = FALSE)
## =====================================================================
H <- 1

## Recupere les resultats de H = 1 (ou les recalcule rapidement si absents)
r <- run_all(dat$v_abs, dates, H = 1, lambdas_tree = 0.1,
             with_farima = FALSE, verify = FALSE, plot = FALSE)
nm   <- grep("INFINIT", names(r$preds), value = TRUE)    # prevision du boosting infinitesimal
pred <- r$preds[[nm]]
y_te <- r$y_te                                            # valeurs reelles |d_bps| du test

## Dates des cibles : la prevision faite en t porte sur la date t + H
it   <- which(dates >= as.Date("2019-01-01"))[1]
d_te <- dates[(it + H):(it + H + length(y_te) - 1)]

## Moyenne realisee sur 22 jours (centree) : rend le niveau de volatilite lisible
rm22 <- as.numeric(stats::filter(y_te, rep(1 / 22, 22), sides = 2))

plot_it <- function() {
  par(mar = c(4, 4.5, 3, 1))
  plot(d_te, y_te, type = "l", col = "grey80", xlab = "", ylab = "|variation quotidienne| (pb)",
       main = sprintf("Prevision a 1 jour : boosting infinitesimal (t* = %.3g) vs reel, test 2019+", r$t_opt))
  lines(d_te, rm22, col = "black", lwd = 1.5)
  lines(d_te, pred, col = "red", lwd = 1.3)
  legend("topright", c("Reel (quotidien)", "Reel (moyenne 22 j)", "Prevision boosting infinitesimal"),
         col = c("grey70", "black", "red"), lwd = c(1, 1.5, 1.3), bty = "n", cex = 0.85)
}

plot_it()                                                  # affichage dans R

dir.create("Figures", showWarnings = FALSE)                # sauvegarde pour les slides
png("Figures/prediction_H1_infinitesimal.png", width = 12, height = 5.5, units = "in", res = 200)
plot_it(); dev.off()

cat(sprintf("RMSE = %.4f | MAE = %.4f | correlation = %.3f\n",
            sqrt(mean((pred - y_te)^2)), mean(abs(pred - y_te)), cor(pred, y_te)))

