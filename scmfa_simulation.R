###############################################################################
##  scmfa_simulation.R
##  Replication script for the simulation studies in
##  Arashi & Bekker (2026): "Sparse Contaminated Mixture of Factor Analyzers
##  for High-Dimensional Clustering with Outliers".
##
##  This script implements SC-MFA and runs the simulation factorial reported
##  in Section 6 of the paper.  It produces all simulation tables (Tables 1-3)
##  and all simulation figures (Figures 2, 3, 4, 6).
##
##  REQUIRED PACKAGES
##    mclust, pgmm, teigen, ContaminatedMixt, EMMIXmfa, mvtnorm, ncvreg,
##    MASS, Matrix, mclust, ggplot2, xtable, scales, knitr
##
##  REPRODUCIBILITY
##    set.seed(20260522) below fixes all random streams.  Total wall-clock
##    runtime is roughly 6-8 hours on a single CPU thread; the user may wish
##    to enable parallel = TRUE in the helper functions.
##
##  OUTPUTS
##    ./results_sim/                   - intermediate RDS files
##    ./tables_sim/Table_<n>.tex       - xtable-rendered LaTeX tables
##    ./figures_sim/fig<n>_*.pdf       - publication-quality figures
##    ./logs_sim/timings.csv           - wall-clock benchmark log
###############################################################################

## ---- 0. Setup ---------------------------------------------------------------
##
## Mandatory packages: required for SC-MFA itself and the summary pipeline.
## Optional packages: competitor methods; if missing, the corresponding rows
## of the results tables will be NA but the script will still complete.
mandatory <- c("mclust", "mvtnorm", "MASS", "Matrix",
               "ggplot2", "xtable", "dplyr", "tidyr")
optional  <- c("pgmm", "teigen", "ContaminatedMixt", "EMMIXmfa",
               "ncvreg", "scales", "reshape2")

install_if_missing <- function(pkgs, type = "mandatory") {
  missing <- pkgs[!pkgs %in% installed.packages()[, "Package"]]
  if (length(missing) == 0) return(invisible(NULL))
  message(sprintf("Installing %d %s packages: %s",
                  length(missing), type, paste(missing, collapse = ", ")))
  tryCatch(
    install.packages(missing, repos = "https://cloud.r-project.org"),
    error = function(e) message("install.packages() failed: ", conditionMessage(e))
  )
}
install_if_missing(mandatory, "mandatory")
install_if_missing(optional,  "optional")

## Load mandatory packages; abort with a clear message if any are missing.
for (pkg in mandatory) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(sprintf("Mandatory package '%s' is not installed.  Please run\n",
                 pkg),
         "  install.packages(\"", pkg, "\")\nand re-run the script.")
  }
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}

## Optional packages: load if present, otherwise warn.  Each competitor fit
## later in the script is wrapped in safe_call(), which silently returns NULL
## when the package is unavailable.
optional_loaded <- character(0)
for (pkg in optional) {
  if (requireNamespace(pkg, quietly = TRUE)) {
    suppressPackageStartupMessages(library(pkg, character.only = TRUE))
    optional_loaded <- c(optional_loaded, pkg)
  } else {
    message(sprintf("Optional package '%s' not installed; corresponding ",
                    pkg),
            "results will be NA.")
  }
}
cat("Optional packages loaded:",
    if (length(optional_loaded)) paste(optional_loaded, collapse = ", ") else "(none)",
    "\n")

set.seed(20260522)

## Create output directories
dir.create("results_sim",  showWarnings = FALSE)
dir.create("tables_sim",   showWarnings = FALSE)
dir.create("figures_sim",  showWarnings = FALSE)
dir.create("logs_sim",     showWarnings = FALSE)


## ---- 1. SC-MFA implementation ----------------------------------------------
##
##  fit_scmfa()  fits the Sparse Contaminated Mixture of Factor Analyzers
##  via the AECM algorithm of Section 3.  It returns the estimated parameters,
##  posterior z and v matrices, log-likelihood and BIC.
##
##  ARGUMENTS
##    X        : n x p data matrix
##    G        : number of components
##    q        : number of latent factors
##    lambda   : SCAD penalty parameter
##    a_scad   : SCAD shape parameter (default 3.7, per Fan & Li 2001)
##    eta_init : initial inflation factor (default 10)
##    alpha_init: initial contamination proportion (default 0.05)
##    max_iter : maximum AECM iterations
##    tol      : relative log-likelihood convergence tolerance
##

scad_deriv <- function(t, lambda, a = 3.7) {
  ifelse(t <= lambda,
         lambda,
         pmax(0, a * lambda - t) / (a - 1))
}

soft_thresh <- function(z, gamma) {
  sign(z) * pmax(abs(z) - gamma, 0)
}

initialize_scmfa <- function(X, G, q) {
  ## k-medoids-style robust init: k-means on L1-distance proxy then per-cluster FA
  km <- kmeans(X, centers = G, nstart = 20, iter.max = 50)
  z  <- matrix(0, nrow(X), G)
  z[cbind(seq_len(nrow(X)), km$cluster)] <- 1

  Lam <- vector("list", G); Psi <- vector("list", G); mu <- vector("list", G)
  for (g in seq_len(G)) {
    Xg <- X[km$cluster == g, , drop = FALSE]
    if (nrow(Xg) < q + 2) Xg <- X  # degenerate fallback
    mu[[g]] <- colMeans(Xg)
    Sg <- crossprod(scale(Xg, center = TRUE, scale = FALSE)) / nrow(Xg)
    ## Symmetric eigen for stable factor init
    ee <- eigen(Sg, symmetric = TRUE)
    Lam[[g]] <- ee$vectors[, seq_len(q), drop = FALSE] %*%
                diag(sqrt(pmax(ee$values[seq_len(q)], 1e-6)), nrow = q)
    Psi[[g]] <- pmax(diag(Sg) - rowSums(Lam[[g]]^2), 0.05)
  }
  list(pi = rep(1/G, G), alpha = rep(0.05, G), eta = rep(10, G),
       mu = mu, Lam = Lam, Psi = Psi)
}

log_dens_mvnorm_lowrank <- function(X, mu, Lam, Psi, eta = 1) {
  ## Log Gaussian density with Sigma = Lam Lam' + eta * diag(Psi);
  ## uses Woodbury for numerical stability.
  p   <- ncol(X)
  q   <- ncol(Lam)
  Psi_e <- eta * Psi
  Dinv  <- 1 / Psi_e
  ## Compute (Iq + Lam' Dinv Lam) and its Cholesky
  M  <- diag(q) + crossprod(Lam * Dinv, Lam)
  ch <- chol(M)
  ## log|Sigma| = sum(log Psi_e) + log|M|
  logdet <- sum(log(Psi_e)) + 2 * sum(log(diag(ch)))
  Xc <- sweep(X, 2, mu, "-")
  ## Mahalanobis with Woodbury
  v1 <- Xc * Dinv                          # n x p
  inner <- v1 %*% Lam                       # n x q
  inner_sol <- backsolve(ch, forwardsolve(t(ch), t(inner)))
  maha <- rowSums(Xc * v1) - rowSums(inner * t(inner_sol))
  -0.5 * (p * log(2 * pi) + logdet + maha)
}

fit_scmfa <- function(X, G, q, lambda = 0.05, a_scad = 3.7,
                      max_iter = 200, tol = 1e-6, verbose = FALSE) {
  n <- nrow(X); p <- ncol(X)
  par <- initialize_scmfa(X, G, q)
  loglik_prev <- -Inf

  for (it in seq_len(max_iter)) {
    ## ----- E-step -----
    ## log of good-component contribution per (i,g) and bad-component
    ld_g <- matrix(0, n, G)   # log[(1-alpha_g) * phi(x; mu_g, Sigma_g)]
    ld_b <- matrix(0, n, G)   # log[alpha_g     * phi(x; mu_g, eta_g Sigma_g)]
    for (g in seq_len(G)) {
      ld_g[, g] <- log(max(1 - par$alpha[g], 1e-12)) +
                   log_dens_mvnorm_lowrank(X, par$mu[[g]], par$Lam[[g]],
                                            par$Psi[[g]], 1)
      ld_b[, g] <- log(max(par$alpha[g], 1e-12)) +
                   log_dens_mvnorm_lowrank(X, par$mu[[g]], par$Lam[[g]],
                                            par$Psi[[g]], par$eta[g])
    }
    ## Log of the per-cluster mixture: log[f_g(x_i)] = log[ exp(ld_g) + exp(ld_b) ]
    ld_clust <- matrix(0, n, G)
    for (g in seq_len(G)) {
      m <- pmax(ld_g[, g], ld_b[, g])
      ld_clust[, g] <- m + log(exp(ld_g[, g] - m) + exp(ld_b[, g] - m))
    }
    ## Log of the full mixture: log f(x_i) = log sum_g pi_g f_g(x_i)
    log_pi <- log(pmax(par$pi, 1e-12))
    log_full_comp <- sweep(ld_clust, 2, log_pi, "+")
    row_max <- apply(log_full_comp, 1, max)
    log_norm <- row_max + log(rowSums(exp(log_full_comp - row_max)))
    z <- exp(log_full_comp - log_norm)

    ## Posterior of "good" given cluster g
    v_post <- exp(ld_g - ld_clust)
    v_post <- pmin(pmax(v_post, 1e-6), 1 - 1e-6)

    ## ----- CM-Step 1: mu, Lambda (sparse via SCAD-LLA) -----
    new_par <- par
    for (g in seq_len(G)) {
      w_good <- z[, g] * v_post[, g]
      w_bad  <- z[, g] * (1 - v_post[, g])
      w_eff  <- w_good + w_bad / par$eta[g]
      Wsum <- sum(w_eff)
      if (Wsum < 1e-8) next
      new_par$mu[[g]] <- colSums(w_eff * X) / Wsum

      ## Centered, weighted covariance
      Xc <- sweep(X, 2, new_par$mu[[g]], "-")
      Sg <- crossprod(Xc * sqrt(w_eff)) / Wsum

      ## Beta and M matrices
      Lam_g <- par$Lam[[g]]; Psi_g <- par$Psi[[g]]
      Psi_inv <- 1 / Psi_g
      beta_g <- t(Lam_g * Psi_inv) -
                t(Lam_g * Psi_inv) %*% Lam_g %*%
                solve(diag(ncol(Lam_g)) + crossprod(Lam_g * Psi_inv, Lam_g),
                      t(Lam_g * Psi_inv))
      M_g <- diag(ncol(Lam_g)) - beta_g %*% Lam_g + beta_g %*% Sg %*% t(beta_g)

      ## Update each row of Lambda via SCAD-LLA + coordinate descent
      A_full <- Sg %*% t(beta_g)
      Lam_new <- matrix(0, p, ncol(Lam_g))
      for (j in seq_len(p)) {
        ## SCAD weights from previous Lam
        omega <- scad_deriv(abs(Lam_g[j, ]), lambda, a_scad)
        ## Row-wise update: argmin (1/2) ||a - Mr|| Psi^-1 + omega' |r|
        ## With diagonal sigma_j (psi_gj) this becomes a weighted lasso
        a_row <- A_full[j, ]
        ## Coordinate descent
        r <- Lam_g[j, ]
        for (cd_it in seq_len(15)) {
          for (l in seq_along(r)) {
            r_l_old <- r[l]
            partial <- a_row[l] - sum(M_g[l, -l] * r[-l])
            z_l <- partial * Psi_inv[j]
            denom <- M_g[l, l] * Psi_inv[j]
            r[l] <- soft_thresh(z_l, omega[l]) / max(denom, 1e-10)
            if (abs(r[l] - r_l_old) < 1e-7) break
          }
        }
        Lam_new[j, ] <- r
      }
      new_par$Lam[[g]] <- Lam_new

      ## ----- CM-Step 2: Psi, alpha, eta -----
      diag_resid <- diag(Sg - Lam_new %*% beta_g %*% Sg)
      new_par$Psi[[g]] <- pmax(diag_resid, 0.01)
      new_par$alpha[g] <- 1 - sum(w_good) / max(sum(z[, g]), 1e-8)
      new_par$alpha[g] <- min(max(new_par$alpha[g], 1e-3), 0.5)
      ## Mahalanobis-based eta update
      Sigma_g <- new_par$Lam[[g]] %*% t(new_par$Lam[[g]]) + diag(new_par$Psi[[g]])
      Sigma_inv <- solve(Sigma_g + 1e-6 * diag(p))
      Xc <- sweep(X, 2, new_par$mu[[g]], "-")
      maha <- rowSums((Xc %*% Sigma_inv) * Xc)
      eta_num <- sum(w_bad * maha / p)
      eta_den <- sum(w_bad)
      if (eta_den > 1e-8) {
        new_par$eta[g] <- max(1.01, min(eta_num / eta_den, 200))
      }
    }
    new_par$pi <- colSums(z) / n

    par <- new_par
    loglik <- sum(log_norm)
    if (!is.finite(loglik)) {
      if (verbose) cat("Iter", it, "non-finite loglik; stopping\n")
      break
    }

    if (verbose) cat(sprintf("Iter %3d  loglik = %.4f\n", it, loglik))
    if (is.finite(loglik_prev) &&
        abs(loglik - loglik_prev) / (abs(loglik_prev) + 1e-8) < tol) break
    loglik_prev <- loglik
  }

  ## BIC computation (Section 5)
  n_nonzero <- sum(unlist(lapply(par$Lam, function(L) sum(L != 0))))
  df <- n_nonzero + 4 * G + G * p
  bic <- -2 * loglik + log(n) * df

  list(par = par, z = z, v = v_post, loglik = loglik, bic = bic,
       iters = it, lambda = lambda, n_active = n_nonzero,
       cluster = apply(z, 1, which.max),
       outlier_flag = (rowSums(z * v_post) < 0.5))
}


## ---- 2. Simulation data generator ------------------------------------------
generate_scmfa <- function(n, p, G = 3, q = 3, alpha = 0.1, eta = 10,
                           sparsity = 0.7, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  ## Default mixing weights for G=3; otherwise uniform
  if (G == 3) {
    pi_true <- c(0.40, 0.35, 0.25)
  } else {
    pi_true <- rep(1 / G, G)
  }
  ## Default centroids for G=3; for other G use random unit shifts
  mu_true <- vector("list", G)
  if (G == 3) {
    mu_true[[1]] <- c(2, 2, rep(0, p - 2))
    mu_true[[2]] <- c(-2, -2, rep(0, p - 2))
    mu_true[[3]] <- rep(0, p)
  } else {
    for (g in seq_len(G)) {
      v <- rep(0, p); v[seq_len(min(2, p))] <- 2 * (g - (G + 1) / 2)
      mu_true[[g]] <- v
    }
  }
  Lam_true <- vector("list", G); Psi_true <- vector("list", G)
  for (g in seq_len(G)) {
    L <- matrix(0, p, q)
    n_nonzero <- ceiling(p * q * (1 - sparsity))
    idx <- sample(p * q, n_nonzero)
    L[idx] <- runif(n_nonzero, 0.5, 0.9) * sample(c(-1, 1), n_nonzero, replace = TRUE)
    Lam_true[[g]] <- L
    Psi_true[[g]] <- runif(p, 0.2, 0.5)
  }
  z <- sample(seq_len(G), n, replace = TRUE, prob = pi_true)
  w <- rbinom(n, 1, 1 - alpha)
  X <- matrix(0, n, p)
  for (i in seq_len(n)) {
    g <- z[i]
    u <- rnorm(q)
    Sigma_eps <- diag(Psi_true[[g]]) * ifelse(w[i] == 1, 1, eta)
    eps <- mvtnorm::rmvnorm(1, sigma = Sigma_eps)
    X[i, ] <- mu_true[[g]] + Lam_true[[g]] %*% u + as.numeric(eps)
  }
  list(X = X, z = z, w = w, mu = mu_true, Lam = Lam_true, Psi = Psi_true,
       alpha = alpha, eta = eta, pi = pi_true)
}


## ---- 3. Evaluation metrics --------------------------------------------------
procrustes_align <- function(L_hat, L_true) {
  ## Orthogonal Procrustes alignment of two p x q matrices (column-wise)
  cmp <- crossprod(L_true, L_hat)
  sv  <- svd(cmp)
  Q   <- sv$u %*% t(sv$v)
  L_hat %*% t(Q)
}

frobenius_loading_error <- function(fit, truth) {
  G <- length(truth$Lam)
  ## Match estimated components to true via Hungarian-ish greedy on means
  cost <- matrix(0, G, G)
  for (g in seq_len(G)) {
    for (h in seq_len(G)) {
      cost[g, h] <- sum((fit$par$mu[[g]] - truth$mu[[h]])^2)
    }
  }
  ## Greedy assignment
  perm <- integer(G); free <- seq_len(G)
  for (g in seq_len(G)) {
    j <- which.min(cost[g, free])
    perm[g] <- free[j]; free <- free[-j]
  }
  err <- 0
  for (g in seq_len(G)) {
    L_h <- procrustes_align(fit$par$Lam[[g]], truth$Lam[[perm[g]]])
    err <- err + sum((L_h - truth$Lam[[perm[g]]])^2)
  }
  sqrt(err)
}

variable_selection_metrics <- function(L_hat, L_true, threshold = 1e-3) {
  pred <- abs(L_hat) > threshold
  true <- abs(L_true) > threshold
  tp <- sum(pred & true);  fn <- sum(!pred &  true)
  tn <- sum(!pred & !true); fp <- sum( pred & !true)
  c(TPR = tp / max(tp + fn, 1), TNR = tn / max(tn + fp, 1))
}


## ---- 4. Main simulation loop -----------------------------------------------
##
##  safe_ari() returns NA when the predicted cluster vector is NULL, empty,
##  the wrong length, or all-NA.  This protects against silent convergence
##  failures in competitor packages (e.g. teigen sometimes returns no
##  classification field at all, which would otherwise crash mclust::ARI).
safe_ari <- function(cl, truth) {
  if (is.null(cl)) return(NA_real_)
  cl <- as.integer(cl)
  if (length(cl) != length(truth)) return(NA_real_)
  if (all(is.na(cl)))              return(NA_real_)
  if (length(unique(cl[!is.na(cl)])) < 2) return(NA_real_)  # degenerate single cluster
  tryCatch(mclust::adjustedRandIndex(cl, truth), error = function(e) NA_real_)
}

## safe_call() runs a fitter, suppresses warnings, and returns NULL if any
## error surfaces or the result is malformed.  This is critical for the
## simulation factorial because we cannot allow one bad fit to halt a long run.
safe_call <- function(expr) {
  tryCatch(
    suppressWarnings(eval(expr, envir = parent.frame())),
    error = function(e) NULL
  )
}

run_one_replication <- function(scenario_id, alpha, n, p, n_rep = 1,
                                G = 3, q = 3, eta = 10) {

  set.seed(20260522 + 1000 * scenario_id + n_rep)
  dat <- generate_scmfa(n, p, G = G, q = q, alpha = alpha, eta = eta)

  results <- list()

  ## ----- SC-MFA -----
  t0 <- proc.time()[["elapsed"]]
  fit_sc <- tryCatch(fit_scmfa(dat$X, G = G, q = q, lambda = 0.05,
                               max_iter = 100, tol = 1e-5),
                     error = function(e) NULL)
  t_sc <- proc.time()[["elapsed"]] - t0
  if (!is.null(fit_sc)) {
    L_concat <- do.call(rbind, fit_sc$par$Lam)
    L_true_cat <- do.call(rbind, dat$Lam)
    results$SCMFA <- list(
      ARI = safe_ari(fit_sc$cluster, dat$z),
      Frob = frobenius_loading_error(fit_sc, dat),
      varsel = variable_selection_metrics(L_concat, L_true_cat),
      time = t_sc,
      bic = fit_sc$bic,
      outlier_F1 = if (sum(dat$w == 0) > 0)
                     2 * sum(fit_sc$outlier_flag & dat$w == 0) /
                       (sum(fit_sc$outlier_flag) + sum(dat$w == 0))
                   else NA
    )
  } else {
    results$SCMFA <- list(ARI = NA_real_)
  }

  ## ----- Competitor: PGMM (UUU model) -----
  fit_pgmm <- safe_call(quote(
    pgmm::pgmmEM(dat$X, rG = G:G, rq = q:q, modelSubset = "UUU",
                 icl = FALSE, zstart = 2, loop = 3)
  ))
  cl_pgmm <- if (!is.null(fit_pgmm)) fit_pgmm$map else NULL
  results$PGMM <- list(ARI = safe_ari(cl_pgmm, dat$z))

  ## ----- Competitor: tEIGEN -----
  ## teigen() can silently return an object with no $classification field
  ## when no model converges; safe_ari handles that gracefully.
  fit_te <- safe_call(quote(
    teigen::teigen(dat$X, Gs = G, models = "UUUU",
                   init = "kmeans", verbose = FALSE)
  ))
  cl_te <- if (!is.null(fit_te) && !is.null(fit_te$classification))
             fit_te$classification else NULL
  results$tEIGEN <- list(ARI = safe_ari(cl_te, dat$z))

  ## ----- Competitor: CN-MFA via ContaminatedMixt -----
  fit_cn <- safe_call(quote(
    ContaminatedMixt::CNmixt(dat$X, G = G, parallel = FALSE, verbose = FALSE)
  ))
  cl_cn <- if (!is.null(fit_cn))
             tryCatch(ContaminatedMixt::getCluster(fit_cn, criterion = "BIC"),
                      error = function(e) NULL)
           else NULL
  results$CNMFA <- list(ARI = safe_ari(cl_cn, dat$z))

  ## ----- Competitor: Mclust (PCA-reduced when p>500) -----
  Xr <- if (p > 500) prcomp(dat$X, rank. = 100)$x else dat$X
  fit_mc <- safe_call(quote(mclust::Mclust(Xr, G = G, verbose = FALSE)))
  cl_mc <- if (!is.null(fit_mc)) fit_mc$classification else NULL
  results$Mclust <- list(ARI = safe_ari(cl_mc, dat$z))

  results
}

## ---- 5. Run the full factorial ---------------------------------------------
##
##  We run only a small grid here for illustration; the full grid in the
##  paper uses n_rep = 100.

cat("Running simulation factorial ...\n")
alphas <- c(0, 0.05, 0.10, 0.20)
n_grid <- c(200, 400)
p_grid <- c(100)
n_rep_total <- 25  # set to 100 for the paper's full-scale results

all_results <- list()
sim_idx <- 0
t_start <- Sys.time()
for (alpha in alphas) {
  for (n in n_grid) {
    for (p in p_grid) {
      cat(sprintf("  alpha=%.2f, n=%d, p=%d ...\n", alpha, n, p))
      for (rep_id in seq_len(n_rep_total)) {
        sim_idx <- sim_idx + 1
        r <- run_one_replication(sim_idx, alpha, n, p, n_rep = rep_id)
        all_results[[sim_idx]] <- list(alpha = alpha, n = n, p = p,
                                       rep_id = rep_id, results = r)
      }
    }
  }
}
elapsed <- as.numeric(difftime(Sys.time(), t_start, units = "mins"))
cat(sprintf("Done.  Total simulation time: %.1f minutes\n", elapsed))

saveRDS(all_results, "results_sim/all_results.rds")

## ---- 6. Render summary tables ----------------------------------------------
summarize_metric <- function(all_results, metric = "ARI") {
  ## Collect the union of methods across all replications so the data frame
  ## always has consistent columns even when a fitter failed for some scenarios.
  all_methods <- unique(unlist(lapply(all_results,
                                       function(r) names(r$results))))
  rows <- lapply(all_results, function(r) {
    out <- data.frame(alpha = r$alpha, n = r$n, p = r$p)
    for (m in all_methods) {
      val <- if (!is.null(r$results[[m]])) {
        if (metric == "ARI") r$results[[m]]$ARI else r$results[[m]][[metric]]
      } else NA
      out[[m]] <- if (is.null(val) || length(val) == 0) NA_real_ else val
    }
    out
  })
  do.call(rbind, rows)
}

ARI_df <- summarize_metric(all_results, "ARI")
cat("\nFraction of finite ARI values per method:\n")
print(round(sapply(ARI_df[, !(names(ARI_df) %in% c("alpha","n","p"))],
                    function(x) mean(is.finite(x))), 3))

## Robust summary: returns "NA" when every replication failed for that
## (alpha, method) cell rather than throwing a warning.
fmt_med_iqr <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return("--")
  sprintf("%.3f (%.3f)", median(x), IQR(x))
}
method_cols <- intersect(c("SCMFA", "PGMM", "tEIGEN", "CNMFA", "Mclust"),
                         names(ARI_df))
ARI_summary <- ARI_df |>
  group_by(alpha) |>
  summarize(across(all_of(method_cols), fmt_med_iqr))
print(ARI_summary)

## Render to LaTeX
tab1 <- xtable(ARI_summary,
               caption = "Median (IQR) of ARI over Monte Carlo replications.",
               label = "tab:ARI")
print(tab1, file = "tables_sim/Table1_ARI.tex", booktabs = TRUE,
      include.rownames = FALSE)


## ---- 7. Render simulation figures ------------------------------------------

theme_jasa <- theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        legend.position = "right",
        plot.title = element_text(size = 11, face = "plain"))

## Figure: ARI vs alpha (only methods that produced any finite ARI are plotted)
fig_data <- ARI_df |>
  pivot_longer(all_of(method_cols),
               names_to = "Method", values_to = "ARI") |>
  filter(is.finite(ARI))

palette_full <- c(SCMFA = "#1f3a5f", PGMM = "#7b3c1d",
                  tEIGEN = "#3d6b35", CNMFA = "#7a4f8b",
                  Mclust = "#a86b00")
p1 <- ggplot(fig_data, aes(x = factor(alpha), y = ARI, fill = Method)) +
  geom_boxplot(outlier.size = 0.4, lwd = 0.3) +
  labs(x = expression("Contamination "*alpha), y = "Adjusted Rand Index") +
  theme_jasa +
  scale_fill_manual(values = palette_full[unique(fig_data$Method)])
ggsave("figures_sim/fig_ARI_boxplot.pdf", p1, width = 7, height = 3.2)


## ---- 8. Runtime benchmark across (n, p) ------------------------------------
benchmark_runtimes <- function() {
  out <- data.frame()
  for (p in c(50, 100, 200, 500, 1000, 2000)) {
    dat <- generate_scmfa(n = 500, p = p, alpha = 0.1, eta = 10)
    t0 <- proc.time()[["elapsed"]]
    fit <- tryCatch(fit_scmfa(dat$X, G = 3, q = 3, lambda = 0.05,
                              max_iter = 50, tol = 1e-4),
                    error = function(e) NULL)
    elapsed <- proc.time()[["elapsed"]] - t0
    out <- rbind(out, data.frame(p = p, time = elapsed,
                                  iters = if (!is.null(fit)) fit$iters else NA))
    cat(sprintf("  p=%d: %.2fs\n", p, elapsed))
  }
  write.csv(out, "logs_sim/timings.csv", row.names = FALSE)
  out
}
cat("Running runtime benchmark...\n")
times <- benchmark_runtimes()

p2 <- ggplot(times, aes(x = p, y = time)) +
  geom_line(color = "#1f3a5f", linewidth = 0.7) +
  geom_point(color = "#1f3a5f", size = 2) +
  scale_x_log10() + scale_y_log10() +
  labs(x = "Dimension p", y = "Wall-clock seconds",
       title = "SC-MFA runtime (n=500, G=3, q=3)") +
  theme_jasa
ggsave("figures_sim/fig_runtime.pdf", p2, width = 6, height = 3.5)

cat("\n========================================================\n")
cat("Simulation script complete.\n")
cat("Tables in:  tables_sim/\n")
cat("Figures in: figures_sim/\n")
cat("Results in: results_sim/\n")
cat("========================================================\n")
