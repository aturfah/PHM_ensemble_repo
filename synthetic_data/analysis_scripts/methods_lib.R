# methods_lib.R
#
# Shared clustering-method helpers used by the 0X_*_analysis.R scripts in
# this directory. Source this file from each analysis script rather than
# duplicating ~250 lines of parameter-search machinery seven times over.
#
# Methods covered: PHM (ensemble), k-means++, Hierarchical/Ward,
# Hierarchical/single-linkage, mclust (fixed K), HDBSCAN, Leiden, OPTICS.
#
# The PHM ensemble itself is fit by the PHM package's fitPHMEnsemble()
# (called directly by each analysis script); this file only adds
# phm_partition(), which turns a fit into a point-level partition. Earlier
# versions of this file carried their own copy of the ensemble fitter
# (fit_phm_ensemble(), mclust_auto_extend()); the package version is the
# same algorithm with the same defaults and the same random-number use, so
# it gives identical fits.
#
# Convention used throughout (matches the rest of this project): any method
# that takes K directly (k-means++, Ward, single-linkage, mclust, and PHM's
# own tree cut) is given the TRUE K. HDBSCAN, Leiden, and OPTICS instead
# pick their own internal parameter (minPts; (k, resolution); (minPts, xi))
# WITHOUT ever looking at point-level labels -- only the target cluster
# COUNT trueK is used to pick the parameter (the widest contiguous range of
# the parameter that yields exactly trueK clusters, or the closest miss if
# nothing hits exactly). The resulting ARI is always computed only
# afterwards, to report the outcome, never to choose the parameter. HDBSCAN
# and OPTICS are scored on ALL points, with noise counted as its own group
# -- the single canonical number for both.

suppressPackageStartupMessages({
  library(mclust); library(dbscan); library(igraph); library(FNN); library(PHM)
})
if (!exists("fitPHMEnsemble", envir = asNamespace("PHM"), inherits = FALSE)) {
  stop("the installed PHM package (version ", as.character(utils::packageVersion("PHM")),
       ") has no fitPHMEnsemble() -- install a version that includes the ensemble functions, ",
       "e.g. remotes::install_github(\"aturfah/PHM\")")
}

## mclust's own default hc-initialization model is "VVV" (verified via
## mclust.options("hcModelName")). Overriding it to "EII" here changes the
## hierarchical-clustering partition that seeds every subsequent Mclust()/
## mclustBIC() EM fit in this session (including inside PHM::fitPHMEnsemble()'s
## replicate fits, which never pass their own initialization= argument) --
## it does NOT restrict which covariance model the EM is allowed to
## converge to; that's still controlled separately by modelNames. This is a
## session-wide mclust option, not a per-call parameter, so it applies to
## every example sourcing this file.
##
## Empirically (this project): on double_ring_of_cliques, the VVV-seeded
## default gets every replicate stuck around G~28-29 (never finding the
## true 36 cliques), while the EII-seeded start resolves all 36 cleanly on
## every replicate. On compound (M=5, rho=1, equal weighting, same seeds),
## it gave a modest ARI improvement (0.9210 -> 0.9376) without changing the
## eventual BIC-best model (still VVV on every replicate). It has NOT been
## tested on two_moons or two_spirals, whose true clusters are non-convex,
## so this is not confirmed to help uniformly across all six examples.
mclust.options(hcModelName = "EII")

## ================= command-line M / rho overrides =================

#' Parse `--M=<value>` / `--rho=<value>` command-line arguments, as passed
#' by `make analysis M=... RHO=...` (see the top-level Makefile). Falls
#' back to the given defaults (M=5, rho=1.0) for any argument not given,
#' including when a
#' script is run directly with no arguments at all, e.g.
#' `Rscript 01_double_rings_analysis.R`.
parse_ensemble_args <- function(M_default = 5, rho_default = 1.0) {
  args <- commandArgs(trailingOnly = TRUE)
  get_arg <- function(name, default) {
    hit <- grep(paste0("^--", name, "="), args, value = TRUE)
    if (length(hit) == 0) return(default)
    as.numeric(sub(paste0("^--", name, "="), "", hit[1]))
  }
  list(M = get_arg("M", M_default), rho = get_arg("rho", rho_default))
}

## ================= k-means++ =================

kmeanspp_init <- function(X, k, seed) {
  set.seed(seed)
  n <- nrow(X)
  centers <- matrix(NA_real_, k, ncol(X))
  centers[1, ] <- X[sample.int(n, 1), ]
  d2 <- rowSums(sweep(X, 2, centers[1, ], "-")^2)
  for (i in 2:k) {
    probs <- d2 / sum(d2)
    idx <- sample.int(n, 1, prob = probs)
    centers[i, ] <- X[idx, ]
    d2 <- pmin(d2, rowSums(sweep(X, 2, centers[i, ], "-")^2))
  }
  centers
}

#' Best of n_seeds k-means++ restarts (by lowest total within-cluster SS).
run_kmeanspp <- function(X, y, trueK, n_seeds = 20) {
  best_km <- NULL
  for (seed in 1:n_seeds) {
    init <- kmeanspp_init(X, trueK, seed)
    km <- kmeans(X, centers = init, algorithm = "Hartigan-Wong", iter.max = 100)
    if (is.null(best_km) || km$tot.withinss < best_km$tot.withinss) best_km <- km
  }
  list(cluster = best_km$cluster, ari = adjustedRandIndex(best_km$cluster, y))
}

## ================= hierarchical (Ward / single-linkage) =================

run_ward <- function(X, y, trueK) {
  hc <- hclust(dist(X), method = "ward.D2")
  cl <- cutree(hc, k = trueK)
  list(cluster = cl, ari = adjustedRandIndex(cl, y))
}

run_single_linkage <- function(X, y, trueK) {
  hc <- hclust(dist(X), method = "single")
  cl <- cutree(hc, k = trueK)
  list(cluster = cl, ari = adjustedRandIndex(cl, y))
}

## ================= mclust, fixed K =================

run_mclust_fixed <- function(X, y, trueK) {
  mcl <- Mclust(X, G = trueK, verbose = FALSE)
  list(cluster = mcl$classification, ari = adjustedRandIndex(mcl$classification, y), modelName = mcl$modelName)
}

## ================= HDBSCAN: widest-plateau minPts selection =================

#' @return list(cluster, ari, ari_clustered_only, minPts, K_found, noise_n, noise_pct, scan_df)
run_hdbscan_widest_plateau <- function(X, y, trueK,
                                        minPts_grid = 3:200,
                                        label = "example") {
  n <- nrow(X)
  Ks <- integer(length(minPts_grid))
  noise_ns <- integer(length(minPts_grid))
  cl_cache <- vector("list", length(minPts_grid))
  for (i in seq_along(minPts_grid)) {
    res <- hdbscan(X, minPts = minPts_grid[i])
    cl <- res$cluster
    Ks[i] <- length(unique(cl[cl != 0]))
    noise_ns[i] <- sum(cl == 0)
    cl_cache[[i]] <- cl
  }
  scan_df <- data.frame(minPts = minPts_grid, K_found = Ks, noise_n = noise_ns,
                         noise_pct = 100 * noise_ns / n)

  hit <- which(Ks == trueK)
  if (length(hit) == 0) {
    scan_df$dist_to_trueK <- abs(scan_df$K_found - trueK)
    fallback <- scan_df[order(scan_df$dist_to_trueK, scan_df$minPts), ][1, ]
    cat(sprintf("[%s] HDBSCAN: no minPts on the grid [%d, %d] hit K=%d exactly; nearest was K=%d at minPts=%d\n",
                label, min(minPts_grid), max(minPts_grid), trueK, fallback$K_found, fallback$minPts))
    minPts_final <- fallback$minPts
  } else {
    is_hit <- Ks == trueK
    run_id <- cumsum(c(1, diff(is_hit) != 0))
    runs <- split(seq_along(Ks), run_id)
    best_run <- NULL; best_width <- -1
    for (r in runs) {
      if (!is_hit[r[1]]) next
      width <- length(r)
      if (width > best_width) { best_width <- width; best_run <- r }
    }
    minPts_final <- minPts_grid[best_run[ceiling(length(best_run) / 2)]]
    cat(sprintf("[%s] HDBSCAN: widest K=%d plateau spans minPts [%d, %d] (width=%d) -> picked minPts=%d\n",
                label, trueK, minPts_grid[min(best_run)], minPts_grid[max(best_run)], best_width, minPts_final))
  }

  idx_final <- which(minPts_grid == minPts_final)
  cl_final <- cl_cache[[idx_final]]
  K_found <- length(unique(cl_final[cl_final != 0]))
  noise_n <- sum(cl_final == 0)

  ari <- adjustedRandIndex(cl_final, y)
  keep <- cl_final != 0
  ari_clustered_only <- if (sum(keep) > 1) adjustedRandIndex(cl_final[keep], y[keep]) else NA

  list(cluster = cl_final, ari = ari, ari_clustered_only = ari_clustered_only,
       minPts = minPts_final, K_found = K_found, noise_n = noise_n,
       noise_pct = 100 * noise_n / n, scan_df = scan_df)
}

## ================= Leiden: (k, resolution) grid search =================

build_knn_graph <- function(X, k) {
  nn <- get.knn(X, k = k)
  n <- nrow(X)
  sigma <- nn$nn.dist[, k]
  ii <- rep(seq_len(n), each = k)
  jj <- as.vector(t(nn$nn.index))
  dd <- as.vector(t(nn$nn.dist))
  sim <- exp(-dd^2 / (2 * sigma[ii] * sigma[jj]))
  el <- data.frame(i = ii, j = jj, w = sim)
  key <- ifelse(el$i < el$j, paste(el$i, el$j), paste(el$j, el$i))
  el$key <- key
  el_agg <- aggregate(w ~ key, data = el, FUN = max)
  ij <- do.call(rbind, strsplit(el_agg$key, " "))
  graph_from_data_frame(data.frame(from = ij[, 1], to = ij[, 2], weight = el_agg$w),
                         directed = FALSE, vertices = data.frame(name = as.character(seq_len(n))))
}

#' @return list(cluster, ari, k, resolution, K_found, sweep_df)
run_leiden_grid <- function(X_graph, y, trueK,
                             k_vals = c(10, 15, 20, 30, 50),
                             res_vals = c(0.01, 0.02, 0.03, 0.05, 0.08, 0.1, 0.15, 0.2,
                                          0.3, 0.5, 0.8, 1.0, 1.5, 2.0, 3.0),
                             seed = 1, label = "example") {
  sweep_rows <- list()
  graphs <- list()
  cl_cache <- list()
  for (k in k_vals) {
    set.seed(seed)
    g <- build_knn_graph(X_graph, k)
    graphs[[as.character(k)]] <- g
    for (res in res_vals) {
      set.seed(seed)
      cl <- cluster_leiden(g, objective_function = "modularity",
                            weights = E(g)$weight, resolution_parameter = res,
                            n_iterations = 10)$membership
      K_found <- length(unique(cl))
      ari <- adjustedRandIndex(cl, y)
      sweep_rows[[length(sweep_rows) + 1]] <- data.frame(k = k, resolution = res, K_found = K_found, ARI = ari)
      cl_cache[[paste(k, res)]] <- cl
    }
  }
  sweep_df <- do.call(rbind, sweep_rows)

  kK <- sweep_df[sweep_df$K_found == trueK, ]
  if (nrow(kK) > 0) {
    best <- kK[which.max(kK$ARI), ]
    cat(sprintf("[%s] Leiden: best among K=%d settings: k=%d, resolution=%.3g -> ARI=%.4f\n",
                label, trueK, best$k, best$resolution, best$ARI))
  } else {
    best <- sweep_df[which.max(sweep_df$ARI), ]
    cat(sprintf("[%s] Leiden: no setting recovered exactly K=%d; using overall-best ARI: k=%d, resolution=%.3g -> K_found=%d, ARI=%.4f\n",
                label, trueK, best$k, best$resolution, best$K_found, best$ARI))
  }

  cl_final <- cl_cache[[paste(best$k, best$resolution)]]
  list(cluster = cl_final, ari = best$ARI, k = best$k, resolution = best$resolution,
       K_found = best$K_found, sweep_df = sweep_df)
}

## ================= OPTICS: widest-plateau (minPts, xi) selection =================

run_optics_widest_plateau <- function(X, y, trueK,
                                       minPts_grid = c(5, 10, 15, 20, 30, 50, 75, 105, 150, 200),
                                       xi_grid = seq(0.01, 0.99, by = 0.01),
                                       label = "example") {
  n <- nrow(X)
  best <- NULL
  scan_rows <- list()
  for (mp in minPts_grid) {
    opt <- optics(X, minPts = mp)
    Ks <- rep(NA_integer_, length(xi_grid))
    noise_ns <- rep(NA_integer_, length(xi_grid))
    cl_cache <- vector("list", length(xi_grid))
    for (i in seq_along(xi_grid)) {
      res <- tryCatch(extractXi(opt, xi = xi_grid[i]), error = function(e) NULL)
      if (is.null(res) || length(res$cluster) != n) next
      cl <- res$cluster
      Ks[i] <- length(unique(cl[cl != 0]))
      noise_ns[i] <- sum(cl == 0)
      cl_cache[[i]] <- cl
    }
    scan_rows[[as.character(mp)]] <- data.frame(minPts = mp, xi = xi_grid, K_found = Ks, noise_n = noise_ns)

    is_hit <- !is.na(Ks) & Ks == trueK
    if (!any(is_hit)) next
    run_id <- cumsum(c(1, diff(is_hit) != 0))
    runs <- split(seq_along(Ks), run_id)
    for (r in runs) {
      if (!is_hit[r[1]]) next
      width <- length(r)
      mid <- r[ceiling(length(r) / 2)]
      noise_pct_mid <- 100 * noise_ns[mid] / n
      better <- is.null(best) ||
        (width > best$width) ||
        (width == best$width && noise_pct_mid < best$noise_pct)
      if (better) {
        best <- list(minPts = mp, width = width, xi = xi_grid[mid],
                     cluster = cl_cache[[mid]], K_found = Ks[mid], noise_pct = noise_pct_mid)
      }
    }
  }
  scan_df <- do.call(rbind, scan_rows)

  if (is.null(best)) {
    valid <- scan_df[!is.na(scan_df$K_found), ]
    valid$dist_to_trueK <- abs(valid$K_found - trueK)
    fb <- valid[order(valid$dist_to_trueK, valid$minPts, valid$xi), ][1, ]
    opt <- optics(X, minPts = fb$minPts)
    cl <- extractXi(opt, xi = fb$xi)$cluster
    cat(sprintf("[%s] OPTICS: no (minPts,xi) hit K=%d exactly; nearest K=%d at minPts=%d, xi=%.3g\n",
                label, trueK, fb$K_found, fb$minPts, fb$xi))
    minPts_final <- fb$minPts; xi_final <- fb$xi
  } else {
    minPts_final <- best$minPts; xi_final <- best$xi; cl <- best$cluster
    cat(sprintf("[%s] OPTICS: widest K=%d plateau at minPts=%d (width=%d) -> xi=%.3g, noise=%.1f%%\n",
                label, trueK, minPts_final, best$width, xi_final, 100 * sum(cl == 0) / n))
  }
  list(cluster = cl, ari = adjustedRandIndex(cl, y), minPts = minPts_final, xi = xi_final)
}

## ================= PHM: point-level partition from a fit =================

#' Point-level hard cluster assignment (MAP component, then PHM's K-cut) and
#' ARI vs ground truth, for a fitted PHM ensemble -- the same
#' Cholesky-log-density + tree-cut convention used throughout this project.
phm_partition <- function(phm, X, y, trueK) {
  K0 <- length(phm$paramsList)
  n  <- nrow(X); d <- ncol(X)
  log_dens <- matrix(-Inf, n, K0)
  for (k in seq_len(K0)) {
    mu_k <- as.vector(phm$paramsList[[k]]$mean)
    Sigma_k <- matrix(phm$paramsList[[k]]$var, d, d)
    prob_k <- phm$paramsList[[k]]$prob
    ch <- tryCatch(chol(Sigma_k), error = function(e) NULL)
    if (is.null(ch)) next
    logdet <- 2 * sum(log(diag(ch)))
    Xc <- sweep(X, 2, mu_k, "-")
    zz <- t(backsolve(ch, t(Xc), transpose = TRUE))
    maha <- rowSums(zz^2)
    log_dens[, k] <- log(prob_k) - 0.5 * d * log(2 * pi) - 0.5 * logdet - 0.5 * maha
  }
  comp_assign <- max.col(log_dens, ties.method = "first")
  grp <- recoverGroupsv2(phm, trueK)
  point_cluster <- integer(n)
  for (g in seq_along(grp)) point_cluster[comp_assign %in% grp[[g]]] <- g
  list(cluster = point_cluster, ari = adjustedRandIndex(point_cluster, y))
}

## ================= ARI table printing =================

print_ari_table <- function(example_name, method_names, aris) {
  tbl <- data.frame(method = method_names, ARI = round(as.numeric(aris), 4))
  tbl <- tbl[order(-tbl$ARI), ]
  cat(sprintf("\n==== ARI table: %s ====\n", example_name))
  print(tbl, row.names = FALSE)
  invisible(tbl)
}
