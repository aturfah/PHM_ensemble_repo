# double_ring_of_cliques_analysis_original.R
#
# The ORIGINAL PHM-ensemble pipeline that produced the clean 36-clique /
# 2-ring split for this example, recovered from
# /home/claude/work/analysis/collected_examples/07_ring_of_cliques/ (three
# separate scripts there: run_ensemble_step1.R, run_ensemble_step2.R,
# plot_dendro_heat_ring2v2.R -- combined into this single script).
#
# This predates fit_phm_ensemble() in methods_lib.R and is NOT equivalent
# to it. One difference that matters here:
#   1. Each replicate's EM is seeded with an explicit hc(..., modelName =
#      "EII") hierarchical-clustering initialization, instead of relying
#      on mclust's own default init. Confirmed directly: mclust's own
#      default init gets stuck around K~29-30 for this geometry, while the
#      hc(EII) seed lets every replicate cleanly resolve all 36 cliques
#      (model=EII, K=36 on all 5 replicates, verified with the ORIGINAL
#      bootstrap-with-replacement sampling below; this version instead
#      samples each replicate WITHOUT replacement).
#
# Requires double_ring_of_cliques.rds in this directory -- run
# double_ring_of_cliques_sim.R first if it isn't there yet.
#
# Writes ring_of_cliques_dendrogram_heatmap_original.pdf to this directory.

suppressPackageStartupMessages({
  library(PHM); library(mclust); library(parallel); library(ggplot2); library(patchwork)
})

dat <- readRDS("double_ring_of_cliques.rds")
X <- dat$X
y <- dat$y
n_blobs <- dat$n_blobs   # 36
n <- nrow(X)
trueK <- n_blobs

## ================= Stage 1: subsample ensemble (no replacement), hc(EII)-seeded EM =================
M <- 5
rho <- 1.0
G <- 1:50
numCores <- 2
subsampSize <- round(rho * n)

cat(sprintf("n=%d, M=%d replicates, rho=%.2f -> subsampSize=%d, G=1:%d, numCores=%d\n",
            n, M, rho, subsampSize, max(G), numCores))
cat(sprintf("START %s\n", format(Sys.time())))

set.seed(80000)
seeds <- sample.int(1e7, M)

fit_one <- function(idx) {
  t0 <- Sys.time()
  set.seed(seeds[idx])
  sub_idx <- sample.int(n, subsampSize, replace = FALSE)
  sub_dat <- X[sub_idx, ]
  ## NOTE: mclust's own default initialization gets stuck at K~29-30 for
  ## this geometry. Passing an explicit hc()-based initialization (EII,
  ## computed on this replicate's own subsample) fixes it -- lets
  ## every replicate recover all 36 blobs cleanly.
  hcInit <- mclust::hc(sub_dat, modelName = "EII")
  mcl <- mclust::Mclust(sub_dat, G = G, initialization = list(hcPairs = hcInit), verbose = FALSE)
  params <- constructPmcParamsMclust(mcl)
  for (g in seq_along(params)) params[[g]]$class <- paste(params[[g]]$class, idx, sep = "_")
  dt <- as.numeric(Sys.time() - t0, units = "secs")
  list(idx = idx, params = params, K = mcl$G, modelName = mcl$modelName, dt = dt)
}

t_start <- Sys.time()
batches <- split(1:M, ceiling(seq_along(1:M) / numCores))
all_results <- vector("list", M)

for (b in seq_along(batches)) {
  idxs <- batches[[b]]
  res <- mclapply(idxs, fit_one, mc.cores = numCores)
  for (r in res) {
    all_results[[r$idx]] <- r
    elapsed <- as.numeric(Sys.time() - t_start, units = "secs")
    cat(sprintf("replicate %d/%d done  K=%d  model=%s  fit_time=%.1fs  elapsed=%.1fs\n",
                r$idx, M, r$K, r$modelName, r$dt, elapsed))
    flush(stdout())
  }
}

ens_params <- do.call(c, lapply(all_results, `[[`, "params"))
for (i in seq_along(ens_params)) ens_params[[i]]$prob <- ens_params[[i]]$prob / M

total_dt <- as.numeric(Sys.time() - t_start, units = "secs")
cat(sprintf("STAGE1_DONE  total_components=%d  total_time=%.1fs\n",
            length(ens_params), total_dt))

## ================= Stage 2: PHMv2 ensemble fit =================
set.seed(80000)
t0 <- Sys.time()
phm <- PHMv2(paramsList = ens_params, scaling = "alpha", mcSamples = 2e5, batchSize = 1e5, numCores = numCores)
dt <- as.numeric(Sys.time() - t0, units = "secs")
cat(sprintf("STAGE2_DONE  PHMv2 fit_time=%.1fs  mergeCriterion=%s\n", dt, phm$mergeCriterion))

## ================= Stage 3: dendrogram + leaf-ordered merge-height heatmap =================
surface_col <- "white"; ink_col <- "#0b0b0b"
K0 <- length(phm$paramsList)
d  <- length(phm$paramsList[[1]]$mean)
cat(sprintf("K0 (pooled components) = %d, n = %d, d = %d, true K = %d\n", K0, n, d, trueK))

vis <- PHM:::constructVisData(phm, K = K0, scaleHeights = "d*")
xlab_order <- as.integer(vis$xlab)
pos_of <- setNames(seq_along(xlab_order), xlab_order)

sorted_heights <- sort(vis$labels$y)
m <- K0 - trueK
cutYK <- mean(c(sorted_heights[m], sorted_heights[m + 1]))
m2 <- K0 - 2
cutY2 <- mean(c(sorted_heights[m2], sorted_heights[m2 + 1]))
cat(sprintf("cutYK (K=%d) = %.4f, cutY2 (K=2) = %.4f\n", trueK, cutYK, cutY2))

base_theme <- theme_minimal(base_size = 11) +
  theme(plot.background  = element_rect(fill = surface_col, color = NA),
        panel.background = element_rect(fill = surface_col, color = NA),
        panel.grid = element_blank())
xlims <- c(0.5, K0 + 0.5)
common_x <- function() scale_x_continuous(limits = xlims, expand = c(0, 0), breaks = NULL)
common_y <- function() scale_y_reverse(limits = rev(xlims), expand = c(0, 0), breaks = NULL)

p_dendro <- ggplot(vis$df, aes(x = x, y = y, xend = xend, yend = yend)) +
  geom_segment(color = "#3a3a38", linewidth = 0.5) +
  geom_hline(yintercept = cutYK, linetype = "dashed", color = "#c0392b", linewidth = 0.55) +
  geom_hline(yintercept = cutY2, linetype = "dashed", color = "#2a78d6", linewidth = 0.55) +
  common_x() +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.10))) +
  labs(x = NULL, y = NULL, title = "PHM results for double ring of cliques") +
  base_theme +
  theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank(),
        plot.title = element_text(face = "bold", size = 15, hjust = 0.5, colour = ink_col, margin = margin(b = 8)))

mergeVals <- phm$mergeValues
mergeComps <- phm$mergeComps
label_map <- as.list(seq_len(K0))
merge_matrix <- matrix(NA_real_, K0, K0)
for (xk in K0:2) {
  mc <- mergeComps[[xk]]
  grid <- expand.grid(label_map[[mc[1]]], label_map[[mc[2]]])
  merge_matrix[grid[, 1], grid[, 2]] <- mergeVals[xk]
  merge_matrix[grid[, 2], grid[, 1]] <- mergeVals[xk]
  label_map[[mc[1]]] <- c(label_map[[mc[1]]], label_map[[mc[2]]])
  label_map[[mc[2]]] <- NULL
}
fillScaleFunc <- function(v) -1 * log1p(1 / v)

heat_long <- expand.grid(i = seq_len(K0), j = seq_len(K0))
heat_long$val <- merge_matrix[cbind(heat_long$i, heat_long$j)]
heat_long$Z <- fillScaleFunc(heat_long$val)
heat_long$Z[heat_long$i == heat_long$j] <- NA
heat_long$posx <- pos_of[as.character(heat_long$i)]
heat_long$posy <- pos_of[as.character(heat_long$j)]

plot_lims <- fillScaleFunc(range(heat_long$val, na.rm = TRUE))
p_heat <- ggplot(heat_long, aes(x = posx, y = posy, fill = Z)) +
  geom_tile() +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red",
                        limits = plot_lims, midpoint = mean(plot_lims),
                        na.value = "grey50", guide = "none") +
  common_x() + common_y() +
  base_theme +
  theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank())

combined <- p_dendro / p_heat + plot_layout(heights = c(3, 6)) &
  theme(plot.background = element_rect(fill = surface_col, color = NA))

out_pdf <- "ring_of_cliques_dendrogram_heatmap_original.pdf"
ggsave(out_pdf, combined, width = 12, height = 13, bg = surface_col, device = grDevices::cairo_pdf)
cat(sprintf("WROTE %s\n", out_pdf))
cat("ALL_DONE\n")
