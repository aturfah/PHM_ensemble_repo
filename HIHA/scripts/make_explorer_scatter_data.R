#!/usr/bin/env Rscript
## make_explorer_scatter_data.R -- prepares the two data files PHM Explorer's
## view_in_explorer.R takes next to a PHM fit: a subsample of the clustering
## data (X) and its 2D scatter data (xy: UMAP coordinates + annotation).
##
## Usage:
##   Rscript make_explorer_scatter_data.R <clustering.h5ad> <fit.rds> <n_sub>
##           [--seed=2026] [--annotation=AIFI_L2] [--out_dir=.]
##
##   <clustering.h5ad>  the data the fit was run on: an AnnData file whose X
##                      is cells x features (here 1,821,725 x 30 Harmony PCs)
##                      and whose obs holds categorical annotation columns
##   <fit.rds>          the PHMv2() / PHM-ensemble fit; used here only to check
##                      that X has the fit's dimensionality
##   <n_sub>            number of cells to keep (simple random sample without
##                      replacement; >= the cell count keeps every cell)
##   --seed=            random seed for the subsample and the UMAP (default 2026)
##   --annotation=      obs column shown in the Explorer's category panel
##                      (default AIFI_L2; use --annotation=none for no panel)
##   --out_dir=         where to write the outputs (default: current directory)
##
## Outputs, named after the h5ad (e.g. <base>_sub750000_X.rds):
##   <base>_sub<n>_X.rds   numeric matrix, n_sub x features, rownames = cell
##                         barcodes, rows in the h5ad's original order
##   <base>_sub<n>_xy.rds  data frame, same rows in the same order:
##                           id          cell barcode (= rownames of X)
##                           x, y        UMAP of the subsample's X
##                           annotation  the --annotation column (if any)
##                           full_row    1-based row in the h5ad
##                           <every categorical obs column> (e.g. AIFI_L1..L3)
##
## Then:
##   Rscript PHM_Explorer/r/view_in_explorer.R <fit.rds> \
##           --scatter=<base>_sub<n>_X.rds --reference=<base>_sub<n>_xy.rds
##
## Needs R packages hdf5r and uwot (install.packages(c("hdf5r", "uwot"))).

## ---------------- UMAP settings ----------------
UMAP_N_NEIGHBORS <- 30
UMAP_MIN_DIST    <- 0.3
UMAP_THREADS     <- max(1, parallel::detectCores() - 1)

usage <- paste("usage: Rscript make_explorer_scatter_data.R <clustering.h5ad> <fit.rds> <n_sub>",
               "[--seed=2026] [--annotation=AIFI_L2] [--out_dir=.]")

## ---------------- arguments ----------------
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit) > 1) stop(sprintf("--%s given more than once\n%s", name, usage))
  if (length(hit) == 1) sub(paste0("^--", name, "="), "", hit) else default
}
seed      <- suppressWarnings(as.integer(opt("seed", "2026")))
annotCol  <- opt("annotation", "AIFI_L2")
outDir    <- opt("out_dir", ".")
posArgs   <- args[!grepl("^--", args)]
unknown   <- args[grepl("^--", args) & !grepl("^--(seed|annotation|out_dir)=", args)]
if (length(posArgs) != 3 || length(unknown) || is.na(seed)) stop(usage)
h5adPath <- posArgs[1]
fitPath  <- posArgs[2]
nSub     <- suppressWarnings(as.numeric(posArgs[3]))
if (is.na(nSub) || nSub < 2 || nSub != round(nSub)) stop("<n_sub> must be a whole number >= 2\n", usage)

problems <- character(0)
for (p in c("hdf5r", "uwot")) {
  if (!requireNamespace(p, quietly = TRUE)) problems <- c(problems, sprintf("R package '%s' is not installed", p))
}
for (f in c(h5adPath, fitPath)) if (!file.exists(f)) problems <- c(problems, sprintf("input not found: %s", f))
if (!dir.exists(outDir)) problems <- c(problems, sprintf("output directory not found: %s", outDir))
if (length(problems)) stop(paste(c("cannot run:", problems), collapse = "\n  "))

stamp <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), sprintf(...), "\n", sep = "")
t0 <- Sys.time()

## ---------------- read the h5ad ----------------
stamp("reading %s", basename(h5adPath))
h5 <- hdf5r::H5File$new(h5adPath, mode = "r")
obsIndex <- hdf5r::h5attr(h5[["obs"]], "_index")
barcodes <- as.character(h5[[paste0("obs/", obsIndex)]]$read())
nAll <- length(barcodes)
## X is stored as cells x features; depending on the reader R may see it
## transposed (HDF5 is row-major, R column-major), so orient it by cell count.
X <- h5[["X"]]$read()
if (nrow(X) != nAll) X <- t(X)
if (nrow(X) != nAll) stop("X in the h5ad does not have one row per cell")
storage.mode(X) <- "double"
## every categorical obs column (encoding-type "categorical": categories + codes)
obsCols <- hdf5r::h5attr(h5[["obs"]], "column-order")
annot <- list()
for (col in obsCols) {
  node <- h5[[paste0("obs/", col)]]
  isCat <- tryCatch(identical(as.character(hdf5r::h5attr(node, "encoding-type")), "categorical"),
                    error = function(e) FALSE)
  if (!isCat) next
  cats  <- as.character(h5[[paste0("obs/", col, "/categories")]]$read())
  codes <- as.integer(h5[[paste0("obs/", col, "/codes")]]$read())
  annot[[col]] <- factor(cats[codes + 1L], levels = cats)      # 0-based codes, -1 = NA
}
h5$close_all()
stamp("  %d cells x %d features; categorical obs columns: %s", nAll, ncol(X),
      if (length(annot)) paste(names(annot), collapse = ", ") else "none")
if (!identical(annotCol, "none") && !annotCol %in% names(annot)) {
  stop(sprintf("--annotation=%s is not a categorical obs column (found: %s; or use --annotation=none)",
               annotCol, paste(names(annot), collapse = ", ")))
}

## ---------------- check against the fit ----------------
stamp("reading %s", basename(fitPath))
fit <- readRDS(fitPath)
if (is.null(fit$paramsList)) stop("the fit has no paramsList -- is it a PHMv2() result?")
d <- length(fit$paramsList[[1]]$mean)
if (d != ncol(X)) stop(sprintf("the fit has %d dimensions but X has %d columns", d, ncol(X)))
stamp("  %d components, %d dimensions -- matches X", length(fit$paramsList), d)
rm(fit); invisible(gc())

## ---------------- subsample ----------------
set.seed(seed)
if (nSub >= nAll) {
  keep <- seq_len(nAll)
  stamp("n_sub = %d >= %d cells: keeping every cell", nSub, nAll)
} else {
  keep <- sort(sample.int(nAll, nSub))
  stamp("subsampled %d of %d cells (seed %d), kept in the original order", length(keep), nAll, seed)
}
X <- X[keep, , drop = FALSE]
rownames(X) <- barcodes[keep]
if (anyDuplicated(rownames(X))) stop("cell barcodes are not unique -- they can't serve as ids")

## ---------------- UMAP ----------------
stamp("computing UMAP on %d cells (n_neighbors = %d, min_dist = %g, %d threads)",
      nrow(X), UMAP_N_NEIGHBORS, UMAP_MIN_DIST, UMAP_THREADS)
set.seed(seed)
emb <- uwot::umap(X, n_neighbors = UMAP_N_NEIGHBORS, min_dist = UMAP_MIN_DIST,
                  n_threads = UMAP_THREADS, verbose = TRUE)
stamp("  UMAP done")

## ---------------- assemble and save ----------------
xy <- data.frame(id = rownames(X), x = emb[, 1], y = emb[, 2], stringsAsFactors = FALSE)
if (!identical(annotCol, "none")) xy$annotation <- annot[[annotCol]][keep]
xy$full_row <- keep
for (col in names(annot)) xy[[col]] <- annot[[col]][keep]
attr(xy, "settings") <- list(
  h5ad = normalizePath(h5adPath), fit = normalizePath(fitPath), n_cells_h5ad = nAll,
  n_sub = length(keep), seed = seed, annotation = annotCol,
  umap = list(n_neighbors = UMAP_N_NEIGHBORS, min_dist = UMAP_MIN_DIST, input = "X (all columns)"),
  created = format(Sys.time(), "%Y-%m-%d %H:%M:%S")
)

base <- sub("\\.h5ad$", "", basename(h5adPath))
xPath  <- file.path(outDir, sprintf("%s_sub%d_X.rds", base, length(keep)))
xyPath <- file.path(outDir, sprintf("%s_sub%d_xy.rds", base, length(keep)))
saveRDS(X, xPath)
saveRDS(xy, xyPath)
stamp("wrote %s (%d x %d matrix)", xPath, nrow(X), ncol(X))
stamp("wrote %s (%d rows: %s)", xyPath, nrow(xy), paste(names(xy), collapse = ", "))
stamp("done in %.1f min. Next:", as.numeric(difftime(Sys.time(), t0, units = "mins")))
cat(sprintf("  Rscript PHM_Explorer/r/view_in_explorer.R %s --scatter=%s --reference=%s\n", fitPath, xPath, xyPath))
