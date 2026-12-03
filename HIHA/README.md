# **PHM-Ensemble Analysis of HIHA Data**




## 1. Download HIHA data


### Source

[Immune Health Atlas — scRNA-seq Data](https://apps.allenimmunology.org/aifi/resources/imm-health-atlas/downloads/scrna/)

### Steps

1. Open the page above in a browser.
2. In the file table, find the row for **`human_immune_health_atlas_full.h5ad`** — listed as "All cells in the Immune Health Atlas," 108 subjects, 1,821,725 cells, ~40 GB.
3. Click its **"Download File"** link.
4. Confirm in your browser whether any login or terms-of-use step appears — none was visible when this page was checked, but that should be verified directly since it wasn't tested end-to-end.

### File details

| Field | Value |
|---|---|
| File name | `human_immune_health_atlas_full.h5ad` |
| Subjects | 108 |
| Cells | 1,821,725 |
| Size | ~40 GB |
| Format | AnnData (`.h5ad`), self-contained — no separate metadata or checksum file |




## 2. Extracting HIHA clustering data


### 2.1 Files

| File | Size | Description |
|---|---|---|
| `human_immune_health_atlas_full.h5ad` | 42.8 GB | Source file. Full AnnData object: 1,821,725 cells x 1,236 genes (processed `X`), plus `raw/X` (33,538-gene raw counts), precomputed neighbor graph (`obsp`), PCA/Harmony/UMAP embeddings (`obsm`), and 31 `obs` metadata columns. Covers 108 subjects across 3 cohorts (BR1, BR2, UP1). |
| `extract_pcs_for_clustering.py` | 4.4 KB | Script that builds the extract below from the source file. |
| `human_immune_health_atlas_30pcs_clustering.h5ad` | 297.5 MB | Extract: cell ID + 3-level annotations + 30 PCs, ready to hand to a clustering algorithm. |



### 2.2 Output file content

Extracted outputfile : `human_immune_health_atlas_30pcs_clustering.h5ad`

`AnnData` object, 1,821,725 cells x 30 variables.

- **`X`** (float32, 1,821,725 x 30): the first 30 components of the source
  file's `obsm['X_pca_harmony']` (Harmony batch-corrected PCA). This matches
  exactly what the source file's own saved Leiden/UMAP clustering used
  (source `uns/neighbors/params`: `use_rep='X_pca_harmony'`, `n_pcs=30`,
  `n_neighbors=50`, `metric='euclidean'`, `random_state=0`). `adata.X` is
  ready to pass directly to a clustering algorithm, or via
  `sc.pp.neighbors(adata, use_rep='X')` in scanpy.
- **`obs` index** (`barcodes`): the cell ID, 32-character barcode string,
  identical to the source file's own obs index.
- **`obs` columns** — three annotation levels, all fully populated (0
  missing across all 1,821,725 cells, verified at extraction time):
  - `AIFI_L1` — 9 categories (coarsest; e.g. T cell, Monocyte, B cell, NK
    cell, DC, Platelet, Erythrocyte, Progenitor cell, ILC)
  - `AIFI_L2` — 29 categories (mid resolution)
  - `AIFI_L3` — 71 categories (finest; matches the atlas paper's reported
    71 immune cell subsets)
- **`uns`** — provenance metadata: source file path, which embedding and
  how many PCs were pulled, and a note on what was dropped (see below).

**A copy of the clustering data file can be downloaded from [here](https://tinyurl.com/4p6w2uw4)**.

### 2.3 Regenerating or changing the extract

```
python3 extract_pcs_for_clustering.py <input.h5ad> <output.h5ad> [n_pcs]
```

`n_pcs` defaults to 30. To pull a different number of Harmony PCs (up to
the 50 stored in the source file), e.g. all 50:

```
python3 extract_pcs_for_clustering.py \
  human_immune_health_atlas_full.h5ad \
  human_immune_health_atlas_50pcs_clustering.h5ad \
  50
```

The script reads the source file selectively via `h5py` (only the cell
index, the three annotation columns, and the requested PC slice) so it
never loads the multi-GB expression matrices into memory, regardless of
`n_pcs`.


### 2.4 Generating PHM-ensemble input

Use `h5ad_to_phm_rds.py` script to convert the extracted h5ad file into the data matrix file required by PHM-ensemble.


```sh
python3 h5ad_to_phm_rds.py human_immune_health_atlas_30pcs_clustering.h5ad  
    human_immune_health_atlas_30pcs_X.rds --n-cols 30
```

The script reads the h5ad's `X`, which in this file is the 1,821,725 × 30 dense matrix of Harmony PCs (PC1 to PC30). 
It writes the matrix as an R `.rds` file.

- **Requirements:** only Python 3 with `h5py` and `numpy`. No R or `anndata` is needed; the script writes R's serialization format directly.
- **Output:** a plain numeric matrix with 1,821,725 rows and 30 columns named PC1 to PC30, with no row names. The cell barcodes are left out to save space. The PHM code doesn't use them, and the row order matches the h5ad.


Alternatively, using the following code in an interactive R session to obtain the same matrix:

```r
library(hdf5r)
f <- H5File$new("human_immune_health_atlas_30pcs_clustering.h5ad", mode = "r")
X <- f[["X"]]$read()
f$close_all()
if (nrow(X) == 30) X <- t(X)          # HDF5 readers in R may return it transposed
colnames(X) <- paste0("PC", 1:30)
stopifnot(dim(X) == c(1821725, 30), all(is.finite(X)))
saveRDS(X, "human_immune_health_atlas_30pcs_X.rds")
```



## 3. Running PHM-ensemble

The following scripts are required for running PHM-ensemble, which are all included in the `PHM` package:

| Script | Repo location |
|---|---|
| `launch.sh` | `/path/to/PHM/inst/ensemble/parallel_run/single_machine/launch.sh` |
| `submit.sh` | `/path/to/PHM/inst/ensemble/parallel_run/slurm_array/submit.sh` |
| `run_replicate.R` | `/path/to/PHM/inst/ensemble/parallel_run/run_replicate.R` |
| `run_combine.R` | `/path/to/PHM/inst/ensemble/parallel_run/run_combine.R` |



### 3.1 Running on a single multicore machine



| Step | Script |
|---|---|
| 1. Edit settings | `config.R` |
| 2. Fit the 50 replicates in parallel, then combine them into the pooled fit | `launch.sh`, which calls `run_replicate.R` (each replicate runs `PHM::fitDensityReplicate()`) and then `run_combine.R` (runs `PHM::combineDensityReplicates()`) 

The key running parameters are saved in `config.R`. Edit the file to ensure the input file path, PHM package path, and key parameters are correctly specified.

Launch the PHM-ensemble procedure with 5 concurrent threads from the command line:

```sh
MAX_CONCURRENT=5  /path/to/PHM/inst/ensemble/parallel_run/single_machine/launch.sh config.R
```


`launch.sh` first checks that the code, data and required R packages are in place. It then runs the replicates as separate background `Rscript` processes, `MAX_CONCURRENT` at a time (by default, one per core). If every replicate succeeds, it runs the combine step. 

Output:
- `PHM_out/HIHA_PHM_results/replicate_001.rds` to `replicate_050.rds`: the replicate density fits.
- `PHM_out/HIHA_phm_fit.rds`: the pooled PHM-ensemble fit.
- `logs/replicate_<i>.log`: one log per replicate.


### 3.2 Running on a Slurm system


| Step | Script |
|---|---|
| 1. Edit settings (the same file as above) | `config.R` |
| 2. Submit a 50-task array job (one replicate per task) and a combine job that starts only after every task succeeds | `submit.sh` |
| 3. Job scripts | `replicate.sbatch`, `combine.sbatch` | 
| 4. Fit one replicate per task, then pool the fits | 

Copy `config.R` and `human_immune_health_atlas_30pcs_X.rds` to the cluster. In `replicate.sbatch` and `combine.sbatch`, replace the commented `# module load R` line with your cluster's R setup.

 Adjust the resource request for your specific system either by editing the two `.sbatch` files, or through Slurm's input environment variables, which take precedence over the files' `#SBATCH` lines and apply to both jobs. 
 
 Then, on a login node with R loaded:

```sh
export SBATCH_TIMELIMIT=24:00:00 SBATCH_MEM_PER_NODE=32G   # optional; or edit the .sbatch files
MAX_CONCURRENT=50 bash /path/to/PHM/inst/ensemble/parallel_run/slurm_array/submit.sh config.R
```

`submit.sh` reads `M` from `config.R`, submits both jobs and exits. `MAX_CONCURRENT` caps how many replicates run at once. Each task computes its own seed from `config.R`, so a failed task can be resubmitted alone and gives the same result.



Output (paths relative to `PHM_run/`, as set in `config.R`):
- `PHM_out/HIHA_PHM_results/replicate_001.rds` to `replicate_050.rds`: the replicate density fits.
- `PHM_out/HIHA_phm_fit.rds`: the pooled PHM-ensemble fit.
- `logs/replicate_<i>.log` and `logs/combine.log`: the job logs.

Use an empty results folder for each new run. The combine step pools every `replicate_<i>.rds` it finds, including any left over from an earlier run.


**For reference, a copy of the merged PHM result file `HIHA_PHM_fit.rds` can be downloaded from [here](https://tinyurl.com/4p6w2uw4)**



## 4. Load result to PHM Explorer

The heatmap and dendrogram generated from the PHM-ensemble fit, `HIHA_phm_fit` can be directly loaded into the PHM Explorer:
```
Rscript /path/to/PHM/PHM_Explorer/r/view_in_explorer.R HIHA_phm_fit.rds
```

To correspond the PHM-ensemble fit to the provided annotations, you need to prepare the data files that PHM Explorer needs for the scatter panel. The script `scripts/make_explorer_scatter_data.R` reads the clustering data from the orignal clustering AnnData (`.h5ad`) file with annotations, takes a random subsample of cells, computes a 2D UMAP of that subsample, and writes two `.rds` files. 

### 4.1 Usage

```
Rscript scripts/make_explorer_scatter_data.R <clustering.h5ad> <fit.rds> <n_sub> \
        [--seed=2026] [--annotation=AIFI_L2] [--out_dir=.]
```

Example for the HIHA data, run from the `HIHA` folder:

```
Rscript scripts/make_explorer_scatter_data.R \
        /human_immune_health_atlas_30pcs_clustering.h5ad \
        HIHA_phm_fit.rds \
        50000 --out_dir=explorer
```

Relative paths are resolved against the current directory, make sure they are specified correctly. 

#### 4.1.1 Requirements

- R packages `hdf5r` (reads the `.h5ad`) and `uwot` (computes the UMAP): `install.packages(c("hdf5r", "uwot"))`.
- The PHM package is not needed for this script.
- Memory: the full data matrix is loaded once. For the HIHA file (1,821,725 cells × 30 PCs) that is about 440 MB, plus the UMAP's working memory for the subsample.

The script checks for the packages, the input files and the output directory before doing any work, and stops with a list of whatever is missing.

### 4.2 Inputs

| Argument | Description |
|---|---|
| `<clustering.h5ad>` | The data the PHM fit was run on, as an AnnData file. `X` must be a dense cells × features matrix (for HIHA, the 30 Harmony PCs). `obs` must have a cell index (the barcodes) and may hold categorical annotation columns such as `AIFI_L1`, `AIFI_L2` and `AIFI_L3`. |
| `<fit.rds>` | The saved `PHMv2()` or PHM-ensemble fit. It is only used to check that `X` has the same number of columns as the fit has dimensions. The script stops if they differ. |
| `<n_sub>` | Number of cells to keep. The script draws a simple random sample without replacement and keeps the cells in their original order. A value equal to or larger than the number of cells keeps every cell. |

### 4.3 Options

| Option | Default | Description |
|---|---|---|
| `--seed=` | `2026` | Random seed for both the subsample and the UMAP. The same seed and `n_sub` give the same cells. |
| `--annotation=` | `AIFI_L1` | The categorical `obs` column shown in the Explorer's annotation panel, which colors each cell by its category. It must be one of the file's categorical columns; the error message lists them. Use `--annotation=none` to leave the panel out. |
| `--out_dir=` | current directory | Folder for the two output files. It must already exist. |

The UMAP settings are set at the top of the script, not on the command line: `n_neighbors = 30`, `min_dist = 0.3`, and one thread fewer than the machine has cores. The UMAP is computed on all columns of the subsample's `X`.

### 4.4 Outputs

Both files are named after the `.h5ad` file and the number of cells kept, for example `human_immune_health_atlas_30pcs_clustering_sub50000_X.rds`.

#### `<name>_sub<n>_X.rds`

A numeric matrix with one row per kept cell and one column per feature (for HIHA, 50,000 × 30). Row names are the cell barcodes. Rows keep the order they have in the `.h5ad`. This is the `X` the Explorer uses to compute each cell's posterior probabilities under the fit.

#### `<name>_sub<n>_xy.rds`

A data frame with the same rows in the same order:

| Column | Content |
|---|---|
| `id` | Cell barcode, identical to `rownames(X)`. `view_in_explorer.R` checks this to confirm the two files line up. |
| `x`, `y` | UMAP coordinates, used to place each cell in the scatter panel. |
| `annotation` | The column chosen with `--annotation` (absent with `--annotation=none`). |
| `full_row` | The cell's 1-based row in the `.h5ad`, so the subsample can be matched back to the full data or to results computed on all cells. |
| `AIFI_L1`, `AIFI_L2`, ... | Every categorical `obs` column, as factors. |

The data frame also carries a `settings` attribute recording the input paths, cell counts, seed, annotation column, UMAP settings and creation time: `attr(readRDS("..._xy.rds"), "settings")`.

### 4.5 Next step

When it finishes, the script prints the command that builds the Explorer page:

```
Rscript /path/to/PHM/PHM_Explorer/r/view_in_explorer.R <fit.rds> --scatter=<name>_sub<n>_X.rds --reference=<name>_sub<n>_xy.rds
```

That command exports the fit with the subsample's posteriors, builds a standalone HTML page next to the fit, and opens it.

![image_example](phm_explorer.png)



## 5. Post-clustering analysis

### 5.1 Per-cell cluster posteriors from a PHM-ensemble fit


`scripts/phm_posteriors.py` computes, for every cell, the posterior probability of each cluster at a chosen cut of the PHM merge tree ($K$ clusters). A cluster's posterior is the sum of the posteriors of the pooled mixture components it contains:


#### 5.1.1 Requirements

- Python 3 with `numpy`, `scipy` and `rdata` (version 0.11 or later, which can write `.rds` files). R is not needed.
- `phm_ari_vs_K.py` in the same folder. `phm_posteriors.py` imports its functions for reading the fit and replaying the merge tree.

#### 5.1.2 Inputs

| Argument | What it is |
|---|---|
| `--fit` | The pooled PHM-ensemble fit (`HIHA_phm_fit.rds`), as written by `run_combine.R` |
| `--data` | The data matrix for clustering (`human_immune_health_atlas_30pcs_X.rds`) |
| `--K` | The number of clusters at which to cut the tree |
| `--out` | Output `.rds` file |

#### 5.1.3 Usage

```sh
python3 scripts/phm_posteriors.py --fit HIHA_phm_fit.rds \
    --data human_immune_health_atlas_30pcs_X.rds --K 60 \
    --out HIHA_phm_posteriors_K60.rds
```

#### 5.1.4 Output

An `.rds` file holding a named list:

| Element | Contents |
|---|---|
| `posterior` | N × K matrix; column c is cluster c, and each row sums to 1 |
| `map_label` | Length-N integer vector: each cell's maximum a posteriori (MAP) cluster, 1 to K |
| `cluster_map` | K × (K − 1) integer matrix. Column k gives, for each of the K clusters, the cluster it belongs to at the coarser cut with k clusters (column 1 is all 1s) |
| `component_cluster` | For each pooled mixture component, the cluster (1 to K) it belongs to |
| `K` | The cut used |


#### 5.1.5 Getting coarser cuts from one file

PHM clusters are nested: every cluster at a coarser cut is a union of clusters at a finer cut. So the posteriors at any K′ < K are exact column sums of the K-cut matrix, and one file covers every coarser cut. In R:

```r
post <- readRDS("HIHA_phm_posteriors_K60.rds")
Kc   <- 20
P20  <- post$posterior %*% outer(post$cluster_map[, Kc], seq_len(Kc), "==")   # N x 20 posteriors
lab20 <- max.col(P20, ties.method = "first")                                  # MAP labels at K = 20
```




### 5.2 Computing ARI against reference annotations



Run `phm_ari_vs_K_from_post.py` to measures= how well the PHM-ensemble clusters match the AIFI cell type labels at each cut of the merge tree. 
It requires per-cell cluster posteriors at the maximum K value to be considered, which should be pre-computed by `phm_posteriors.py`.
The script outputs a table of ARI against K and plots it.

#### 5.2.1 Requirements

Python 3 with `numpy`, `pandas`, `scikit-learn`, `matplotlib`, `rdata` and `h5py`. R is not needed.

```sh
pip install numpy pandas scikit-learn matplotlib rdata h5py
```

#### 5.2.2 Inputs

| Argument | What it is |
|---|---|
| `--post` | Required. Posteriors from `phm_posteriors.py` (`.rds`). For a file split into column parts, such as the K = 60 posteriors, give all parts in order, with part 1 first (it holds `cluster_map` and `K`) |
| `--data` | Required. The original clustering file (`human_immune_health_atlas_30pcs_clustering.h5ad`). Its `obs` holds the `AIFI_L1`, `AIFI_L2` and `AIFI_L3` labels, in the same cell order as the posteriors |
| `--level` | Optional. Reference annotation to be compared: `AIFI_L1` (default), `AIFI_L2` or `AIFI_L3` |
| `--kmin` | Optional. Smallest K to evaluate (default 2) |
| `--kmax` | Optional. Largest K to evaluate (default: the K stored in the posterior file) |

#### 5.2.3 Usage

Run from the folder where you want the outputs, for example `HIHA/PHM_analysis/post_analysis/`. Using the K = 60 posteriors, this evaluates K = 2 to 60 against AIFI_L2:

```sh
python3 scripts/phm_ari_vs_K_from_post.py \
    --post HIHA_phm_posteriors_K60.rds  \
    --data human_immune_health_atlas_30pcs_clustering.h5ad --level AIFI_L2
```

The script prints the number of cells and cell types it read, the ARI at each K, and the best K. 


#### 5.2.4 Outputs

Written to the current directory, with `<L>` = `L1`, `L2` or `L3`:

| File | Contents |
|---|---|
| `phm_ari_<L>_by_K.csv` | One row per K: `K`, `nonempty_clusters` (clusters with at least one cell), `ARI`, `n_cells` |
| `phm_ari_<L>_by_K.pdf` | ARI against K: vector PDF |

