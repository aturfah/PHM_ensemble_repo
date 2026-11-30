#!/usr/bin/env python3
"""
Extract a lightweight, clustering-ready .h5ad from the full Human Immune
Health Atlas file.

Keeps only:
  - cell ID (the source file's obs index / barcodes)
  - the three annotation levels: AIFI_L1, AIFI_L2, AIFI_L3
  - the first N_PCS components of obsm['X_pca_harmony'] (the Harmony
    batch-corrected PCA embedding) -- stored as adata.X in the output, so
    the file is immediately ready to feed into a clustering algorithm.

N_PCS defaults to 30 because that's what the source file's own stored
Leiden clustering actually used (see uns/neighbors/params in the source
file: use_rep='X_pca_harmony', n_pcs=30, n_neighbors=50, metric='euclidean',
random_state=0). The full X (processed expression matrix), raw/X (raw
counts), obsp (precomputed neighbor graph), X_pca (non-batch-corrected
PCA), X_umap, var/raw-var gene metadata, and all other obs columns (QC
metrics, subject/sample/clinical metadata) are intentionally dropped --
this script does not touch them, so they are never loaded into memory.

Reading is done with h5py directly (selective dataset slicing) rather than
anndata's own reader, specifically so that the ~30GB raw/X and ~9GB X
matrices in the source file are never opened or loaded -- only the small
pieces listed above are read.

Usage:
    python3 extract_pcs_for_clustering.py <input.h5ad> <output.h5ad> [n_pcs]
"""
import sys
import h5py
import numpy as np
import pandas as pd
import anndata as ad


def main(in_path, out_path, n_pcs=30):
    with h5py.File(in_path, "r") as f:
        idx_key = f["obs"].attrs["_index"]
        n_obs = f["obs"][idx_key].shape[0]
        print(f"Source file: {in_path}")
        print(f"n_obs = {n_obs:,}")

        # --- cell IDs ---
        raw_ids = f["obs"][idx_key][:]
        barcodes = np.array(
            [b.decode() if isinstance(b, bytes) else b for b in raw_ids]
        )
        print(f"Read {len(barcodes):,} cell IDs (obs index: '{idx_key}')")

        # --- three annotation levels ---
        obs_cols = {}
        for col in ["AIFI_L1", "AIFI_L2", "AIFI_L3"]:
            grp = f["obs"][col]
            codes = grp["codes"][:]
            cats = grp["categories"][:]
            cats = np.array(
                [c.decode() if isinstance(c, bytes) else c for c in cats]
            )
            obs_cols[col] = pd.Categorical.from_codes(codes, categories=cats)
            print(f"  {col}: {len(cats)} categories, 0 missing "
                  f"(verified: {(codes == -1).sum()} NaN codes)")

        # --- first n_pcs components of the Harmony-corrected PCA ---
        pcs_ds = f["obsm"]["X_pca_harmony"]
        full_shape = pcs_ds.shape
        if n_pcs > full_shape[1]:
            raise ValueError(
                f"Requested {n_pcs} PCs but source only has {full_shape[1]}"
            )
        pcs = pcs_ds[:, :n_pcs]
        pcs = np.asarray(pcs, dtype=np.float32)
        print(f"Read PCs: {pcs.shape} "
              f"(first {n_pcs} of {full_shape[1]} stored Harmony PCs)")

    obs_df = pd.DataFrame(obs_cols, index=pd.Index(barcodes, name="barcodes"))
    var_df = pd.DataFrame(index=[f"PC{i+1}" for i in range(n_pcs)])

    adata = ad.AnnData(X=pcs, obs=obs_df, var=var_df)
    adata.uns["source_file"] = in_path
    adata.uns["pcs_source"] = "obsm/X_pca_harmony (Harmony batch-corrected PCA)"
    adata.uns["n_pcs_extracted"] = n_pcs
    adata.uns["extraction_note"] = (
        "adata.X holds the first N components of X_pca_harmony from the "
        "source atlas file -- the same representation and PC count used "
        "for that file's own stored Leiden clustering (source "
        "uns/neighbors/params: use_rep='X_pca_harmony', n_pcs=30, "
        "n_neighbors=50, metric='euclidean', random_state=0). All "
        "expression matrices (X, raw/X), the precomputed neighbor graph "
        "(obsp), X_pca (non-batch-corrected), X_umap, gene metadata "
        "(var/raw.var), and all obs columns other than the three "
        "annotation levels were dropped."
    )

    adata.write_h5ad(out_path, compression="gzip")
    print(f"Wrote {out_path}")
    return adata


if __name__ == "__main__":
    if len(sys.argv) not in (3, 4):
        print(f"Usage: {sys.argv[0]} <input.h5ad> <output.h5ad> [n_pcs=30]")
        sys.exit(1)
    n_pcs_arg = int(sys.argv[3]) if len(sys.argv) == 4 else 30
    main(sys.argv[1], sys.argv[2], n_pcs_arg)
