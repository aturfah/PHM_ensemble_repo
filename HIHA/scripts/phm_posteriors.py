#!/usr/bin/env python3
"""Per-cell cluster posteriors at one cut K of a PHM merge tree.

For a cut with K clusters, the posterior of cluster c for cell x is the sum of
the posteriors of the pooled mixture components that make up c:

    P(c | x) = sum_{j in c} pi_j N(x; mu_j, Sigma_j) / sum_l pi_l N(x; mu_l, Sigma_l)

Because PHM clusters are nested (every cluster at a coarser cut is a union of
clusters at a finer cut), posteriors at any coarser cut K' < K are obtained
exactly by summing columns of the K-cut matrix. The output therefore also
carries `cluster_map`, which says which K'-cluster each K-cluster belongs to.

Inputs (R .rds, read with the `rdata` package):
  --fit   PHMv2 result (HIHA_phm_fit.rds)
  --data  the N x D matrix the fit was run on
Output (R .rds, written with `rdata`), a named list:
  posterior    N x K numeric matrix, column c = cluster c, rows sum to 1
  map_label    integer vector length N, argmax column (1-based)
  cluster_map  K x (K-1) integer matrix; column k gives, for each
               K-cluster (row), its cluster number at the coarser cut k
               (k = 1..K-1; column 1 is all 1)
  component_cluster  integer vector, the K-cluster of each pooled component
  K            the cut used

Requirements: numpy, scipy, rdata (>= 0.11 for writing .rds)

Example:
  python3 phm_posteriors.py --fit ../PHM_out/HIHA_phm_fit.rds \
      --data ../PHM_run/human_immune_health_atlas_30pcs_X.rds --K 35 \
      --out ../PHM_out/HIHA_phm_posteriors_K35.rds
"""

import argparse
import time

import numpy as np

from phm_ari_vs_K import load_fit, memberships, group_by_covariance


def posteriors(X, prob, mean, var, comp_cluster, K, batch=15000):
    from scipy.special import logsumexp
    n, d = X.shape
    n_comp = len(prob)
    groups, covs = group_by_covariance(var)
    pre = []
    for ids, S in zip(groups, covs):
        L = np.linalg.cholesky(S)
        Li = np.linalg.inv(L)
        pre.append((ids, Li, 2 * np.log(np.diag(L)).sum(), mean[ids] @ Li.T))
    logw = np.log(prob)
    M = np.zeros((n_comp, K))
    M[np.arange(n_comp), comp_cluster] = 1
    out = np.empty((n, K))
    t0 = time.time()
    for s in range(0, n, batch):
        x = np.asarray(X[s:s + batch], dtype=np.float64)
        lp = np.empty((len(x), n_comp))
        for ids, Li, logdet, zm in pre:
            z = x @ Li.T
            d2 = (z ** 2).sum(1)[:, None] - 2 * z @ zm.T + (zm ** 2).sum(1)[None, :]
            lp[:, ids] = logw[ids][None, :] - 0.5 * (d2 + logdet + d * np.log(2 * np.pi))
        out[s:s + batch] = np.exp(lp - logsumexp(lp, axis=1)[:, None]) @ M
        if (s // batch) % 20 == 0:
            print(f"  {s:,} / {n:,} cells  ({time.time() - t0:.0f} s)", flush=True)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fit", required=True)
    ap.add_argument("--data", required=True)
    ap.add_argument("--K", type=int, required=True, help="number of clusters at which to cut the merge tree")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    import rdata
    K = a.K
    prob, mean, var, merges = load_fit(a.fit)
    memb = memberships(merges, len(prob), list(range(1, K + 1)))
    comp_cluster = np.empty(len(prob), int)
    for c, t in enumerate(memb[K]):
        comp_cluster[t] = c
    cmap = np.empty((K, K - 1), np.int32)
    for k in range(1, K):
        coarse = np.empty(len(prob), int)
        for c, t in enumerate(memb[k]):
            coarse[t] = c
        for c, t in enumerate(memb[K]):
            v = np.unique(coarse[t])
            assert len(v) == 1, "clusters are not nested"
            cmap[c, k - 1] = v[0] + 1

    X = np.asarray(rdata.read_rds(a.data), dtype=np.float64)
    print(f"computing K = {K} posteriors for {X.shape[0]:,} cells ...", flush=True)
    post = posteriors(X, prob, mean, var, comp_cluster, K)
    del X

    # rdata writes 2-D numpy arrays as R matrices (with dim) but not dimnames,
    # so columns are in cluster order 1..K and cut order 1..K-1.
    obj = {
        "posterior": post,
        "map_label": (post.argmax(1) + 1).astype(np.int32),
        "cluster_map": cmap,
        "component_cluster": (comp_cluster + 1).astype(np.int32),
        "K": np.array([K], dtype=np.int32),
    }
    rdata.write_rds(a.out, obj, compression="gzip")
    print("wrote", a.out)


if __name__ == "__main__":
    main()
