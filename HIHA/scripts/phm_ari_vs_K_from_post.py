#!/usr/bin/env python3
"""ARI between PHM hierarchy cuts and AIFI labels, from precomputed posteriors.

A simplified version of phm_ari_vs_K.py. It does not touch the PHM fit: it
starts from the per-cell cluster posteriors at one cut Kmax, saved by
phm_posteriors.py. Because PHM clusters are nested, the posteriors at any
K <= Kmax are column sums of the Kmax posteriors (using the file's
`cluster_map`). Each cell is assigned to its highest-posterior cluster at
each K, and the adjusted Rand index (ARI) against the chosen AIFI level is
computed and plotted against K.

Inputs:
  --post   posteriors from phm_posteriors.py (.rds). A file split into column
           parts (the K = 60 posteriors) is given as all parts, in order:
           part 1 first, since it holds `cluster_map`.
  --data   the original clustering .h5ad; its obs holds AIFI_L1, AIFI_L2 and
           AIFI_L3, row-aligned with the posteriors
  --level  AIFI_L1 (default), AIFI_L2 or AIFI_L3
  --kmin, --kmax   range of K (default: 2 to the K of the posteriors)

Outputs, in the current directory, with <L> = L1, L2 or L3:
  phm_ari_<L>_by_K.csv   K, non-empty clusters, ARI, cells
  phm_ari_<L>_by_K.pdf   ARI vs K (vector, Helvetica, no title)

Requirements: numpy, pandas, scikit-learn, matplotlib, rdata, h5py
  pip install numpy pandas scikit-learn matplotlib rdata h5py

Example (run from HIHA/PHM_analysis/post_analysis/):
  python3 phm_ari_vs_K_from_post.py \\
      --post ../PHM_out/HIHA_phm_posteriors_K60_part1.rds ../PHM_out/HIHA_phm_posteriors_K60_part2.rds \\
      --data ../../human_immune_health_atlas_30pcs_clustering.h5ad --level AIFI_L2
"""

import argparse

import numpy as np


def read_posteriors(files):
    """Posterior matrix (N x Kmax, float32), cluster_map and Kmax."""
    import rdata
    parts, cmap, kmax = [], None, None
    for i, f in enumerate(files):
        print("reading posteriors:", f, flush=True)
        obj = rdata.read_rds(f)
        if ("cluster_map" in obj) != (i == 0):
            raise SystemExit("the first --post file (and only the first) must hold cluster_map: "
                             "give a phm_posteriors.py output, or all parts with part 1 first")
        parts.append(np.asarray(obj["posterior"], dtype=np.float32))
        if i == 0:
            cmap = np.asarray(obj["cluster_map"], dtype=int)
            kmax = int(np.asarray(obj["K"]).ravel()[0])
        del obj
    P = np.hstack(parts) if len(parts) > 1 else parts[0]
    if P.shape[1] != kmax:
        raise SystemExit(f"the posteriors have {P.shape[1]} columns but K = {kmax}; give all parts, in order")
    return P, cmap, kmax


def read_labels(path, level):
    """Cell labels for one obs column of an .h5ad (categorical or plain strings)."""
    import h5py

    def text(v):
        return v.decode() if isinstance(v, bytes) else str(v)

    with h5py.File(path, "r") as f:
        obs = f["obs"]
        if level not in obs:
            cols = [k for k in obs.keys() if k not in ("_index", "__categories")]
            raise SystemExit(f"{level} not found in the obs of {path} (columns: {', '.join(cols)})")
        g = obs[level]
        if isinstance(g, h5py.Group):                                   # anndata >= 0.8 categorical
            cats, codes = np.array([text(c) for c in g["categories"][:]], dtype=object), g["codes"][:]
        elif "__categories" in obs and level in obs["__categories"]:    # older anndata categorical
            cats, codes = np.array([text(c) for c in obs["__categories"][level][:]], dtype=object), g[:]
        else:                                                           # plain strings
            return np.array([text(c) for c in g[:]], dtype=object)
    if (codes < 0).any():
        raise SystemExit(f"{(codes < 0).sum()} cells have no {level} label")
    return cats[codes]


def map_labels(P, cmap, kmax, K):
    """MAP cluster (0-based) of every cell at cut K, from the Kmax posteriors."""
    to = np.arange(kmax) if K == kmax else cmap[:, K - 1] - 1   # K-cluster of each Kmax-cluster
    M = np.zeros((kmax, K), np.float32)
    M[np.arange(kmax), to] = 1
    return (P @ M).argmax(1)


def plot(df, pdf_path):
    """ARI vs K as a vector PDF: white background, Helvetica (PDF core font), no title."""
    import logging
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    ink, muted, grid, blue = "#222222", "#6b6b6b", "#e6e6e3", "#2a78d6"
    plt.rcParams.update({"pdf.use14corefonts": True, "font.family": "sans-serif",
                         "font.sans-serif": ["Helvetica"], "axes.unicode_minus": False})
    logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)

    fig, ax = plt.subplots(figsize=(9, 4.8))
    ax.plot(df.K, df.ARI, color=blue, lw=2, zorder=3, solid_joinstyle="round")
    ax.plot(df.K, df.ARI, "o", ms=6, color=blue, mec="white", mew=1.5, zorder=4)
    ax.set_xlim(df.K.min() - 0.5, df.K.max() + 0.5)
    ax.set_ylim(0, 1.05)
    ax.set_xticks(range(int(df.K.min()), int(df.K.max()) + 1), minor=True)
    ax.set_xticks(sorted({int(df.K.min())} | {k for k in range(0, int(df.K.max()) + 1, 5) if k >= df.K.min()}))
    ax.set_xlabel("Number of PHM clusters (K)", color=ink, fontsize=11)
    ax.set_ylabel("Adjusted Rand index", color=ink, fontsize=11)
    ax.grid(axis="y", color=grid, lw=0.8, zorder=0)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#bdbdb8")
    ax.tick_params(colors=muted, which="both")
    fig.tight_layout()

    fig.savefig(pdf_path, facecolor="white")
    print("wrote", pdf_path)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--post", nargs="+", required=True,
                    help="posteriors from phm_posteriors.py (all parts, in order)")
    ap.add_argument("--data", required=True, help="original clustering .h5ad holding the AIFI labels")
    ap.add_argument("--level", default="AIFI_L1", choices=["AIFI_L1", "AIFI_L2", "AIFI_L3"])
    ap.add_argument("--kmin", type=int, default=2)
    ap.add_argument("--kmax", type=int, default=None, help="default: the K of the posteriors")
    a = ap.parse_args()

    import pandas as pd
    from sklearn.metrics import adjusted_rand_score

    print(f"reading {a.level} labels from {a.data} ...", flush=True)
    y = read_labels(a.data, a.level)
    print(f"  {len(y):,} cells, {len(np.unique(y))} {a.level} types", flush=True)

    P, cmap, kpost = read_posteriors(a.post)
    if P.shape[0] != len(y):
        raise SystemExit(f"row mismatch: the posteriors have {P.shape[0]:,} rows, the h5ad {len(y):,} cells")
    kmax = a.kmax if a.kmax is not None else kpost
    if not 1 <= a.kmin <= kmax <= kpost:
        raise SystemExit(f"need 1 <= kmin <= kmax <= {kpost} (the K of the posteriors); got {a.kmin} to {kmax}")

    rows = []
    for K in range(a.kmin, kmax + 1):
        lab = map_labels(P, cmap, kpost, K)
        rows.append(dict(K=K, nonempty_clusters=len(np.unique(lab)),
                         ARI=adjusted_rand_score(y, lab), n_cells=len(y)))
        print(f"  K = {K:2d}: ARI {rows[-1]['ARI']:.4f}", flush=True)
    df = pd.DataFrame(rows)

    tag = a.level.replace("AIFI_", "")
    csv_path = f"phm_ari_{tag}_by_K.csv"
    df.to_csv(csv_path, index=False)
    print("wrote", csv_path)
    plot(df, f"phm_ari_{tag}_by_K.pdf")
    best = df.loc[df.ARI.idxmax()]
    print(f"best: K = {int(best.K)}, ARI {best.ARI:.3f}")


if __name__ == "__main__":
    main()
