#!/usr/bin/env python3
"""
h5ad_to_phm_rds.py -- turn the dense matrix in an .h5ad file's `X` into the
input .rds that the PHM ensemble code expects (see data_format.md): a plain
numeric N x D matrix, one row per cell, one column per variable.

    python3 h5ad_to_phm_rds.py <in.h5ad> <out.rds> [--n-cols 30]

Needs only h5py and numpy (no R, no anndata). The .rds is written directly in
R's own serialization format (version 2, gzip-compressed), one column at a
time, so a file with millions of rows never has to be held in memory twice.
Columns are named from the h5ad's var index (here PC1..PC30). Row names are
left off on purpose: 1.8M barcode strings would add well over 100 MB that every
replicate then has to load, and the PHM code ignores them anyway.

Checks before writing: X must be a dense 2D dataset with at least --n-cols
columns, and every value in the columns used must be finite.
"""
import argparse, gzip, struct, sys
import h5py
import numpy as np

SYMSXP, LISTSXP, INTSXP, REALSXP, STRSXP, CHARSXP, VECSXP, NILVALUE = 1, 2, 13, 14, 16, 9, 19, 254
HAS_ATTR, HAS_TAG = 1 << 9, 1 << 10
ASCII_CHARSXP = CHARSXP | (64 << 12)          # CHARSXP flagged as ASCII


def i4(v): return struct.pack(">i", v)


def charsxp(s):
    b = s.encode("ascii")
    return i4(ASCII_CHARSXP) + i4(len(b)) + b


def symbol(name):
    return i4(SYMSXP) + charsxp(name)


def write_rds_matrix(path, n_rows, colnames, column_iter):
    """Write an n_rows x len(colnames) double matrix; column_iter yields each
    column (length n_rows) in order. Column-major, which is R's own layout."""
    d = len(colnames)
    with gzip.open(path, "wb", compresslevel=3) as out:
        out.write(b"X\n")
        out.write(i4(2) + i4(0x00040000) + i4(0x00020300))        # format v2, written by R 4.0.0, readable by >= 2.3.0
        out.write(i4(REALSXP | HAS_ATTR) + i4(n_rows * d))
        written = 0
        for col in column_iter:
            col = np.asarray(col, dtype=">f8")
            if col.shape != (n_rows,):
                raise ValueError(f"column has shape {col.shape}, expected ({n_rows},)")
            out.write(col.tobytes())
            written += 1
        if written != d:
            raise ValueError(f"got {written} columns, expected {d}")
        # attributes: dim = c(n_rows, d); dimnames = list(NULL, colnames)
        out.write(i4(LISTSXP | HAS_TAG) + symbol("dim") + i4(INTSXP) + i4(2) + i4(n_rows) + i4(d))
        out.write(i4(LISTSXP | HAS_TAG) + symbol("dimnames"))
        out.write(i4(VECSXP) + i4(2) + i4(NILVALUE))
        out.write(i4(STRSXP) + i4(d) + b"".join(charsxp(c) for c in colnames))
        out.write(i4(NILVALUE))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("h5ad"); ap.add_argument("out_rds")
    ap.add_argument("--n-cols", type=int, default=None, help="use the first N columns of X (default: all)")
    a = ap.parse_args()

    with h5py.File(a.h5ad, "r") as f:
        X = f["X"]
        if not isinstance(X, h5py.Dataset) or X.ndim != 2:
            sys.exit("X is not a dense 2D matrix (sparse X is not handled by this script)")
        n, total = X.shape
        d = a.n_cols or total
        if d > total:
            sys.exit(f"asked for {d} columns but X has only {total}")
        names = [v.decode() if isinstance(v, bytes) else str(v) for v in f["var/_index"][:d]] \
            if "var" in f and "_index" in f["var"] else [f"V{j+1}" for j in range(d)]
        names = [s if s.isascii() else f"V{j+1}" for j, s in enumerate(names)]
        print(f"X is {n} x {total}; writing the first {d} columns ({names[0]}..{names[-1]})", flush=True)

        # pass 1: finiteness check over exactly the columns that will be written
        for j in range(d):
            if not np.isfinite(X[:, j]).all():
                sys.exit(f"column {names[j]} has NaN/Inf values; PHM needs finite numbers only")
        print("all values finite", flush=True)

        write_rds_matrix(a.out_rds, n, names, (X[:, j].astype(np.float64) for j in range(d)))
    print(f"wrote {a.out_rds}: {n} x {d} numeric matrix", flush=True)


if __name__ == "__main__":
    main()
