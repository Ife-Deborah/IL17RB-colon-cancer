# -*- coding: utf-8 -*-
"""
Prepare the processed AnnData object used for single-cell visualization.

Inputs
------
- GSE178341_crc10x_full_c295v4_submit.h5
- GSE178341_crc10x_full_c295v4_submit_metatables.csv[.gz]
- GSE178341_crc10x_full_c295v4_submit_cluster.csv[.gz]
  or crc10x_full_c295v4_submit_cluster.csv[.gz]

Output
------
figs_sc/adata_processed2.h5ad
"""

from __future__ import annotations

import re
from pathlib import Path

import pandas as pd
import scanpy as sc

BASE = Path.cwd()
H5_PATH = BASE / "GSE178341_crc10x_full_c295v4_submit.h5"
META_OPTIONS = [
    BASE / "GSE178341_crc10x_full_c295v4_submit_metatables.csv.gz",
    BASE / "GSE178341_crc10x_full_c295v4_submit_metatables.csv",
]
CLUSTER_OPTIONS = [
    BASE / "GSE178341_crc10x_full_c295v4_submit_cluster.csv.gz",
    BASE / "GSE178341_crc10x_full_c295v4_submit_cluster.csv",
    BASE / "crc10x_full_c295v4_submit_cluster.csv.gz",
    BASE / "crc10x_full_c295v4_submit_cluster.csv",
]
OUTDIR = BASE / "figs_sc"
OUTDIR.mkdir(parents=True, exist_ok=True)


def choose_existing(options: list[Path], label: str) -> Path:
    found = [p for p in options if p.exists()]
    if not found:
        raise FileNotFoundError(
            f"Missing {label}. Expected one of: " + ", ".join(p.name for p in options)
        )
    return found[0]


def read_csv_robust(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep=None, engine="python", dtype=str, compression="infer")
    df.columns = df.columns.str.replace(r"^\ufeff", "", regex=True).str.strip()
    return df


def find_col(columns, *patterns):
    for pattern in patterns:
        regex = re.compile(pattern, flags=re.I)
        for col in columns:
            if regex.search(str(col)):
                return col
    return None


def main() -> int:
    meta_path = choose_existing(META_OPTIONS, "metadata table")
    cluster_path = choose_existing(CLUSTER_OPTIONS, "cluster table")

    sc.settings.autoshow = False
    sc.settings.figdir = str(OUTDIR)

    print("[1/4] Reading count matrix...")
    adata = sc.read_10x_h5(H5_PATH)
    adata.var_names_make_unique(join="__")
    print(f"Loaded matrix: cells={adata.n_obs:,}, genes={adata.n_vars:,}")

    print("[2/4] Reading metadata and cluster annotations...")
    meta = read_csv_robust(meta_path)
    clu = read_csv_robust(cluster_path)

    meta_id_col = find_col(meta.columns, r"^cellid$", r"^cell_id$", r"^barcode")
    clu_id_col = find_col(clu.columns, r"^sampleid$", r"^cellid$", r"^cell_id$", r"^barcode")
    if meta_id_col is None:
        raise KeyError("Could not identify the metadata barcode column.")
    if clu_id_col is None:
        raise KeyError("Could not identify the cluster barcode column.")

    meta = meta.set_index(meta_id_col)
    clu = clu.set_index(clu_id_col)

    if set(adata.obs_names) != set(meta.index) or set(adata.obs_names) != set(clu.index):
        raise ValueError("The H5 matrix, metadata table, and cluster table do not contain the same barcode set.")

    meta = meta.reindex(adata.obs_names)
    clu = clu.reindex(adata.obs_names)

    group_col = find_col(meta.columns, r"^histologic.*typesimple$", r"^histologic.*type$", r"^group")
    celltype_col = find_col(clu.columns, r"^cltoplevel$", r"cl.*top.*level")
    cluster_col = (
        find_col(clu.columns, r"295.*subshort", r"subshort")
        or find_col(clu.columns, r"295.*subfull", r"subfull")
    )

    if group_col is not None:
        adata.obs["group_id"] = meta[group_col].astype("category")
    if celltype_col is not None:
        adata.obs["cell_type"] = clu[celltype_col].astype("category")
    if cluster_col is not None:
        adata.obs["cluster_id"] = clu[cluster_col].astype("category")

    print("[3/4] Preprocessing and UMAP...")
    sc.pp.filter_cells(adata, min_genes=200)
    sc.pp.filter_genes(adata, min_cells=3)
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    try:
        sc.pp.highly_variable_genes(adata, n_top_genes=2000, subset=True, flavor="seurat")
    except Exception as exc:
        print(f"[note] highly_variable_genes(flavor='seurat') failed ({exc}); using cell_ranger instead.")
        sc.pp.highly_variable_genes(adata, n_top_genes=2000, subset=True, flavor="cell_ranger")
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, n_comps=30, svd_solver="arpack")
    sc.pp.neighbors(adata, n_neighbors=15, n_pcs=30)
    sc.tl.umap(adata)

    print("[4/4] Saving processed AnnData...")
    out_path = OUTDIR / "adata_processed2.h5ad"
    adata.write(out_path, compression="gzip")
    print(f"Saved: {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
