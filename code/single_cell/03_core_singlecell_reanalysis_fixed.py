# -*- coding: utf-8 -*-
"""
03_core_singlecell_reanalysis.py

Donor-aware single-cell reanalysis for GSE178341.

This script:
1. Reads the complete 10x H5 count matrix in chunks (does not load all 764M
   non-zero entries into memory at once).
2. Aligns the GEO metadata and published cell annotations.
3. Preserves the patient as the biological replicate.
4. Conservatively excludes rectosigmoid/rectal-labelled cases from the
   colon-only primary analysis, while retaining a complete accounting file.
5. Creates epithelial pseudobulk raw-count matrices at patient/tissue level.
6. Collapses duplicated feature rows by gene symbol before pseudobulk output.
7. Creates donor-aware IL17RB summaries across major cell types.
8. Tests paired tumor-normal epithelial expression.
9. Tests IL17RB localization in the independently annotated cE10 (Tuft) cluster.
10. Creates predefined epithelial-state module scores at patient level.
11. Produces tables, figures, QC summaries, and a machine-readable run manifest.


Run from Anaconda Prompt in the folder containing:
  GSE178341_crc10x_full_c295v4_submit.h5
  GSE178341_crc10x_full_c295v4_submit_cluster.csv.gz
  GSE178341_crc10x_full_c295v4_submit_metatables.csv.gz

Environment:
  conda activate il17rb_sc
  python -m pip install scipy statsmodels matplotlib
  python 03_core_singlecell_reanalysis.py

Expected RAM:
  The script is chunked and should normally require much less RAM than loading
  the complete AnnData object. Disk space is needed for compressed pseudobulk
  count matrices and QC tables.
"""

from __future__ import annotations

import gzip
import json
import math
import platform
import re
import sys
import time
from pathlib import Path
from typing import Iterable

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy
from scipy import sparse
from scipy.stats import mannwhitneyu, wilcoxon
import statsmodels
from statsmodels.stats.multitest import multipletests


# ---------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------
BASE = Path.cwd()

H5_PATH = BASE / "GSE178341_crc10x_full_c295v4_submit.h5"
META_OPTIONS = [
    BASE / "GSE178341_crc10x_full_c295v4_submit_metatables.csv.gz",
    BASE / "GSE178341_crc10x_full_c295v4_submit_metatables.csv",
]
CLUSTER_OPTIONS = [
    BASE / "GSE178341_crc10x_full_c295v4_submit_cluster.csv.gz",
    BASE / "GSE178341_crc10x_full_c295v4_submit_cluster.csv",
]

OUTDIR = BASE / "results_sc_revision"
TABLEDIR = OUTDIR / "tables"
FIGDIR = OUTDIR / "figures"
LOGDIR = OUTDIR / "logs"

CHUNK_CELLS = 2500
RANDOM_SEED = 20260801
MIN_CELLS_GROUP = 20
MIN_CELLS_PAIRED_EPITHELIAL = 50
PRIMARY_COLON_EXCLUSION_REGEX = r"rectosigmoid|rectum|rectal"

MAJOR_CELL_TYPES = ["Epi", "B", "Mast", "Myeloid", "Plasma", "Strom", "TNKILC"]
TUFT_CLUSTER_PATTERN = r"^cE10\b|\(Tuft\)"

MODULES = {
    # IL17RB is deliberately excluded from the tuft module to avoid circularity.
    "Tuft": ["POU2F3", "TRPM5", "AVIL", "IL25", "CHAT", "PTGS1", "SH2D6", "LRMP", "RGS13"],
    "Epithelial_differentiation": ["KRT20", "MUC2", "FABP1", "CA1", "CA2", "TFF3"],
    "Proliferation": ["TOP2A", "MKI67", "UBE2C", "CENPF", "STMN1"],
    "EMT_mesenchymal": ["VIM", "FN1", "COL1A1", "COL1A2", "TAGLN", "ACTA2"],
    "Interferon_response": ["ISG15", "IFIT1", "IFIT2", "IFIT3"],
    "Inflammatory_chemokine": ["IL6", "CXCL1", "CXCL2", "CXCL3", "CXCL8", "CCL20", "TNF"],
}

SELECTED_GENES = sorted(
    {
        "IL17RB",
        *[gene for genes in MODULES.values() for gene in genes],
    }
)


# ---------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------
def choose_existing(options: Iterable[Path], label: str) -> Path:
    found = [p for p in options if p.exists()]
    if not found:
        raise FileNotFoundError(
            f"Missing {label}. Expected one of: "
            + ", ".join(p.name for p in options)
        )
    return found[0]


def decode(values) -> np.ndarray:
    return np.array(
        [
            x.decode("utf-8", errors="replace")
            if isinstance(x, (bytes, np.bytes_)
            )
            else str(x)
            for x in values
        ],
        dtype=object,
    )


def unique_nonmissing(series: pd.Series) -> str:
    vals = sorted(
        {
            str(x).strip()
            for x in series.dropna()
            if str(x).strip() not in {"", "nan", "None", "<NA>"}
        }
    )
    return " | ".join(vals)


def first_nonmissing(series: pd.Series):
    vals = series.dropna()
    return vals.iloc[0] if not vals.empty else np.nan


def ensure_dirs() -> None:
    for p in (OUTDIR, TABLEDIR, FIGDIR, LOGDIR):
        p.mkdir(parents=True, exist_ok=True)


def build_codes(
    ann: pd.DataFrame,
    mask: np.ndarray,
    columns: list[str],
) -> tuple[np.ndarray, pd.DataFrame]:
    labels_df = ann.loc[mask, columns].astype(str).copy()
    labels = labels_df.agg("|||".join, axis=1)
    categories = pd.Index(sorted(labels.unique()), dtype=object)
    mapper = pd.Series(np.arange(len(categories), dtype=np.int32), index=categories)

    codes = np.full(len(ann), -1, dtype=np.int32)
    codes[np.flatnonzero(mask)] = labels.map(mapper).to_numpy(dtype=np.int32)

    group_meta = categories.to_series(index=np.arange(len(categories)), name="group_label")
    split = group_meta.str.split(r"\|\|\|", expand=True)
    split.columns = columns
    split.insert(0, "group_id", np.arange(len(categories), dtype=np.int32))
    split.insert(1, "group_label", categories.to_numpy())
    return codes, split


def make_group_matrix(codes_chunk: np.ndarray, n_groups: int) -> sparse.csr_matrix:
    valid_positions = np.flatnonzero(codes_chunk >= 0)
    if valid_positions.size == 0:
        return sparse.csr_matrix((n_groups, len(codes_chunk)), dtype=np.float64)
    rows = codes_chunk[valid_positions]
    data = np.ones(valid_positions.size, dtype=np.float64)
    return sparse.csr_matrix(
        (data, (rows, valid_positions)),
        shape=(n_groups, len(codes_chunk)),
    )


def aggregate_vector(
    target: np.ndarray,
    codes_chunk: np.ndarray,
    values: np.ndarray | None = None,
) -> None:
    valid = codes_chunk >= 0
    if not valid.any():
        return
    if values is None:
        addition = np.bincount(
            codes_chunk[valid],
            minlength=len(target),
        )
    else:
        addition = np.bincount(
            codes_chunk[valid],
            weights=values[valid],
            minlength=len(target),
        )
    target += addition


def bh_adjust(p_values: pd.Series) -> pd.Series:
    output = pd.Series(np.nan, index=p_values.index, dtype=float)
    mask = p_values.notna()
    if mask.any():
        output.loc[mask] = multipletests(
            p_values.loc[mask].astype(float), method="fdr_bh"
        )[1]
    return output


def paired_test(
    data: pd.DataFrame,
    index: str,
    category: str,
    value: str,
    a: str,
    b: str,
    minimum_cells_column: str | None = None,
    minimum_cells: int = MIN_CELLS_GROUP,
) -> dict:
    work = data.copy()
    if minimum_cells_column:
        work = work[work[minimum_cells_column] >= minimum_cells]

    wide = work.pivot_table(index=index, columns=category, values=value, aggfunc="first")
    if a not in wide.columns or b not in wide.columns:
        return {
            "comparison": f"{a} vs {b}",
            "n_pairs": 0,
            "median_a": np.nan,
            "median_b": np.nan,
            "median_paired_difference_a_minus_b": np.nan,
            "statistic": np.nan,
            "p_value": np.nan,
        }

    paired = wide[[a, b]].dropna()
    if len(paired) < 3:
        stat, pval = np.nan, np.nan
    else:
        diff = paired[a] - paired[b]
        if np.allclose(diff.to_numpy(), 0):
            stat, pval = 0.0, 1.0
        else:
            stat, pval = wilcoxon(
                paired[a],
                paired[b],
                alternative="two-sided",
                zero_method="wilcox",
            )

    return {
        "comparison": f"{a} vs {b}",
        "n_pairs": int(len(paired)),
        "median_a": float(paired[a].median()) if len(paired) else np.nan,
        "median_b": float(paired[b].median()) if len(paired) else np.nan,
        "median_paired_difference_a_minus_b": (
            float((paired[a] - paired[b]).median()) if len(paired) else np.nan
        ),
        "statistic": float(stat) if np.isfinite(stat) else np.nan,
        "p_value": float(pval) if np.isfinite(pval) else np.nan,
    }


def unpaired_test(
    data: pd.DataFrame,
    group_col: str,
    value_col: str,
    a: str,
    b: str,
) -> dict:
    xa = data.loc[data[group_col] == a, value_col].dropna().astype(float)
    xb = data.loc[data[group_col] == b, value_col].dropna().astype(float)

    if len(xa) < 3 or len(xb) < 3:
        stat, pval = np.nan, np.nan
    else:
        stat, pval = mannwhitneyu(xa, xb, alternative="two-sided")

    return {
        "comparison": f"{a} vs {b}",
        "n_a": int(len(xa)),
        "n_b": int(len(xb)),
        "median_a": float(xa.median()) if len(xa) else np.nan,
        "median_b": float(xb.median()) if len(xb) else np.nan,
        "median_difference_a_minus_b": (
            float(xa.median() - xb.median()) if len(xa) and len(xb) else np.nan
        ),
        "statistic": float(stat) if np.isfinite(stat) else np.nan,
        "p_value": float(pval) if np.isfinite(pval) else np.nan,
    }


def log2_cpm(counts: np.ndarray, library_sizes: np.ndarray) -> np.ndarray:
    counts = np.asarray(counts, dtype=np.float64)
    library_sizes = np.asarray(library_sizes, dtype=np.float64)
    with np.errstate(divide="ignore", invalid="ignore"):
        cpm = np.divide(
            counts * 1e6,
            library_sizes,
            out=np.zeros_like(counts, dtype=np.float64),
            where=library_sizes > 0,
        )
    return np.log2(cpm + 1.0)


def zscore_columns(frame: pd.DataFrame) -> pd.DataFrame:
    mean = frame.mean(axis=0)
    sd = frame.std(axis=0, ddof=1).replace(0, np.nan)
    return (frame - mean) / sd


def save_box_strip(
    data: pd.DataFrame,
    category: str,
    value: str,
    order: list[str],
    title: str,
    ylabel: str,
    output: Path,
) -> None:
    rng = np.random.default_rng(RANDOM_SEED)
    groups = [
        data.loc[data[category] == level, value].dropna().astype(float).to_numpy()
        for level in order
    ]

    fig, ax = plt.subplots(figsize=(max(7, 0.9 * len(order)), 5.5))
    ax.boxplot(groups, tick_labels=order, showfliers=False)

    for i, values in enumerate(groups, start=1):
        if len(values):
            jitter = rng.normal(i, 0.045, size=len(values))
            ax.scatter(jitter, values, s=18, alpha=0.7)

    ax.set_title(title)
    ax.set_ylabel(ylabel)
    ax.tick_params(axis="x", rotation=35)
    fig.tight_layout()
    fig.savefig(output, dpi=300, bbox_inches="tight")
    plt.close(fig)


def save_paired_plot(
    wide: pd.DataFrame,
    a: str,
    b: str,
    title: str,
    ylabel: str,
    output: Path,
) -> None:
    paired = wide[[a, b]].dropna()
    fig, ax = plt.subplots(figsize=(5.5, 5.5))
    for _, row in paired.iterrows():
        ax.plot([0, 1], [row[a], row[b]], marker="o", alpha=0.45)
    ax.boxplot(
        [paired[a].to_numpy(), paired[b].to_numpy()],
        positions=[0, 1],
        widths=0.35,
        showfliers=False,
    )
    ax.set_xticks([0, 1], [a, b])
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    fig.tight_layout()
    fig.savefig(output, dpi=300, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------
def main() -> int:
    ensure_dirs()
    start_time = time.time()
    np.random.seed(RANDOM_SEED)

    meta_path = choose_existing(META_OPTIONS, "metadata table")
    cluster_path = choose_existing(CLUSTER_OPTIONS, "cluster table")

    print("[1/10] Reading metadata and published cluster annotations...")
    meta = pd.read_csv(
        meta_path, compression="infer", dtype=str, low_memory=False,
        encoding="utf-8-sig"
    )
    cluster = pd.read_csv(
        cluster_path, compression="infer", dtype=str, low_memory=False,
        encoding="utf-8-sig"
    )

    if not meta["cellID"].is_unique:
        raise ValueError("Metadata cellID is not unique.")
    if not cluster["sampleID"].is_unique:
        raise ValueError("Cluster sampleID is not unique.")

    meta = meta.set_index("cellID", drop=False)
    cluster = cluster.set_index("sampleID", drop=False)

    print("[2/10] Reading H5 barcodes and features...")
    with h5py.File(H5_PATH, "r") as h5:
        matrix = h5["matrix"]
        barcodes = decode(matrix["barcodes"][...])
        shape = tuple(int(x) for x in matrix["shape"][...])
        features = matrix["features"]
        feature_ids = decode(features["id"][...])
        gene_symbols = decode(features["name"][...])
        feature_types = (
            decode(features["feature_type"][...])
            if "feature_type" in features else np.repeat("", len(feature_ids))
        )

    barcode_index = pd.Index(barcodes, name="cellID")
    if not barcode_index.is_unique:
        raise ValueError("H5 barcodes are not unique.")
    if set(barcode_index) != set(meta.index) or set(barcode_index) != set(cluster.index):
        raise ValueError("H5, metadata, and cluster barcode sets are not identical.")

    # Exact H5 cell order is used for every downstream code vector.
    meta = meta.reindex(barcode_index)
    cluster = cluster.reindex(barcode_index)

    ann = pd.DataFrame(index=barcode_index)
    for col in [
        "PID", "PatientTypeID", "SPECIMEN_TYPE", "SINGLECELL_TYPE",
        "HistologicTypeSimple", "MMRStatus", "MMR_IHC", "MLH1Status",
        "MMRMLH1Tumor", "TissueSiteSimple", "TissueSite_detailed",
        "HistologicGradeSimple", "HistologicGrade_detailed",
        "TumorStage", "NodeStatusSimple", "NodeStatus_detailed",
        "MetastasisStatus", "Sex", "Age", "SOURCE_HOSPITAL",
        "TISSUE_PROCESSING_TEAM", "PROCESSING_TYPE",
    ]:
        ann[col] = meta[col]

    for col in [
        "batchID", "clTopLevel", "clMidwayPr",
        "cl295v11SubShort", "cl295v11SubFull",
    ]:
        ann[col] = cluster[col]

    ann["tissue"] = ann["SPECIMEN_TYPE"].map({"T": "Tumor", "N": "Normal"})
    if ann["tissue"].isna().any():
        raise ValueError("Unrecognized SPECIMEN_TYPE values were encountered.")

    # Propagate patient-level MMR labels to normal cells, where the original
    # cell-level metadata field is blank.
    patient_mmr = (
        ann.loc[ann["MMRStatus"].notna(), ["PID", "MMRStatus"]]
        .drop_duplicates()
        .groupby("PID")["MMRStatus"]
        .agg(unique_nonmissing)
    )
    ann["MMRStatus_patient"] = ann["PID"].map(patient_mmr)

    ann["site_simple_clean"] = ann["TissueSiteSimple"].str.strip().str.lower()
    ann["strict_colon"] = ~ann["TissueSite_detailed"].fillna("").str.contains(
        PRIMARY_COLON_EXCLUSION_REGEX, case=False, regex=True
    )
    ann["is_epithelial"] = ann["clTopLevel"].eq("Epi")
    ann["tuft_status"] = np.where(
        ann["cl295v11SubFull"].fillna("").str.contains(
            TUFT_CLUSTER_PATTERN, case=False, regex=True
        ),
        "cE10_Tuft",
        "Other_epithelial",
    )

    excluded_patients = (
        ann.loc[~ann["strict_colon"], [
            "PID", "TissueSiteSimple", "TissueSite_detailed"
        ]]
        .drop_duplicates()
        .sort_values("PID")
    )
    excluded_patients.to_csv(
        TABLEDIR / "03_primary_colon_excluded_rectosigmoid_rectal_patients.csv",
        index=False,
    )

    annotation_cols = [
        "PID", "PatientTypeID", "tissue", "batchID", "SINGLECELL_TYPE",
        "clTopLevel", "cl295v11SubFull", "MMRStatus_patient",
        "site_simple_clean", "TissueSite_detailed", "strict_colon",
    ]
    ann[annotation_cols].to_csv(
        TABLEDIR / "03_cell_annotation_key.csv.gz",
        compression="gzip",
    )

    print("[3/10] Preparing biological-replicate group definitions...")
    strict = ann["strict_colon"].to_numpy(bool)
    epithelial = ann["is_epithelial"].to_numpy(bool)

    pb_mask = strict & epithelial
    pb_codes, pb_meta = build_codes(
        ann, pb_mask, ["PID", "tissue"]
    )

    celltype_codes, celltype_meta = build_codes(
        ann, strict, ["PID", "tissue", "clTopLevel"]
    )

    tuft_mask = strict & epithelial
    tuft_codes, tuft_meta = build_codes(
        ann, tuft_mask, ["PID", "tissue", "tuft_status"]
    )

    n_features, n_cells = shape
    if n_cells != len(ann):
        raise ValueError(
            f"H5 shape reports {n_cells} cells; annotations contain {len(ann)}."
        )

    feature_df = pd.DataFrame(
        {
            "feature_index": np.arange(n_features, dtype=np.int32),
            "feature_id": feature_ids,
            "gene_symbol": gene_symbols,
            "feature_type": feature_types,
        }
    )
    feature_df.to_csv(
        TABLEDIR / "03_feature_reference.csv.gz",
        index=False,
        compression="gzip",
    )

    il17rb_matches = np.flatnonzero(gene_symbols == "IL17RB")
    if len(il17rb_matches) != 1:
        raise ValueError(
            f"Expected exactly one IL17RB feature; found {len(il17rb_matches)}."
        )
    il17rb_idx = int(il17rb_matches[0])

    selected_feature_indices = []
    selected_feature_symbols = []
    for gene in SELECTED_GENES:
        matches = np.flatnonzero(gene_symbols == gene)
        if len(matches) == 0:
            print(f"[note] Selected gene absent: {gene}")
            continue
        # If a selected symbol had duplicate feature rows, include every row
        # and collapse later. The current audit found the key markers unique.
        selected_feature_indices.extend(matches.tolist())
        selected_feature_symbols.extend([gene] * len(matches))

    selected_feature_indices = np.array(selected_feature_indices, dtype=np.int32)
    selected_feature_symbols = np.array(selected_feature_symbols, dtype=object)

    mt_indices = np.flatnonzero(
        np.char.startswith(gene_symbols.astype(str), "MT-")
    ).astype(np.int32)

    print("[4/10] Initializing chunked aggregation arrays...")
    pb_feature_counts = np.zeros(
        (len(pb_meta), n_features), dtype=np.float64
    )

    celltype_n = np.zeros(len(celltype_meta), dtype=np.float64)
    celltype_library = np.zeros(len(celltype_meta), dtype=np.float64)
    celltype_il17rb = np.zeros(len(celltype_meta), dtype=np.float64)
    celltype_positive = np.zeros(len(celltype_meta), dtype=np.float64)

    tuft_n = np.zeros(len(tuft_meta), dtype=np.float64)
    tuft_library = np.zeros(len(tuft_meta), dtype=np.float64)
    tuft_il17rb = np.zeros(len(tuft_meta), dtype=np.float64)
    tuft_positive = np.zeros(len(tuft_meta), dtype=np.float64)
    tuft_selected = np.zeros(
        (len(tuft_meta), len(selected_feature_indices)), dtype=np.float64
    )

    total_counts_all = np.zeros(n_cells, dtype=np.float64)
    n_genes_all = np.zeros(n_cells, dtype=np.int32)
    mt_counts_all = np.zeros(n_cells, dtype=np.float64)

    print("[5/10] Processing the complete matrix in cell chunks...")
    with h5py.File(H5_PATH, "r") as h5:
        matrix = h5["matrix"]
        indptr_all = np.asarray(matrix["indptr"][...], dtype=np.int64)
        data_ds = matrix["data"]
        indices_ds = matrix["indices"]

        n_chunks = math.ceil(n_cells / CHUNK_CELLS)

        for chunk_i, start in enumerate(range(0, n_cells, CHUNK_CELLS), start=1):
            end = min(n_cells, start + CHUNK_CELLS)
            pointer_start = int(indptr_all[start])
            pointer_end = int(indptr_all[end])

            chunk_data = np.asarray(
                data_ds[pointer_start:pointer_end], dtype=np.float64
            )
            chunk_indices = np.asarray(
                indices_ds[pointer_start:pointer_end], dtype=np.int32
            )
            chunk_indptr = (
                indptr_all[start:end + 1] - pointer_start
            ).astype(np.int64, copy=False)

            x = sparse.csc_matrix(
                (chunk_data, chunk_indices, chunk_indptr),
                shape=(n_features, end - start),
            )

            totals = np.asarray(x.sum(axis=0)).ravel()
            total_counts_all[start:end] = totals
            n_genes_all[start:end] = np.diff(chunk_indptr).astype(np.int32)

            if len(mt_indices):
                mt_counts_all[start:end] = np.asarray(
                    x[mt_indices, :].sum(axis=0)
                ).ravel()

            il17rb_values = np.asarray(
                x.getrow(il17rb_idx).toarray()
            ).ravel()
            il17rb_positive = (il17rb_values > 0).astype(np.float64)

            # Full epithelial pseudobulk by independent patient and tissue.
            pb_chunk_codes = pb_codes[start:end]
            g_pb = make_group_matrix(pb_chunk_codes, len(pb_meta))
            if g_pb.nnz:
                pb_feature_counts += (g_pb @ x.T).toarray()

            # Donor-aware major-cell-type summaries.
            ct_codes = celltype_codes[start:end]
            aggregate_vector(celltype_n, ct_codes)
            aggregate_vector(celltype_library, ct_codes, totals)
            aggregate_vector(celltype_il17rb, ct_codes, il17rb_values)
            aggregate_vector(celltype_positive, ct_codes, il17rb_positive)

            # Tuft-versus-other epithelial summaries and selected genes.
            tf_codes = tuft_codes[start:end]
            aggregate_vector(tuft_n, tf_codes)
            aggregate_vector(tuft_library, tf_codes, totals)
            aggregate_vector(tuft_il17rb, tf_codes, il17rb_values)
            aggregate_vector(tuft_positive, tf_codes, il17rb_positive)

            g_tuft = make_group_matrix(tf_codes, len(tuft_meta))
            if g_tuft.nnz and len(selected_feature_indices):
                tuft_selected += (
                    g_tuft @ x[selected_feature_indices, :].T
                ).toarray()

            if chunk_i == 1 or chunk_i % 10 == 0 or chunk_i == n_chunks:
                elapsed = (time.time() - start_time) / 60
                print(
                    f"  chunk {chunk_i}/{n_chunks}; cells {start:,}-{end:,}; "
                    f"elapsed {elapsed:,.1f} min"
                )

            del x, chunk_data, chunk_indices, chunk_indptr

    print("[6/10] Saving QC metrics and summaries...")
    pct_mt = np.divide(
        mt_counts_all * 100.0,
        total_counts_all,
        out=np.zeros_like(mt_counts_all),
        where=total_counts_all > 0,
    )

    qc = pd.DataFrame(
        {
            "cellID": barcode_index,
            "PID": ann["PID"].to_numpy(),
            "PatientTypeID": ann["PatientTypeID"].to_numpy(),
            "tissue": ann["tissue"].to_numpy(),
            "batchID": ann["batchID"].to_numpy(),
            "chemistry": ann["SINGLECELL_TYPE"].to_numpy(),
            "cell_type": ann["clTopLevel"].to_numpy(),
            "strict_colon": ann["strict_colon"].to_numpy(),
            "total_counts": total_counts_all,
            "n_genes_by_counts": n_genes_all,
            "mt_counts": mt_counts_all,
            "pct_counts_mt": pct_mt,
        }
    )
    qc.to_csv(
        TABLEDIR / "03_cell_qc_metrics.csv.gz",
        index=False,
        compression="gzip",
    )

    qc_quantiles = (
        qc.groupby(["strict_colon", "tissue", "cell_type"], dropna=False)
        .agg(
            n_cells=("cellID", "size"),
            total_counts_median=("total_counts", "median"),
            total_counts_q05=("total_counts", lambda x: x.quantile(0.05)),
            total_counts_q95=("total_counts", lambda x: x.quantile(0.95)),
            n_genes_median=("n_genes_by_counts", "median"),
            n_genes_q05=("n_genes_by_counts", lambda x: x.quantile(0.05)),
            n_genes_q95=("n_genes_by_counts", lambda x: x.quantile(0.95)),
            pct_mt_median=("pct_counts_mt", "median"),
            pct_mt_q95=("pct_counts_mt", lambda x: x.quantile(0.95)),
        )
        .reset_index()
    )
    qc_quantiles.to_csv(
        TABLEDIR / "03_qc_summary_by_tissue_celltype.csv",
        index=False,
    )

    print("[7/10] Collapsing duplicate feature rows by HGNC gene symbol...")
    valid_feature = (
        (feature_types == "Gene Expression")
        & pd.Series(gene_symbols).fillna("").astype(str).str.strip().ne("").to_numpy()
    )
    valid_indices = np.flatnonzero(valid_feature)
    valid_symbols = gene_symbols[valid_feature].astype(str)

    unique_symbols = np.array(sorted(pd.unique(valid_symbols)), dtype=object)
    symbol_mapper = pd.Series(
        np.arange(len(unique_symbols), dtype=np.int32),
        index=unique_symbols,
    )
    symbol_codes = symbol_mapper.loc[valid_symbols].to_numpy(dtype=np.int32)

    collapse_matrix = sparse.csr_matrix(
        (
            np.ones(len(valid_indices), dtype=np.float64),
            (np.arange(len(valid_indices), dtype=np.int32), symbol_codes),
        ),
        shape=(len(valid_indices), len(unique_symbols)),
    )

    collapsed = (
        sparse.csr_matrix(pb_feature_counts[:, valid_indices]) @ collapse_matrix
    ).toarray()
    collapsed = np.rint(collapsed).astype(np.int64)

    pb_counts = pd.DataFrame(
        collapsed,
        index=pb_meta["group_label"],
        columns=unique_symbols,
    )
    pb_counts.index.name = "group_label"
    pb_counts.to_csv(
        TABLEDIR / "03_epithelial_pseudobulk_counts_patient_tissue.csv.gz",
        compression="gzip",
    )
    pb_meta.to_csv(
        TABLEDIR / "03_epithelial_pseudobulk_sample_metadata.csv",
        index=False,
    )

    # Aggregate multiple tumor lesions from the same individual for the primary
    # patient-level tumor analysis. This avoids treating C130 TA/TB and C171
    # TA/TB as independent patients.
    pb_meta_indexed = pb_meta.set_index("group_label")
    tumor_labels = pb_meta_indexed.index[
        pb_meta_indexed["tissue"].eq("Tumor")
    ]
    tumor_counts_by_group = pb_counts.loc[tumor_labels].copy()
    tumor_pid = pb_meta_indexed.loc[tumor_labels, "PID"]
    tumor_counts_by_group.insert(0, "PID", tumor_pid.to_numpy())
    tumor_counts_patient = tumor_counts_by_group.groupby("PID").sum(numeric_only=True)
    tumor_counts_patient.to_csv(
        TABLEDIR / "03_tumor_epithelial_pseudobulk_counts_patient.csv.gz",
        compression="gzip",
    )

    normal_labels = pb_meta_indexed.index[
        pb_meta_indexed["tissue"].eq("Normal")
    ]
    normal_counts_by_group = pb_counts.loc[normal_labels].copy()
    normal_pid = pb_meta_indexed.loc[normal_labels, "PID"]
    normal_counts_by_group.insert(0, "PID", normal_pid.to_numpy())
    normal_counts_patient = normal_counts_by_group.groupby("PID").sum(numeric_only=True)
    normal_counts_patient.to_csv(
        TABLEDIR / "03_normal_epithelial_pseudobulk_counts_patient.csv.gz",
        compression="gzip",
    )

    # Independent patient metadata for tumor-level modeling.
    strict_ann = ann.loc[ann["strict_colon"]].copy()
    patient_meta = (
        strict_ann.groupby("PID")
        .agg(
            MMRStatus=("MMRStatus_patient", unique_nonmissing),
            site=("site_simple_clean", unique_nonmissing),
            detailed_site=("TissueSite_detailed", unique_nonmissing),
            sex=("Sex", unique_nonmissing),
            age=("Age", unique_nonmissing),
            tumor_stage=("TumorStage", unique_nonmissing),
            nodal_status=("NodeStatusSimple", unique_nonmissing),
            metastasis_status=("MetastasisStatus", unique_nonmissing),
        )
    )

    chem_counts = pd.crosstab(
        strict_ann.loc[
            strict_ann["tissue"].eq("Tumor") & strict_ann["is_epithelial"],
            "PID",
        ],
        strict_ann.loc[
            strict_ann["tissue"].eq("Tumor") & strict_ann["is_epithelial"],
            "SINGLECELL_TYPE",
        ],
    )
    for chem in ["SC3Pv2", "SC3Pv3"]:
        if chem not in chem_counts.columns:
            chem_counts[chem] = 0
    chem_counts["chemistry"] = np.where(
        (chem_counts["SC3Pv2"] > 0) & (chem_counts["SC3Pv3"] > 0),
        "Mixed",
        np.where(chem_counts["SC3Pv3"] > 0, "SC3Pv3", "SC3Pv2"),
    )
    chem_counts["fraction_v3"] = np.divide(
        chem_counts["SC3Pv3"],
        chem_counts[["SC3Pv2", "SC3Pv3"]].sum(axis=1),
        out=np.zeros(len(chem_counts), dtype=float),
        where=chem_counts[["SC3Pv2", "SC3Pv3"]].sum(axis=1).to_numpy() > 0,
    )

    patient_meta = patient_meta.join(
        chem_counts[["SC3Pv2", "SC3Pv3", "chemistry", "fraction_v3"]],
        how="left",
    )
    patient_meta["tumor_epithelial_cells"] = (
        strict_ann.loc[
            strict_ann["tissue"].eq("Tumor") & strict_ann["is_epithelial"]
        ]
        .groupby("PID")
        .size()
        .reindex(patient_meta.index)
        .fillna(0)
        .astype(int)
    )
    patient_meta["normal_epithelial_cells"] = (
        strict_ann.loc[
            strict_ann["tissue"].eq("Normal") & strict_ann["is_epithelial"]
        ]
        .groupby("PID")
        .size()
        .reindex(patient_meta.index)
        .fillna(0)
        .astype(int)
    )

    tumor_library_sizes = tumor_counts_patient.sum(axis=1).astype(float)
    if "IL17RB" not in tumor_counts_patient.columns:
        raise ValueError("IL17RB missing after symbol collapse.")
    patient_meta["IL17RB_counts"] = tumor_counts_patient["IL17RB"]
    patient_meta["tumor_library_size"] = tumor_library_sizes
    patient_meta["IL17RB_log2CPM"] = log2_cpm(
        patient_meta["IL17RB_counts"].to_numpy(),
        tumor_library_sizes.to_numpy(),
    )
    il17rb_median = float(patient_meta["IL17RB_log2CPM"].median())
    patient_meta["IL17RB_group"] = np.where(
        patient_meta["IL17RB_log2CPM"] >= il17rb_median,
        "High",
        "Low",
    )
    patient_meta.to_csv(
        TABLEDIR / "03_tumor_patient_metadata_and_IL17RB_group.csv",
    )

    print("[8/10] Constructing donor-aware IL17RB localization summaries...")
    celltype_summary = celltype_meta.copy()
    celltype_summary["n_cells"] = celltype_n.astype(int)
    celltype_summary["total_counts"] = celltype_library
    celltype_summary["IL17RB_counts"] = celltype_il17rb
    celltype_summary["IL17RB_positive_cells"] = celltype_positive.astype(int)
    celltype_summary["IL17RB_positive_fraction"] = np.divide(
        celltype_positive,
        celltype_n,
        out=np.zeros_like(celltype_positive),
        where=celltype_n > 0,
    )
    celltype_summary["IL17RB_positive_percent"] = (
        celltype_summary["IL17RB_positive_fraction"] * 100
    )
    celltype_summary["IL17RB_log2CPM"] = log2_cpm(
        celltype_il17rb, celltype_library
    )
    celltype_summary["MMRStatus"] = celltype_summary["PID"].map(
        patient_meta["MMRStatus"]
    )
    celltype_summary["site"] = celltype_summary["PID"].map(patient_meta["site"])
    celltype_summary.to_csv(
        TABLEDIR / "03_donor_celltype_IL17RB_summary.csv",
        index=False,
    )

    # Create pooled non-epithelial donor-level rows for a direct paired test.
    non_epi_source = celltype_summary[
        ~celltype_summary["clTopLevel"].eq("Epi")
    ]
    non_epi = (
        non_epi_source.groupby(["PID", "tissue"], as_index=False)
        .agg(
            n_cells=("n_cells", "sum"),
            total_counts=("total_counts", "sum"),
            IL17RB_counts=("IL17RB_counts", "sum"),
            IL17RB_positive_cells=("IL17RB_positive_cells", "sum"),
        )
    )
    non_epi["clTopLevel"] = "Pooled_non_epithelial"
    non_epi["IL17RB_positive_fraction"] = np.divide(
        non_epi["IL17RB_positive_cells"],
        non_epi["n_cells"],
        out=np.zeros(len(non_epi), dtype=float),
        where=non_epi["n_cells"].to_numpy() > 0,
    )
    non_epi["IL17RB_positive_percent"] = (
        non_epi["IL17RB_positive_fraction"] * 100
    )
    non_epi["IL17RB_log2CPM"] = log2_cpm(
        non_epi["IL17RB_counts"].to_numpy(),
        non_epi["total_counts"].to_numpy(),
    )
    non_epi["MMRStatus"] = non_epi["PID"].map(patient_meta["MMRStatus"])
    non_epi["site"] = non_epi["PID"].map(patient_meta["site"])

    celltype_with_pool = pd.concat(
        [celltype_summary, non_epi],
        ignore_index=True,
        sort=False,
    )
    celltype_with_pool.to_csv(
        TABLEDIR / "03_donor_celltype_IL17RB_with_pooled_nonepithelial.csv",
        index=False,
    )

    localization_tests = []
    tumor_loc = celltype_with_pool[
        celltype_with_pool["tissue"].eq("Tumor")
    ]

    for metric in ["IL17RB_log2CPM", "IL17RB_positive_percent"]:
        result = paired_test(
            tumor_loc,
            index="PID",
            category="clTopLevel",
            value=metric,
            a="Epi",
            b="Pooled_non_epithelial",
            minimum_cells_column="n_cells",
            minimum_cells=MIN_CELLS_GROUP,
        )
        result["analysis"] = "Tumor epithelial versus pooled non-epithelial"
        result["metric"] = metric
        localization_tests.append(result)

        for other in [x for x in MAJOR_CELL_TYPES if x != "Epi"]:
            result = paired_test(
                tumor_loc,
                index="PID",
                category="clTopLevel",
                value=metric,
                a="Epi",
                b=other,
                minimum_cells_column="n_cells",
                minimum_cells=MIN_CELLS_GROUP,
            )
            result["analysis"] = "Tumor epithelial versus individual cell type"
            result["metric"] = metric
            localization_tests.append(result)

    localization_tests_df = pd.DataFrame(localization_tests)
    localization_tests_df["adjusted_p_BH"] = bh_adjust(
        localization_tests_df["p_value"]
    )
    localization_tests_df.to_csv(
        TABLEDIR / "03_IL17RB_celltype_localization_tests.csv",
        index=False,
    )

    epi_summary = celltype_summary[
        celltype_summary["clTopLevel"].eq("Epi")
    ].copy()

    tumor_normal_tests = []
    for metric in ["IL17RB_log2CPM", "IL17RB_positive_percent"]:
        eligible = epi_summary[
            epi_summary["n_cells"] >= MIN_CELLS_PAIRED_EPITHELIAL
        ]
        result = paired_test(
            eligible,
            index="PID",
            category="tissue",
            value=metric,
            a="Tumor",
            b="Normal",
            minimum_cells_column=None,
        )
        result["analysis"] = "Paired tumor versus adjacent-normal epithelium"
        result["metric"] = metric
        tumor_normal_tests.append(result)

    tumor_normal_tests_df = pd.DataFrame(tumor_normal_tests)
    tumor_normal_tests_df["adjusted_p_BH"] = bh_adjust(
        tumor_normal_tests_df["p_value"]
    )
    tumor_normal_tests_df.to_csv(
        TABLEDIR / "03_paired_tumor_normal_epithelial_IL17RB_tests.csv",
        index=False,
    )

    tumor_epi = epi_summary[epi_summary["tissue"].eq("Tumor")].copy()
    molecular_tests = []
    for metric in ["IL17RB_log2CPM", "IL17RB_positive_percent"]:
        for group_col, a, b, label in [
            ("MMRStatus", "MMRd", "MMRp", "MMR status"),
            ("site", "left", "right", "Tumor side"),
        ]:
            result = unpaired_test(tumor_epi, group_col, metric, a, b)
            result["analysis"] = label
            result["metric"] = metric
            molecular_tests.append(result)

    molecular_tests_df = pd.DataFrame(molecular_tests)
    molecular_tests_df["adjusted_p_BH"] = bh_adjust(
        molecular_tests_df["p_value"]
    )
    molecular_tests_df.to_csv(
        TABLEDIR / "03_tumor_epithelial_IL17RB_MMR_site_tests.csv",
        index=False,
    )

    print("[9/10] Evaluating the independently annotated tuft-cell cluster...")
    tuft_summary = tuft_meta.copy()
    tuft_summary["n_cells"] = tuft_n.astype(int)
    tuft_summary["total_counts"] = tuft_library
    tuft_summary["IL17RB_counts"] = tuft_il17rb
    tuft_summary["IL17RB_positive_cells"] = tuft_positive.astype(int)
    tuft_summary["IL17RB_positive_percent"] = np.divide(
        tuft_positive * 100,
        tuft_n,
        out=np.zeros_like(tuft_positive),
        where=tuft_n > 0,
    )
    tuft_summary["IL17RB_log2CPM"] = log2_cpm(
        tuft_il17rb, tuft_library
    )

    # Collapse duplicate selected feature rows by selected gene symbol.
    selected_counts_df = pd.DataFrame(
        tuft_selected,
        columns=selected_feature_symbols,
    )
    selected_counts_collapsed = (
        selected_counts_df.T.groupby(level=0).sum().T
    )
    selected_logcpm = pd.DataFrame(
        log2_cpm(
            selected_counts_collapsed.to_numpy(),
            tuft_library[:, None],
        ),
        columns=selected_counts_collapsed.columns,
    )

    for col in selected_logcpm.columns:
        tuft_summary[f"log2CPM_{col}"] = selected_logcpm[col].to_numpy()

    tuft_summary.to_csv(
        TABLEDIR / "03_donor_tuft_vs_other_epithelial_summary.csv",
        index=False,
    )

    tuft_tests = []
    tumor_tuft = tuft_summary[tuft_summary["tissue"].eq("Tumor")].copy()
    for metric in ["IL17RB_log2CPM", "IL17RB_positive_percent"]:
        result = paired_test(
            tumor_tuft,
            index="PID",
            category="tuft_status",
            value=metric,
            a="cE10_Tuft",
            b="Other_epithelial",
            minimum_cells_column="n_cells",
            minimum_cells=MIN_CELLS_GROUP,
        )
        result["analysis"] = "cE10 tuft versus all other epithelial cells"
        result["metric"] = metric
        tuft_tests.append(result)

    # Tuft module score excluding IL17RB.
    tuft_genes_present = [
        g for g in MODULES["Tuft"] if f"log2CPM_{g}" in tumor_tuft.columns
    ]
    module_matrix = tumor_tuft[
        [f"log2CPM_{g}" for g in tuft_genes_present]
    ].copy()
    module_matrix.columns = tuft_genes_present
    tumor_tuft["Tuft_module_score"] = zscore_columns(module_matrix).mean(
        axis=1, skipna=True
    )

    result = paired_test(
        tumor_tuft,
        index="PID",
        category="tuft_status",
        value="Tuft_module_score",
        a="cE10_Tuft",
        b="Other_epithelial",
        minimum_cells_column="n_cells",
        minimum_cells=MIN_CELLS_GROUP,
    )
    result["analysis"] = "Independent tuft-marker module"
    result["metric"] = "Tuft_module_score"
    tuft_tests.append(result)

    tumor_tuft.to_csv(
        TABLEDIR / "03_tumor_tuft_module_scores.csv",
        index=False,
    )

    tuft_tests_df = pd.DataFrame(tuft_tests)
    tuft_tests_df["adjusted_p_BH"] = bh_adjust(tuft_tests_df["p_value"])
    tuft_tests_df.to_csv(
        TABLEDIR / "03_tuft_validation_tests.csv",
        index=False,
    )

    print("[10/10] Computing patient-level epithelial-state modules and figures...")
    tumor_logcpm = pd.DataFrame(
        log2_cpm(
            tumor_counts_patient.to_numpy(),
            tumor_library_sizes.to_numpy()[:, None],
        ),
        index=tumor_counts_patient.index,
        columns=tumor_counts_patient.columns,
    )

    module_scores = pd.DataFrame(index=tumor_logcpm.index)
    module_gene_manifest = []

    for module_name, requested_genes in MODULES.items():
        present = [g for g in requested_genes if g in tumor_logcpm.columns]
        missing = [g for g in requested_genes if g not in tumor_logcpm.columns]
        if len(present) < 2:
            module_scores[module_name] = np.nan
        else:
            module_scores[module_name] = zscore_columns(
                tumor_logcpm[present]
            ).mean(axis=1, skipna=True)

        module_gene_manifest.append(
            {
                "module": module_name,
                "requested_genes": ";".join(requested_genes),
                "present_genes": ";".join(present),
                "missing_genes": ";".join(missing),
                "n_present": len(present),
            }
        )

    module_scores = module_scores.join(
        patient_meta[
            ["IL17RB_log2CPM", "IL17RB_group", "MMRStatus", "site", "chemistry"]
        ]
    )
    module_scores.to_csv(
        TABLEDIR / "03_tumor_patient_epithelial_module_scores.csv",
    )
    pd.DataFrame(module_gene_manifest).to_csv(
        TABLEDIR / "03_module_gene_manifest.csv",
        index=False,
    )

    module_tests = []
    for module_name in MODULES:
        result = unpaired_test(
            module_scores.reset_index(),
            group_col="IL17RB_group",
            value_col=module_name,
            a="High",
            b="Low",
        )
        result["analysis"] = "IL17RB-high versus IL17RB-low tumor epithelium"
        result["module"] = module_name
        module_tests.append(result)

    module_tests_df = pd.DataFrame(module_tests)
    module_tests_df["adjusted_p_BH"] = bh_adjust(module_tests_df["p_value"])
    module_tests_df.to_csv(
        TABLEDIR / "03_IL17RB_high_low_module_tests.csv",
        index=False,
    )

    # ------------------------- Figures -------------------------
    tumor_celltype_plot = celltype_summary[
        celltype_summary["tissue"].eq("Tumor")
        & celltype_summary["clTopLevel"].isin(MAJOR_CELL_TYPES)
        & (celltype_summary["n_cells"] >= MIN_CELLS_GROUP)
    ]
    save_box_strip(
        tumor_celltype_plot,
        category="clTopLevel",
        value="IL17RB_log2CPM",
        order=MAJOR_CELL_TYPES,
        title="Patient-level IL17RB expression across tumor cell compartments",
        ylabel="IL17RB log2(CPM + 1)",
        output=FIGDIR / "Figure_SC1_patient_level_IL17RB_by_celltype.png",
    )

    tumor_epi_non = tumor_loc[
        tumor_loc["clTopLevel"].isin(["Epi", "Pooled_non_epithelial"])
        & (tumor_loc["n_cells"] >= MIN_CELLS_GROUP)
    ].pivot_table(
        index="PID",
        columns="clTopLevel",
        values="IL17RB_log2CPM",
        aggfunc="first",
    )
    save_paired_plot(
        tumor_epi_non,
        a="Epi",
        b="Pooled_non_epithelial",
        title="Donor-aware epithelial enrichment of IL17RB",
        ylabel="IL17RB log2(CPM + 1)",
        output=FIGDIR / "Figure_SC2_paired_epi_vs_nonepi_IL17RB.png",
    )

    eligible_epi = epi_summary[
        epi_summary["n_cells"] >= MIN_CELLS_PAIRED_EPITHELIAL
    ].pivot_table(
        index="PID",
        columns="tissue",
        values="IL17RB_log2CPM",
        aggfunc="first",
    )
    save_paired_plot(
        eligible_epi,
        a="Tumor",
        b="Normal",
        title="Paired tumor-normal epithelial IL17RB expression",
        ylabel="IL17RB log2(CPM + 1)",
        output=FIGDIR / "Figure_SC3_paired_tumor_normal_epithelium.png",
    )

    tumor_tuft_wide = tumor_tuft[
        tumor_tuft["n_cells"] >= MIN_CELLS_GROUP
    ].pivot_table(
        index="PID",
        columns="tuft_status",
        values="IL17RB_log2CPM",
        aggfunc="first",
    )
    save_paired_plot(
        tumor_tuft_wide,
        a="cE10_Tuft",
        b="Other_epithelial",
        title="IL17RB localization in the independently annotated tuft cluster",
        ylabel="IL17RB log2(CPM + 1)",
        output=FIGDIR / "Figure_SC4_tuft_vs_other_epithelium_IL17RB.png",
    )

    module_long = (
        module_scores.reset_index()
        .melt(
            id_vars=["PID", "IL17RB_group"],
            value_vars=list(MODULES),
            var_name="module",
            value_name="module_score",
        )
    )
    module_long.to_csv(
        TABLEDIR / "03_tumor_patient_module_scores_long.csv",
        index=False,
    )

    fig, axes = plt.subplots(
        2, 3, figsize=(12, 8), constrained_layout=True
    )
    axes = axes.ravel()
    rng = np.random.default_rng(RANDOM_SEED)

    for ax, module_name in zip(axes, MODULES):
        subset = module_long[module_long["module"].eq(module_name)]
        groups = [
            subset.loc[subset["IL17RB_group"].eq(level), "module_score"]
            .dropna().astype(float).to_numpy()
            for level in ["Low", "High"]
        ]
        ax.boxplot(groups, tick_labels=["Low", "High"], showfliers=False)
        for i, values in enumerate(groups, start=1):
            ax.scatter(
                rng.normal(i, 0.04, len(values)),
                values,
                s=18,
                alpha=0.7,
            )
        ax.set_title(module_name.replace("_", " "))
        ax.set_ylabel("Module z-score")

    fig.suptitle(
        "Patient-level epithelial-state scores by IL17RB expression group"
    )
    fig.savefig(
        FIGDIR / "Figure_SC5_IL17RB_high_low_state_modules.png",
        dpi=300,
        bbox_inches="tight",
    )
    plt.close(fig)

    # ------------------------- Run manifest/report -------------------------
    n_strict_patients = ann.loc[ann["strict_colon"], "PID"].nunique()
    n_strict_paired = (
        ann.loc[
            ann["strict_colon"],
            ["PID", "tissue"],
        ]
        .drop_duplicates()
        .groupby("PID")["tissue"]
        .nunique()
        .eq(2)
        .sum()
    )

    run_manifest = {
        "script": Path(__file__).name,
        "random_seed": RANDOM_SEED,
        "chunk_cells": CHUNK_CELLS,
        "minimum_cells_group": MIN_CELLS_GROUP,
        "minimum_cells_paired_epithelial": MIN_CELLS_PAIRED_EPITHELIAL,
        "primary_colon_exclusion_regex": PRIMARY_COLON_EXCLUSION_REGEX,
        "matrix_shape_feature_by_cell": shape,
        "n_all_patients": int(ann["PID"].nunique()),
        "n_primary_strict_colon_patients": int(n_strict_patients),
        "n_primary_paired_patients": int(n_strict_paired),
        "n_excluded_patients": int(excluded_patients["PID"].nunique()),
        "excluded_patient_ids": sorted(excluded_patients["PID"].unique().tolist()),
        "software": {
            "python": sys.version,
            "platform": platform.platform(),
            "numpy": np.__version__,
            "pandas": pd.__version__,
            "scipy": scipy.__version__,
            "h5py": h5py.__version__,
            "matplotlib": matplotlib.__version__,
            "statsmodels": statsmodels.__version__,
        },
        "notes": [
            "The deposited matrix was treated as an already curated post-QC count matrix.",
            "No additional cell exclusion based on QC metrics was applied.",
            "No new doublet removal was performed; published curated annotations were retained.",
            "Patient PID, not individual cells or technical libraries, was the biological replicate.",
            "Rectosigmoid/rectal-labelled cases were excluded conservatively from the colon-only primary analysis.",
            "Multiple tumor lesions from the same patient were summed for primary patient-level pseudobulk analysis.",
            "Duplicated feature rows were collapsed by gene symbol after count aggregation.",
        ],
    }

    with (LOGDIR / "03_run_manifest.json").open("w", encoding="utf-8") as fh:
        json.dump(run_manifest, fh, indent=2)

    report_lines = [
        "GSE178341 CORE SINGLE-CELL REANALYSIS",
        "=" * 65,
        "",
        f"All patients in deposited atlas: {ann['PID'].nunique()}",
        f"Primary strict colon patients: {n_strict_patients}",
        f"Primary paired tumor-normal patients: {n_strict_paired}",
        f"Patients excluded for rectosigmoid/rectal labels: "
        f"{excluded_patients['PID'].nunique()} "
        f"({', '.join(sorted(excluded_patients['PID'].unique()))})",
        f"Primary tumor-patient IL17RB median log2CPM cutoff: {il17rb_median:.6f}",
        f"Primary IL17RB-high patients: {(patient_meta['IL17RB_group'] == 'High').sum()}",
        f"Primary IL17RB-low patients: {(patient_meta['IL17RB_group'] == 'Low').sum()}",
        "",
        "The biological replicate was the patient. Technical libraries were",
        "aggregated before patient-level inference. The full deposited matrix",
        "was processed without additional cell filtering because it represents",
        "the published curated post-QC atlas.",
        "",
        "KEY RESULT TABLES",
        "- 03_IL17RB_celltype_localization_tests.csv",
        "- 03_paired_tumor_normal_epithelial_IL17RB_tests.csv",
        "- 03_tumor_epithelial_IL17RB_MMR_site_tests.csv",
        "- 03_tuft_validation_tests.csv",
        "- 03_IL17RB_high_low_module_tests.csv",
        "",
        "COUNT MATRICES FOR FORMAL DIFFERENTIAL EXPRESSION",
        "- 03_tumor_epithelial_pseudobulk_counts_patient.csv.gz",
        "- 03_normal_epithelial_pseudobulk_counts_patient.csv.gz",
        "- 03_tumor_patient_metadata_and_IL17RB_group.csv",
        "",
            ]

    (LOGDIR / "03_core_reanalysis_report.txt").write_text(
        "\n".join(report_lines), encoding="utf-8"
    )

    elapsed_hours = (time.time() - start_time) / 3600
    print("\nCore reanalysis completed successfully.")
    print(f"Elapsed time: {elapsed_hours:.2f} hours")
    print("Results folder:", OUTDIR)
    print("\nKey output files:")
    for rel in [
        "logs/03_core_reanalysis_report.txt",
        "logs/03_run_manifest.json",
        "tables/03_IL17RB_celltype_localization_tests.csv",
        "tables/03_paired_tumor_normal_epithelial_IL17RB_tests.csv",
        "tables/03_tumor_epithelial_IL17RB_MMR_site_tests.csv",
        "tables/03_tuft_validation_tests.csv",
        "tables/03_IL17RB_high_low_module_tests.csv",
        "tables/03_tumor_patient_metadata_and_IL17RB_group.csv",
    ]:
        print(" -", OUTDIR / rel)

    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as exc:
        print(f"\n[ERROR] {type(exc).__name__}: {exc}", file=sys.stderr)
        raise
