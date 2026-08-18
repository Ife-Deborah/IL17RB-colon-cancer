# -*- coding: utf-8 -*-
"""
04_continuous_IL17RB_module_analysis.py

Assess each predefined patient-level epithelial-state module against continuous
IL17RB expression, without reopening or reprocessing the full single-cell H5.

Primary association:
    Spearman rank correlation between continuous IL17RB log2(CPM + 1) and each
    module score, with Benjamini-Hochberg correction across the six modules.

Sensitivity models:
    1) Unadjusted OLS with HC3 robust standard errors.
    2) Covariate-adjusted OLS with HC3 robust standard errors, using available:
         - patient-level MMR status
         - tumor side
         - fraction of epithelial counts from SC3Pv3 chemistry
       The adjusted model is:
         module_score ~ IL17RB_log2CPM + MMRStatus + site + fraction_v3

Outputs:
    results_sc_revision/tables/
        04_continuous_IL17RB_module_associations.csv
        04_continuous_IL17RB_all_model_coefficients.csv
        04_continuous_IL17RB_analysis_dataset.csv

    results_sc_revision/figures/
        Figure_SC6_continuous_IL17RB_module_associations.png

    results_sc_revision/logs/
        04_continuous_IL17RB_module_report.txt
        04_continuous_IL17RB_run_manifest.json

Run in Anaconda Prompt from the GSE178341_revision folder:
    conda activate il17rb_sc
    python 04_continuous_IL17RB_module_analysis.py
"""

from __future__ import annotations

import json
import platform
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy
from scipy.stats import spearmanr
import statsmodels
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests


# ---------------------------------------------------------------------
# Paths and configuration
# ---------------------------------------------------------------------
BASE = Path.cwd()
OUTDIR = BASE / "results_sc_revision"
TABLEDIR = OUTDIR / "tables"
FIGDIR = OUTDIR / "figures"
LOGDIR = OUTDIR / "logs"

MODULE_PATH = TABLEDIR / "03_tumor_patient_epithelial_module_scores.csv"
PATIENT_META_PATH = TABLEDIR / "03_tumor_patient_metadata_and_IL17RB_group.csv"

RANDOM_SEED = 20260801
MIN_COMPLETE_N = 20

MODULES = [
    "Tuft",
    "Epithelial_differentiation",
    "Proliferation",
    "EMT_mesenchymal",
    "Interferon_response",
    "Inflammatory_chemokine",
]

DISPLAY_NAMES = {
    "Tuft": "Tuft",
    "Epithelial_differentiation": "Epithelial differentiation",
    "Proliferation": "Proliferation",
    "EMT_mesenchymal": "EMT/mesenchymal",
    "Interferon_response": "Interferon response",
    "Inflammatory_chemokine": "Inflammatory/chemokine",
}


# ---------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------
def require(path: Path) -> Path:
    if not path.exists():
        raise FileNotFoundError(
            f"Required file not found:\n{path}\n"
            "Confirm that 03_core_singlecell_reanalysis.py completed and that "
            "you are running this script from the GSE178341_revision folder."
        )
    return path


def normalize_pid_column(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()
    if "PID" not in df.columns:
        first = df.columns[0]
        df = df.rename(columns={first: "PID"})
    df["PID"] = df["PID"].astype(str)
    return df


def bh_adjust(values: pd.Series) -> pd.Series:
    output = pd.Series(np.nan, index=values.index, dtype=float)
    mask = values.notna()
    if mask.any():
        output.loc[mask] = multipletests(
            values.loc[mask].astype(float),
            method="fdr_bh",
        )[1]
    return output


def clean_binary(series: pd.Series, positive: str) -> pd.Series:
    """
    Encode a two-level variable as 0/1, using `positive` as 1.
    Unexpected or missing levels become NaN.
    """
    s = series.astype("string").str.strip()
    levels = [x for x in s.dropna().unique().tolist() if x != ""]
    if positive not in levels:
        return pd.Series(np.nan, index=series.index, dtype=float)

    other = [x for x in levels if x != positive]
    if len(other) != 1:
        return pd.Series(np.nan, index=series.index, dtype=float)

    return s.map({other[0]: 0.0, positive: 1.0}).astype(float)


def standardized_beta(x: pd.Series, y: pd.Series) -> float:
    x_sd = x.std(ddof=1)
    y_sd = y.std(ddof=1)
    if not np.isfinite(x_sd) or not np.isfinite(y_sd) or x_sd == 0 or y_sd == 0:
        return np.nan
    return float((x_sd / y_sd))


def fit_hc3_ols(
    data: pd.DataFrame,
    outcome: str,
    predictors: list[str],
) -> tuple[object, pd.DataFrame]:
    cols = [outcome] + predictors
    work = data[cols].dropna().copy()

    if len(work) < max(MIN_COMPLETE_N, len(predictors) + 5):
        raise ValueError(
            f"Insufficient complete observations for {outcome}: "
            f"n={len(work)}, predictors={predictors}"
        )

    x = sm.add_constant(work[predictors].astype(float), has_constant="add")
    y = work[outcome].astype(float)
    model = sm.OLS(y, x).fit(cov_type="HC3")

    coef = pd.DataFrame(
        {
            "term": model.params.index,
            "estimate": model.params.to_numpy(),
            "robust_se_HC3": model.bse.to_numpy(),
            "ci95_low": model.conf_int().iloc[:, 0].to_numpy(),
            "ci95_high": model.conf_int().iloc[:, 1].to_numpy(),
            "p_value": model.pvalues.to_numpy(),
        }
    )
    coef["n"] = int(model.nobs)
    coef["r_squared"] = float(model.rsquared)
    coef["adjusted_r_squared"] = float(model.rsquared_adj)
    return model, coef


def prediction_band(
    x: np.ndarray,
    y: np.ndarray,
    grid: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    design = sm.add_constant(x, has_constant="add")
    model = sm.OLS(y, design).fit()
    pred_design = sm.add_constant(grid, has_constant="add")
    frame = model.get_prediction(pred_design).summary_frame(alpha=0.05)
    return (
        frame["mean"].to_numpy(),
        frame["mean_ci_lower"].to_numpy(),
        frame["mean_ci_upper"].to_numpy(),
    )


# ---------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------
def main() -> int:
    TABLEDIR.mkdir(parents=True, exist_ok=True)
    FIGDIR.mkdir(parents=True, exist_ok=True)
    LOGDIR.mkdir(parents=True, exist_ok=True)
    np.random.seed(RANDOM_SEED)

    print("[1/5] Reading patient-level module and metadata tables...")
    modules = normalize_pid_column(pd.read_csv(require(MODULE_PATH)))
    patient_meta = normalize_pid_column(pd.read_csv(require(PATIENT_META_PATH)))

    required_module_cols = {"PID", "IL17RB_log2CPM", *MODULES}
    missing = sorted(required_module_cols - set(modules.columns))
    if missing:
        raise KeyError(
            "The module-score table is missing required columns: "
            + ", ".join(missing)
        )

    keep_meta = [
        col for col in [
            "PID", "MMRStatus", "site", "chemistry", "fraction_v3",
            "tumor_epithelial_cells", "tumor_library_size"
        ]
        if col in patient_meta.columns
    ]

    merged = modules.merge(
        patient_meta[keep_meta].drop_duplicates("PID"),
        on="PID",
        how="left",
        suffixes=("", "_meta"),
    )

    # Use metadata versions if duplicate columns were introduced.
    for col in ["MMRStatus", "site", "chemistry"]:
        meta_col = f"{col}_meta"
        if meta_col in merged.columns:
            if col not in merged.columns:
                merged[col] = merged[meta_col]
            else:
                merged[col] = merged[col].fillna(merged[meta_col])
            merged = merged.drop(columns=[meta_col])

    # Binary encodings for adjusted model.
    if "MMRStatus" in merged.columns:
        merged["MMRd_indicator"] = clean_binary(
            merged["MMRStatus"], positive="MMRd"
        )
    if "site" in merged.columns:
        merged["right_site_indicator"] = clean_binary(
            merged["site"], positive="right"
        )

    # fraction_v3 should be available in the patient metadata. If not, derive a
    # coarse chemistry indicator only as a fallback.
    if "fraction_v3" not in merged.columns:
        merged["fraction_v3"] = np.nan
        if "chemistry" in merged.columns:
            chem = merged["chemistry"].astype("string").str.strip()
            merged.loc[chem.eq("SC3Pv2"), "fraction_v3"] = 0.0
            merged.loc[chem.eq("SC3Pv3"), "fraction_v3"] = 1.0
            # Mixed remains missing because its true fraction is unknown.

    merged.to_csv(
        TABLEDIR / "04_continuous_IL17RB_analysis_dataset.csv",
        index=False,
    )

    print("[2/5] Computing Spearman and robust linear-model associations...")
    summary_rows = []
    all_coef_rows = []

    available_adjusters = [
        col for col in [
            "MMRd_indicator",
            "right_site_indicator",
            "fraction_v3",
        ]
        if col in merged.columns and merged[col].notna().sum() >= MIN_COMPLETE_N
    ]

    for module in MODULES:
        work = merged[["PID", "IL17RB_log2CPM", module] + available_adjusters].copy()
        pair = work[["IL17RB_log2CPM", module]].dropna()

        if len(pair) < MIN_COMPLETE_N:
            raise ValueError(
                f"Only {len(pair)} complete observations for {module}; "
                f"at least {MIN_COMPLETE_N} are required."
            )

        rho, spearman_p = spearmanr(
            pair["IL17RB_log2CPM"],
            pair[module],
            nan_policy="omit",
        )

        unadjusted_model, unadjusted_coef = fit_hc3_ols(
            work,
            outcome=module,
            predictors=["IL17RB_log2CPM"],
        )
        unadjusted_coef.insert(0, "module", module)
        unadjusted_coef.insert(1, "model", "Unadjusted_HC3")
        all_coef_rows.append(unadjusted_coef)

        adjusted_predictors = ["IL17RB_log2CPM"] + available_adjusters
        adjusted_model, adjusted_coef = fit_hc3_ols(
            work,
            outcome=module,
            predictors=adjusted_predictors,
        )
        adjusted_coef.insert(0, "module", module)
        adjusted_coef.insert(1, "model", "Adjusted_HC3")
        all_coef_rows.append(adjusted_coef)

        unadj_il17 = unadjusted_coef.loc[
            unadjusted_coef["term"].eq("IL17RB_log2CPM")
        ].iloc[0]
        adj_il17 = adjusted_coef.loc[
            adjusted_coef["term"].eq("IL17RB_log2CPM")
        ].iloc[0]

        x_complete = work.loc[
            work[["IL17RB_log2CPM", module]].notna().all(axis=1),
            "IL17RB_log2CPM",
        ].astype(float)
        y_complete = work.loc[
            work[["IL17RB_log2CPM", module]].notna().all(axis=1),
            module,
        ].astype(float)

        std_factor = standardized_beta(x_complete, y_complete)

        summary_rows.append(
            {
                "module": module,
                "display_name": DISPLAY_NAMES[module],
                "n_spearman": int(len(pair)),
                "spearman_rho": float(rho),
                "spearman_p": float(spearman_p),
                "unadjusted_n": int(unadjusted_model.nobs),
                "unadjusted_slope_per_1_log2CPM": float(unadj_il17["estimate"]),
                "unadjusted_standardized_beta": (
                    float(unadj_il17["estimate"] * std_factor)
                    if np.isfinite(std_factor) else np.nan
                ),
                "unadjusted_HC3_SE": float(unadj_il17["robust_se_HC3"]),
                "unadjusted_ci95_low": float(unadj_il17["ci95_low"]),
                "unadjusted_ci95_high": float(unadj_il17["ci95_high"]),
                "unadjusted_p": float(unadj_il17["p_value"]),
                "unadjusted_r_squared": float(unadjusted_model.rsquared),
                "adjusted_n": int(adjusted_model.nobs),
                "adjusters": ";".join(available_adjusters),
                "adjusted_slope_per_1_log2CPM": float(adj_il17["estimate"]),
                "adjusted_standardized_beta": (
                    float(adj_il17["estimate"] * std_factor)
                    if np.isfinite(std_factor) else np.nan
                ),
                "adjusted_HC3_SE": float(adj_il17["robust_se_HC3"]),
                "adjusted_ci95_low": float(adj_il17["ci95_low"]),
                "adjusted_ci95_high": float(adj_il17["ci95_high"]),
                "adjusted_p": float(adj_il17["p_value"]),
                "adjusted_r_squared": float(adjusted_model.rsquared),
            }
        )

    summary = pd.DataFrame(summary_rows)
    summary["spearman_q_BH"] = bh_adjust(summary["spearman_p"])
    summary["unadjusted_q_BH"] = bh_adjust(summary["unadjusted_p"])
    summary["adjusted_q_BH"] = bh_adjust(summary["adjusted_p"])

    summary = summary[
        [
            "module", "display_name",
            "n_spearman", "spearman_rho", "spearman_p", "spearman_q_BH",
            "unadjusted_n", "unadjusted_slope_per_1_log2CPM",
            "unadjusted_standardized_beta", "unadjusted_HC3_SE",
            "unadjusted_ci95_low", "unadjusted_ci95_high",
            "unadjusted_p", "unadjusted_q_BH", "unadjusted_r_squared",
            "adjusted_n", "adjusters", "adjusted_slope_per_1_log2CPM",
            "adjusted_standardized_beta", "adjusted_HC3_SE",
            "adjusted_ci95_low", "adjusted_ci95_high",
            "adjusted_p", "adjusted_q_BH", "adjusted_r_squared",
        ]
    ]

    summary.to_csv(
        TABLEDIR / "04_continuous_IL17RB_module_associations.csv",
        index=False,
    )

    all_coefficients = pd.concat(all_coef_rows, ignore_index=True)
    all_coefficients.to_csv(
        TABLEDIR / "04_continuous_IL17RB_all_model_coefficients.csv",
        index=False,
    )

    print("[3/5] Creating continuous-association figure...")
    fig, axes = plt.subplots(2, 3, figsize=(12, 8), constrained_layout=True)
    axes = axes.ravel()

    for ax, module in zip(axes, MODULES):
        work = merged[["IL17RB_log2CPM", module]].dropna().astype(float)
        x = work["IL17RB_log2CPM"].to_numpy()
        y = work[module].to_numpy()

        ax.scatter(x, y, s=24, alpha=0.75)

        grid = np.linspace(float(x.min()), float(x.max()), 200)
        mean, low, high = prediction_band(x, y, grid)
        ax.plot(grid, mean, linewidth=1.5)
        ax.fill_between(grid, low, high, alpha=0.18)

        row = summary.loc[summary["module"].eq(module)].iloc[0]
        annotation = (
            f"Spearman ρ = {row['spearman_rho']:.2f}\n"
            f"BH q = {row['spearman_q_BH']:.3g}\n"
            f"Adjusted β = {row['adjusted_slope_per_1_log2CPM']:.2f}\n"
            f"Adjusted q = {row['adjusted_q_BH']:.3g}"
        )
        ax.text(
            0.03, 0.97, annotation,
            transform=ax.transAxes,
            va="top",
            ha="left",
            fontsize=9,
        )

        ax.set_title(DISPLAY_NAMES[module])
        ax.set_xlabel("IL17RB log2(CPM + 1)")
        ax.set_ylabel("Module score")

    fig.suptitle(
        "Continuous patient-level associations between IL17RB and epithelial-state modules"
    )
    fig.savefig(
        FIGDIR / "Figure_SC6_continuous_IL17RB_module_associations.png",
        dpi=300,
        bbox_inches="tight",
    )
    plt.close(fig)

    print("[4/5] Writing report and run manifest...")
    significant_spearman = summary.loc[
        summary["spearman_q_BH"] < 0.05,
        ["display_name", "spearman_rho", "spearman_q_BH"],
    ]
    significant_adjusted = summary.loc[
        summary["adjusted_q_BH"] < 0.05,
        [
            "display_name",
            "adjusted_slope_per_1_log2CPM",
            "adjusted_ci95_low",
            "adjusted_ci95_high",
            "adjusted_q_BH",
        ],
    ]

    report = [
        "CONTINUOUS IL17RB–EPITHELIAL MODULE ASSOCIATION ANALYSIS",
        "=" * 64,
        "",
        f"Patients available in analysis dataset: {merged['PID'].nunique()}",
        "Primary test: Spearman rank correlation.",
        "Sensitivity model: OLS with HC3 robust standard errors.",
        f"Adjusted covariates used: {', '.join(available_adjusters) if available_adjusters else 'none'}",
        "Multiplicity correction: Benjamini-Hochberg across six modules,",
        "applied separately to Spearman, unadjusted OLS, and adjusted OLS tests.",
        "",
        "BH-SIGNIFICANT SPEARMAN ASSOCIATIONS",
    ]

    if significant_spearman.empty:
        report.append("- None")
    else:
        for _, row in significant_spearman.iterrows():
            report.append(
                f"- {row['display_name']}: rho={row['spearman_rho']:.4f}, "
                f"q={row['spearman_q_BH']:.6g}"
            )

    report += ["", "BH-SIGNIFICANT ADJUSTED OLS ASSOCIATIONS"]
    if significant_adjusted.empty:
        report.append("- None")
    else:
        for _, row in significant_adjusted.iterrows():
            report.append(
                f"- {row['display_name']}: slope="
                f"{row['adjusted_slope_per_1_log2CPM']:.4f}, "
                f"95% CI {row['adjusted_ci95_low']:.4f} to "
                f"{row['adjusted_ci95_high']:.4f}, "
                f"q={row['adjusted_q_BH']:.6g}"
            )

    report += [
        "",
        "ANALYSIS NOTES",
	"- Statistical significance is assessed using BH-adjusted",
	"  P values with a threshold of 0.05.",
	"- Non-significant associations are reported as such without",
	"  implying evidence for an absence of biological effects.",
	"",
	"",
        "",
        "OUTPUTS",
        "- 04_continuous_IL17RB_module_associations.csv",
        "- 04_continuous_IL17RB_all_model_coefficients.csv",
        "- 04_continuous_IL17RB_analysis_dataset.csv",
        "- Figure_SC6_continuous_IL17RB_module_associations.png",
    ]

    (LOGDIR / "04_continuous_IL17RB_module_report.txt").write_text(
        "\n".join(report),
        encoding="utf-8",
    )

    manifest = {
        "script": Path(__file__).name,
        "random_seed": RANDOM_SEED,
        "minimum_complete_n": MIN_COMPLETE_N,
        "modules": MODULES,
        "primary_test": "Spearman rank correlation",
        "sensitivity_models": [
            "Unadjusted OLS with HC3 robust standard errors",
            "Adjusted OLS with HC3 robust standard errors",
        ],
        "adjusted_covariates_used": available_adjusters,
        "multiplicity": (
            "Benjamini-Hochberg correction across six modules, separately "
            "within each statistical family"
        ),
        "software": {
            "python": sys.version,
            "platform": platform.platform(),
            "numpy": np.__version__,
            "pandas": pd.__version__,
            "scipy": scipy.__version__,
            "statsmodels": statsmodels.__version__,
            "matplotlib": matplotlib.__version__,
        },
    }

    with (
        LOGDIR / "04_continuous_IL17RB_run_manifest.json"
    ).open("w", encoding="utf-8") as fh:
        json.dump(manifest, fh, indent=2)

    print("[5/5] Completed successfully.")
    print("Upload these outputs:")
    for path in [
        TABLEDIR / "04_continuous_IL17RB_module_associations.csv",
        LOGDIR / "04_continuous_IL17RB_module_report.txt",
        LOGDIR / "04_continuous_IL17RB_run_manifest.json",
        FIGDIR / "Figure_SC6_continuous_IL17RB_module_associations.png",
    ]:
        print(" -", path)

    print("\nThe H5 matrix was not reopened or reprocessed.")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as exc:
        print(f"\n[ERROR] {type(exc).__name__}: {exc}", file=sys.stderr)
        raise
