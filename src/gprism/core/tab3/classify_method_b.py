"""
classify_method_b.py - Classification Method B (Circular) for Tab3

This module implements Classification Method B for the Global Dynamics Map.
It partitions the (avg_rate, acceleration) plane using an IQR-scaled distance
boundary around the origin (weak trend ellipse) and two pairs of oblique
borderlines (transient and linear boundaries) defined by three thresholds:

  1. Bottom percentile of IQR-scaled distance from origin (d_scaled) → Small d_scaled: Weak Trend
  2. Top percentile of Shape ratio R = |a| / |avg_rate| → Large R: Transient increase or decrease
  3. Bottom percentile of Shape ratio R = |a| / |avg_rate| → Small R: Linear increase or decrease


Functions
---------
compute_iqr_and_distance
    One-time precomputation of IQR values and per-gene scaled distance.
assign_dynamic_class_method_b
    Threshold-dependent 9-class classification (re-run when thresholds change interactively).
"""

import numpy as np
import pandas as pd


def compute_iqr_and_distance(
    avg_rate: np.ndarray,
    acceleration: np.ndarray,
) -> tuple[float, float, np.ndarray]:
    """Compute IQR-scaled distance from the origin for every gene.

    The distance uses interquartile ranges (IQR) of ``avg_rate`` and
    ``acceleration`` across **all** genes (signed values) so that the two
    axes, which differ by several orders of magnitude, contribute equally.

    This function is threshold-independent and should be called **once**
    after the quadratic fitting is complete.

    Parameters
    ----------
    avg_rate : np.ndarray, shape (n_genes,)
        Average rate of change \\overline{f'_j} for each gene (signed).
    acceleration : np.ndarray, shape (n_genes,)
        Quadratic coefficient a_j for each gene (signed).

    Returns
    -------
    iqr_avg_rate : float
        IQR of ``avg_rate`` (Q75 − Q25).
    iqr_a : float
        IQR of ``acceleration`` (Q75 − Q25).
    d_scaled : np.ndarray, shape (n_genes,)
        IQR-scaled Euclidean distance from the origin for each gene:
        ``sqrt((avg_rate / iqr_avg_rate)^2 + (acceleration / iqr_a)^2)``.

    Raises
    ------
    ValueError
        If ``iqr_avg_rate == 0`` or ``iqr_a == 0``, meaning the data has no
        spread on one axis and Method B cannot be applied.
    """
    avg_rate_arr = np.asarray(avg_rate, dtype=np.float64)
    a = np.asarray(acceleration, dtype=np.float64)

    # IQR computed on signed values over the entire dataset
    iqr_avg_rate = float(np.percentile(avg_rate_arr, 75) - np.percentile(avg_rate_arr, 25))
    iqr_a = float(np.percentile(a, 75) - np.percentile(a, 25))

    if iqr_avg_rate == 0.0:
        raise ValueError("IQR of avg_rate is zero. Classification Method B cannot be applied.")
    if iqr_a == 0.0:
        raise ValueError("IQR of acceleration is zero. Classification Method B cannot be applied.")

    d_scaled = np.sqrt((avg_rate_arr / iqr_avg_rate) ** 2 + (a / iqr_a) ** 2)
    return iqr_avg_rate, iqr_a, d_scaled


def assign_dynamic_class_method_b(
    dynamic_df: pd.DataFrame,
    d_scaled: np.ndarray,
    iqr_avg_rate: float,
    iqr_a: float,
    p_weak: float = 50.0,
    p_transient: float = 90.0,
    p_linear: float = 10.0,
) -> pd.DataFrame:
    """Classify genes into 9 dynamic classes using Method B (Circular).

    The algorithm:
      Step 2 — Genes with d_scaled ≤ P_weak-th percentile → Weak Trend.
      Step 3 — Among non-weak genes with |avg_rate| > 0, compute
               R = |a| / |avg_rate| and derive R_transient, R_linear
               from P_transient-th and P_linear-th percentiles of R.
      Step 4 — Classify each non-weak gene by R vs thresholds and signs.

    Parameters
    ----------
    dynamic_df : pd.DataFrame
        DataFrame with at least columns ``"avg_rate"`` and ``"a"``.
    d_scaled : np.ndarray, shape (n_genes,)
        Pre-computed IQR-scaled distances (from ``compute_iqr_and_distance``).
    iqr_avg_rate : float
        IQR of avg_rate (from ``compute_iqr_and_distance``).
    iqr_a : float
        IQR of acceleration (from ``compute_iqr_and_distance``).
    p_weak : float
        Bottom percentile of ``d_scaled`` for Weak Trend (1–100, default 50).
    p_transient : float
        Top percentile of R for transient classification (0–100, default 90).
    p_linear : float
        Bottom percentile of R for linear classification (0–100, default 10).

    Returns
    -------
    pd.DataFrame
        Copy of input with columns updated/added:
        - ``dynamic_class`` : 9-class label string
        - ``iqr_scaled_distance`` : per-gene d_scaled
        - ``shape_ratio_R`` : |a| / |avg_rate| (NaN when avg_rate == 0)
        - ``atan2_a_avg_rate`` : atan2(a, avg_rate) (NaN when both are 0)
        - ``r_transient`` : the R_transient threshold used (scalar, same for all rows)
        - ``r_linear`` : the R_linear threshold used (scalar, same for all rows)
        - ``d_threshold`` : the d_threshold used (scalar, same for all rows)
    """
    df = dynamic_df.copy()
    avg_rate = df["avg_rate"].to_numpy(dtype=np.float64)
    a = df["a"].to_numpy(dtype=np.float64)
    n = len(avg_rate)

    # --- Step 2: Classify Weak Trend ---
    d_threshold = float(np.percentile(d_scaled, p_weak))
    weak_mask = d_scaled <= d_threshold

    classes = np.full(n, "weak_trend", dtype=object)

    # --- Step 3: Compute Shape Ratio percentiles on significant set ---
    abs_avg_rate = np.abs(avg_rate)
    significant_mask = (~weak_mask) & (abs_avg_rate > 0)
    r_transient_val = 0.0
    r_linear_val = 0.0

    if np.any(significant_mask):
        r_sig = np.abs(a[significant_mask]) / abs_avg_rate[significant_mask]
        r_transient_val = float(np.percentile(r_sig, p_transient))
        r_linear_val = float(np.percentile(r_sig, p_linear))

    # --- Step 4: Classify non-weak genes ---
    for j in range(n):
        if weak_mask[j]:
            continue

        if abs_avg_rate[j] == 0.0:
            # avg_rate is zero but gene is not weak → nonzero acceleration
            # a < 0 → Transient Increase (peak); a ≥ 0 → Transient Decrease (valley)
            classes[j] = "transient_increase" if a[j] < 0 else "transient_decrease"
            continue

        r_j = abs(a[j]) / abs_avg_rate[j]

        if r_j > r_transient_val:
            classes[j] = "transient_increase" if a[j] < 0 else "transient_decrease"
        elif r_j < r_linear_val:
            classes[j] = "linear_increase" if avg_rate[j] > 0 else "linear_decrease"
        else:
            if avg_rate[j] > 0:
                classes[j] = "accelerated_increase" if a[j] > 0 else "decelerated_increase"
            else:
                classes[j] = "accelerated_decrease" if a[j] < 0 else "decelerated_decrease"

    df["dynamic_class"] = classes

    # --- Supplementary columns for CSV export ---
    df["iqr_scaled_distance"] = d_scaled

    shape_r = np.full(n, np.nan)
    nonzero_avg_rate = abs_avg_rate > 0
    shape_r[nonzero_avg_rate] = np.abs(a[nonzero_avg_rate]) / abs_avg_rate[nonzero_avg_rate]
    df["shape_ratio_R"] = shape_r

    atan2_vals = np.full(n, np.nan)
    both_nonzero = (avg_rate != 0) | (a != 0)
    atan2_vals[both_nonzero] = np.arctan2(a[both_nonzero], avg_rate[both_nonzero])
    df["atan2_a_avg_rate"] = atan2_vals

    # Store thresholds as scalar columns for reference
    df["r_transient"] = r_transient_val
    df["r_linear"] = r_linear_val
    df["d_threshold"] = d_threshold

    return df
