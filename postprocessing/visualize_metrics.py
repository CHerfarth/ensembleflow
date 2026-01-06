#!/usr/bin/env python3
import argparse
import os
import sys
from typing import List

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform
from sklearn.metrics import average_precision_score


def _to_binary(series: pd.Series) -> pd.Series:
    if pd.api.types.is_bool_dtype(series):
        return series.astype(int)
    if pd.api.types.is_numeric_dtype(series):
        return series.astype(float).round().astype(int)
    lower = series.astype(str).str.strip().str.lower()
    mapping = {
        "1": 1,
        "0": 0,
        "true": 1,
        "false": 0,
        "True": 1,
        "False": 0,
        "yes": 1,
        "no": 0,
        "y": 1,
        "n": 0,
        "t": 1,
        "f": 0,
    }
    return lower.map(mapping)


def best_ap_and_direction(y, vals):
    vals = np.asarray(vals)
    y = np.asarray(y)
    vals = (
        pd.to_numeric(vals, errors="coerce")
        if vals.dtype.kind in {"O", "U", "S"}
        else vals
    )
    vals = np.nan_to_num(vals)
    if not (np.any(y == 1) and np.any(y == 0)):
        print(
            "Warning: Only one class present in y_true. Cannot compute average precision.",
        )
        return np.nan, None

    try:
        ap_high = average_precision_score(y, vals)
        ap_low = average_precision_score(y, -vals)
    except ValueError:
        return np.nan, None
    if (not np.isnan(ap_high) and ap_high >= ap_low) or np.isnan(ap_low):
        return ap_high, False  # Higher is better
    return ap_low, True  # Lower is better


def compute_overall_ap(
    df: pd.DataFrame, label_col: str, metric_cols: List[str],
) -> pd.DataFrame:
    rows = []
    y = _to_binary(df[label_col])
    df = df[y.notna()].copy()
    y = y.loc[df.index].astype(int)
    for col in metric_cols:
        ap, _direction = best_ap_and_direction(
            y.to_numpy(), df[col].astype(float).to_numpy(),
        )
        rows.append({"metric": col, "average_precision": ap, "direction": _direction})
    res = pd.DataFrame(rows)
    if not res.empty:
        res = res.sort_values(
            by="average_precision", ascending=False, na_position="last",
        )
    return res


def compute_ap_by_target(
    df: pd.DataFrame, label_col: str, target_col: str, metric_cols: List[str],
) -> pd.DataFrame:
    rows = []
    for target, sub in df.groupby(target_col, dropna=False):
        y = _to_binary(sub[label_col])
        sub = sub[y.notna()].copy()
        y = y.loc[sub.index].astype(int)
        for col in metric_cols:
            ap, direction = best_ap_and_direction(y.to_numpy(), sub[col].to_numpy())
            rows.append(
                {
                    "target_id": target,
                    "metric": col,
                    "average_precision": ap,
                    "direction": direction,
                },
            )
    res = pd.DataFrame(rows)
    if not res.empty:
        res = res.sort_values(
            by=["target_id", "average_precision"],
            ascending=[True, False],
            na_position="last",
        )
    # Calculate median and standard deviation of AP for each metric across targets
    metric_stats = (
        res.groupby("metric")["average_precision"].agg(["median", "std"]).reset_index()
    )
    metric_stats = metric_stats.rename(columns={"median": "median_ap", "std": "std_ap"})
    metric_stats = metric_stats.sort_values(by="median_ap", ascending=False)
    return metric_stats


def get_correlation(df: pd.DataFrame, metric_cols: List[str]) -> pd.DataFrame:
    corr = df[metric_cols].corr(method="pearson")
    return corr


def cluster_metrics_by_correlation(corr: pd.DataFrame, threshold=0.5) -> pd.DataFrame:
    """Cluster metrics based on correlation matrix"""
    if corr.empty or corr.shape[0] < 2:
        return pd.DataFrame(columns=["metric", "cluster"])

    # Work on a copy so we don't mutate the original
    corr_clean = corr.copy().astype(float)
    corr_clean = corr_clean.replace([np.inf, -np.inf], np.nan)

    # Drop rows/columns that still contain NaN after replacement
    corr_clean = corr_clean.dropna(axis=0, how="any")
    corr_clean = corr_clean.dropna(axis=1, how="any")

    # Ensure we keep a symmetric matrix with shared labels
    common = corr_clean.index.intersection(corr_clean.columns)
    corr_clean = corr_clean.loc[common, common]
    if corr_clean.shape[0] < 2:
        return pd.DataFrame(columns=["metric", "cluster"])

    # Convert correlation to distance (1 - |correlation|)
    dist = 1 - corr_clean.abs()
    np.fill_diagonal(dist.values, 0.0)

    # Drop any metrics that still cause non-finite values
    finite_mask = np.isfinite(dist.values).all(axis=0)
    if not finite_mask.all():
        keep = corr_clean.columns[finite_mask]
        corr_clean = corr_clean.loc[keep, keep]
        if corr_clean.shape[0] < 2:
            return pd.DataFrame(columns=["metric", "cluster"])
        dist = 1 - corr_clean.abs()
        np.fill_diagonal(dist.values, 0.0)

    condensed = squareform(dist.values)

    # Hierarchical clustering
    linkage_matrix = linkage(condensed, method="average")

    # Cut tree at threshold (e.g., 0.5 distance = corr >= 0.5 grouped together)
    clusters = fcluster(linkage_matrix, t=threshold, criterion="distance")

    cluster_assignments = pd.DataFrame(
        {"metric": corr_clean.columns, "cluster": clusters},
    ).sort_values("cluster")

    return cluster_assignments


def sort_clusters_by_best_ap(
    cluster_assignments: pd.DataFrame, ap_results: pd.DataFrame,
) -> pd.DataFrame:
    """Sort clusters by the best average precision within each cluster"""
    cluster_scores = []

    for cluster_id in cluster_assignments["cluster"].unique():
        # Get metrics in this cluster
        cluster_metrics = cluster_assignments[
            cluster_assignments["cluster"] == cluster_id
        ]["metric"].tolist()

        # Find best AP score among metrics in this cluster
        cluster_aps = ap_results[ap_results["metric"].isin(cluster_metrics)][
            "average_precision"
        ]
        cluster_aps = cluster_aps.dropna()

        if len(cluster_aps) > 0:
            best_ap = cluster_aps.max()
            best_metric = ap_results[
                ap_results["metric"].isin(cluster_metrics)
                & (ap_results["average_precision"] == best_ap)
            ]["metric"].iloc[0]
        else:
            best_ap = 0.0
            best_metric = cluster_metrics[0] if cluster_metrics else "unknown"

        cluster_scores.append(
            {
                "cluster_id": cluster_id,
                "best_ap": best_ap,
                "best_metric": best_metric,
                "n_metrics": len(cluster_metrics),
                "metrics": cluster_metrics,
            },
        )

    # Sort by best AP score (descending)
    cluster_scores_df = pd.DataFrame(cluster_scores)
    cluster_scores_df = cluster_scores_df.sort_values(
        "best_ap", ascending=False,
    ).reset_index(drop=True)
    cluster_scores_df["rank"] = range(1, len(cluster_scores_df) + 1)

    return cluster_scores_df


def visualize_sorted_clusters(
    cluster_scores: pd.DataFrame,
    corr_matrix: pd.DataFrame,
    ap_results: pd.DataFrame,
    outdir: str,
):
    """Create visualization of clusters sorted by best AP"""
    fig, axes = plt.subplots(2, 2, figsize=(16, 12))
    fig.suptitle("Metric Clustering Analysis (Sorted by Best AP)", fontsize=16)

    # 1. Bar plot of cluster performance
    axes[0, 0].bar(
        range(len(cluster_scores)),
        cluster_scores["best_ap"],
        color=plt.cm.viridis(np.linspace(0, 1, len(cluster_scores))),
    )
    axes[0, 0].set_title("Best Average Precision by Cluster (Sorted)")
    axes[0, 0].set_xlabel("Cluster Rank")
    axes[0, 0].set_ylabel("Best Average Precision")
    axes[0, 0].set_xticks(range(len(cluster_scores)))
    axes[0, 0].set_xticklabels(
        [f"C{row['rank']}" for _, row in cluster_scores.iterrows()],
    )

    # Add value labels on bars
    for i, (_, row) in enumerate(cluster_scores.iterrows()):
        height = row["best_ap"]
        if not np.isnan(height):
            axes[0, 0].text(
                i, height + 0.01, f"{height:.3f}", ha="center", va="bottom", fontsize=8,
            )

    # 2. Reordered correlation matrix with AP labels
    metric_order = []
    for _, row in cluster_scores.iterrows():
        metric_order.extend(row["metrics"])

    # Create metric labels - AP values only on y-axis
    ap_dict = dict(zip(ap_results["metric"], ap_results["average_precision"]))
    x_labels = metric_order  # Just metric names for x-axis
    y_labels = []
    for metric in metric_order:
        ap_value = ap_dict.get(metric, np.nan)
        if not np.isnan(ap_value):
            y_labels.append(f"{metric}\n(AP:{ap_value:.3f})")
        else:
            y_labels.append(f"{metric}\n(AP:N/A)")

    reordered_corr = corr_matrix.loc[metric_order, metric_order]
    im = axes[0, 1].imshow(reordered_corr.values, cmap="RdYlBu_r", vmin=-1, vmax=1)
    axes[0, 1].set_title("Correlation Matrix (Reordered by Cluster Rank)")
    axes[0, 1].set_xticks(range(0, len(metric_order), 1))
    axes[0, 1].set_yticks(range(0, len(metric_order), 1))
    axes[0, 1].set_xticklabels(x_labels, rotation=45, ha="right", fontsize=2)
    axes[0, 1].set_yticklabels(y_labels, fontsize=2)
    plt.colorbar(im, ax=axes[0, 1])

    # Add cluster boundaries
    cumsum = 0
    for i, (_, row) in enumerate(cluster_scores.iterrows()):
        if i < len(cluster_scores) - 1:
            cumsum += row["n_metrics"]
            axes[0, 1].axhline(cumsum - 0.5, color="black", linewidth=1)
            axes[0, 1].axvline(cumsum - 0.5, color="black", linewidth=1)

    # 3. Cluster size distribution
    axes[1, 0].pie(
        cluster_scores["n_metrics"],
        labels=[
            f"C{row['rank']} ({row['n_metrics']})"
            for _, row in cluster_scores.iterrows()
        ],
        autopct="%1.1f%%",
        startangle=90,
    )
    axes[1, 0].set_title("Cluster Size Distribution")

    # 4. Summary table
    axes[1, 1].axis("off")
    table_data = []
    for _, row in cluster_scores.head(10).iterrows():  # Show top 10 clusters
        table_data.append(
            [
                f"C{row['rank']}",
                f"{row['best_ap']:.3f}",
                row["n_metrics"],
                row["best_metric"],
            ],
        )

    table = axes[1, 1].table(
        cellText=table_data,
        colLabels=["Cluster", "Best AP", "Size", "Best Metric"],
        cellLoc="center",
        loc="center",
    )
    table.auto_set_font_size(False)
    table.set_fontsize(8)
    table.scale(1, 1.5)
    axes[1, 1].set_title("Top Clusters Summary")

    plt.tight_layout()
    plt.savefig(
        os.path.join(outdir, "sorted_cluster_analysis.png"),
        dpi=300,
        bbox_inches="tight",
    )
    plt.close()


def main(argv: List[str]) -> int:
    p = argparse.ArgumentParser(
        description="Compute average precision (AP) per metric overall and per target.",
    )
    p.add_argument("--csv", required=True, help="Input CSV file path")
    p.add_argument(
        "--outdir",
        default=None,
        help="Output directory (default: input file directory)",
    )
    p.add_argument(
        "--binder-col",
        default="binder",
        help="Name of the label column (default: name)",
    )
    p.add_argument(
        "--binder-id-col",
        default="name",
        help="Name of the binder id column (default: name)",
    )
    p.add_argument(
        "--target-id-col",
        default="target_id",
        help="Name of the target id column (default: target_id)",
    )
    args = p.parse_args(argv)

    # Read in csv
    in_path = args.csv
    if not os.path.isfile(in_path):
        print(f"Input file not found: {in_path}", file=sys.stderr)
        return 2
    outdir = args.outdir or os.path.dirname(os.path.abspath(in_path)) or os.getcwd()
    os.makedirs(outdir, exist_ok=True)
    df = pd.read_csv(in_path)

    # Check for required columns
    required = {args.binder_col, args.target_id_col, args.binder_id_col}
    missing = [c for c in required if c not in df.columns]
    if missing:
        print(f"Missing required columns: {', '.join(missing)}", file=sys.stderr)
        return 2

    of_interest = [
        "tm_score",
        "interface_rmsd",
        "diff_radius_of_gyration",
        "diff_com_distance",
        "contact_score",
    ]

    created_nan_features = []
    nan_feature_map = {}
    missing_of_interest = []
    for col in of_interest:
        if col not in df.columns:
            missing_of_interest.append(col)
            continue
        numeric_col = pd.to_numeric(df[col], errors="coerce")
        col_max = numeric_col.max(skipna=True)
        col_min = numeric_col.min(skipna=True)
        max_name = f"{col}_nan_as_max"
        min_name = f"{col}_nan_as_min"
        df[max_name] = numeric_col.fillna(col_max)
        df[min_name] = numeric_col.fillna(col_min)
        created_nan_features.extend([max_name, min_name])
        nan_feature_map[col] = {"max": max_name, "min": min_name}
    df = df.drop(columns=[c for c in of_interest if c in df.columns])

    if missing_of_interest:
        print(
            f"Warning: of_interest columns not found and skipped: {missing_of_interest}",
            file=sys.stderr,
        )
    if created_nan_features:
        print(f"Created NaN-imputed columns: {created_nan_features}")

    exclude = {args.binder_col, args.target_id_col, args.binder_id_col}
    numeric_cols = df.select_dtypes(include=[np.number]).columns.tolist()
    metric_candidates = [
        c
        for c in numeric_cols
        if c not in exclude and not (c.startswith("boltz") or c.startswith("colab"))
    ]

    if not metric_candidates:
        print("No metric columns found.", file=sys.stderr)
        return 2

    # Print number of NaNs per metric column
    na_counts = df[metric_candidates].isna().sum()
    print("NaN counts per metric column:")
    for col, cnt in na_counts.items():
        print(f"{col}: {cnt}")

    # --- Calculate AP for single metrics first ---
    overall_single = compute_overall_ap(df, args.binder_col, metric_candidates)
    valid_single_metrics = overall_single[overall_single["average_precision"] > 0.10][
        "metric"
    ].tolist()
    print(f"Metrics with AP > 0.15: {valid_single_metrics}")

    # --- Add interaction features (products of pairs of valid metrics) efficiently ---
    print("Getting interaction features...")
    interaction_data = {}
    interaction_features = []
    for i, m1 in enumerate(valid_single_metrics):
        for m2 in valid_single_metrics[i + 1 :]:
            iname = f"{m1} x {m2}"
            v1 = pd.to_numeric(df[m1], errors="coerce").fillna(0)
            v2 = pd.to_numeric(df[m2], errors="coerce").fillna(0)
            inter = v1 * v2
            interaction_data[iname] = inter
            interaction_features.append(iname)
    # Concatenate all interaction features at once
    interaction_df = pd.DataFrame(interaction_data)
    print(interaction_df)
    df = pd.concat([df, interaction_df], axis=1)
    df = df.copy()  # Defragment the DataFrame
    # Combine normal and interaction features
    all_metrics = metric_candidates  # + interaction_features
    print(all_metrics)

    print("Calculating AP for all metrics (including interactions)...")

    # --- Now calculate AP, correlation, clustering, etc. using all_metrics ---
    overall = compute_overall_ap(df, args.binder_col, all_metrics)
    by_target = compute_ap_by_target(
        df, args.binder_col, args.target_id_col, all_metrics,
    )

    # --- Compare NaN-adjusted of_interest metrics against best other metric ---
    if not overall.empty and nan_feature_map:
        comparison_rows = []
        of_interest_summaries = []
        of_interest_metrics = set()

        for col, names in nan_feature_map.items():
            candidates = [names["max"], names["min"]]
            of_interest_metrics.update(candidates)
            subset = overall[overall["metric"].isin(candidates)].dropna(
                subset=["average_precision"],
            )
            if subset.empty:
                continue
            best_idx = subset["average_precision"].idxmax()
            best_row = subset.loc[best_idx]
            comparison_rows.append(
                {
                    "label": col,
                    "metric": best_row["metric"],
                    "average_precision": best_row["average_precision"],
                    "source": "of_interest",
                },
            )
            of_interest_summaries.append(
                f"{col}: {best_row['metric']} (AP={best_row['average_precision']:.3f})",
            )

        non_of_interest = overall[~overall["metric"].isin(of_interest_metrics)].dropna(
            subset=["average_precision"],
        )

        best_other_row = None
        if not non_of_interest.empty:
            best_other_row = non_of_interest.loc[
                non_of_interest["average_precision"].idxmax()
            ]
            comparison_rows.append(
                {
                    "label": f"Best other ({best_other_row['metric']})",
                    "metric": best_other_row["metric"],
                    "average_precision": best_other_row["average_precision"],
                    "source": "other",
                },
            )

        if len(comparison_rows) >= 2 and best_other_row is not None:
            comparison_df = pd.DataFrame(comparison_rows)
            label_order = list(dict.fromkeys(comparison_df["label"].tolist()))
            plt.figure(figsize=(10, 6))
            ax = sns.barplot(
                data=comparison_df,
                x="label",
                y="average_precision",
                palette="Blues_d",
                order=label_order,
            )
            ax.set_ylabel("Average Precision")
            ax.set_xlabel("")
            ax.set_title("AP of of_interest metrics vs best other metric")
            y_max = comparison_df["average_precision"].max()
            ax.set_ylim(0, min(1.0, y_max * 1.1 + 0.02))
            for patch, (_, row) in zip(ax.patches, comparison_df.iterrows()):
                ax.text(
                    patch.get_x() + patch.get_width() / 2,
                    patch.get_height() + 0.01,
                    f"{row['average_precision']:.3f}",
                    ha="center",
                    va="bottom",
                    fontsize=9,
                )

            plt.tight_layout()
            plot_path = os.path.join(outdir, "of_interest_ap_comparison.png")
            plt.savefig(plot_path, dpi=300, bbox_inches="tight")
            plt.close()
            print(
                "Saved of_interest vs other metric AP comparison plot to:",
                plot_path,
            )
            if of_interest_summaries:
                print("Best of_interest metrics:", "; ".join(of_interest_summaries))
            print(
                f"Best other metric: {best_other_row['metric']} "
                f"(AP={best_other_row['average_precision']:.3f})",
            )

    # Filter metrics with AP >= 0.15 for clustering analysis
    single_feat = compute_overall_ap(df, args.binder_col, metric_candidates)
    corr_metrics = get_correlation(df, metric_candidates)
    print("\nFiltering metrics for clustering analysis (AP >= 0.15)...")
    valid_metrics = single_feat[single_feat["average_precision"] >= 0.15][
        "metric"
    ].tolist()
    print(
        f"Using {len(valid_metrics)} out of {len(metric_candidates)} metrics for clustering (including interaction features)",
    )

    if len(valid_metrics) < 2:
        print(
            "Warning: Less than 2 metrics with AP >= 0.15. Skipping clustering analysis.",
        )
        sorted_clusters = pd.DataFrame()
    else:
        # Perform clustering analysis on filtered metrics
        print("Performing metric clustering analysis...")
        filtered_corr_metrics = corr_metrics.loc[valid_metrics, valid_metrics]

        # Remove metrics with NaN or constant values before clustering
        filtered_corr_metrics = filtered_corr_metrics.dropna(axis=0, how="any").dropna(
            axis=1, how="any",
        )
        # Remove constant columns (std == 0)
        constant_metrics = [
            col
            for col in filtered_corr_metrics.columns
            if filtered_corr_metrics[col].std() == 0
        ]
        if constant_metrics:
            print(f"Dropping constant metrics: {constant_metrics}")
            filtered_corr_metrics = filtered_corr_metrics.drop(columns=constant_metrics)
        # Check for negative values in distance matrix
        dist = 1 - filtered_corr_metrics.abs()
        if (dist.values < 0).any():
            print(
                "Warning: Negative values found in distance matrix. Dropping problematic metrics.",
            )
            # Drop metrics causing negatives
            valid = (dist.values >= 0).all(axis=0)
            filtered_corr_metrics = filtered_corr_metrics.loc[:, valid]

        cluster_assignments = cluster_metrics_by_correlation(
            filtered_corr_metrics, threshold=0.5,
        )
        sorted_clusters = sort_clusters_by_best_ap(cluster_assignments, overall)

    # Create visualizations (only if clustering was performed)
    if not sorted_clusters.empty:
        filtered_corr_metrics = corr_metrics.loc[valid_metrics, valid_metrics]
        visualize_sorted_clusters(
            sorted_clusters, filtered_corr_metrics, overall, outdir,
        )

    overall_out = os.path.join(outdir, "ap_overall.csv")
    overall_single_out = os.path.join(outdir, "ap_overall_single.csv")
    by_target_out = os.path.join(outdir, "ap_by_target.csv")
    corr_out = os.path.join(outdir, "correlation.csv")
    cluster_out = os.path.join(outdir, "sorted_clusters.csv")

    overall.to_csv(overall_out, index=False)
    overall_single.to_csv(overall_single_out, index=False)
    by_target.to_csv(by_target_out, index=False)
    corr_metrics.to_csv(corr_out, index=False)
    sorted_clusters.to_csv(cluster_out, index=False)

    if overall.empty:
        print("No valid metrics to evaluate overall.", file=sys.stderr)
    else:
        print("Overall AP saved to:", overall_out)
        print(overall.head(10).to_string(index=False))

        """if not sorted_clusters.empty:
			print("\nCluster Analysis Summary (Sorted by Best AP):")
			for _, row in sorted_clusters.head(10).iterrows():
				print(f"Rank {row['rank']}: Cluster {row['cluster_id']} - Best AP: {row['best_ap']:.3f} ({row['n_metrics']} metrics)")
				print(f"  Best Metric: {row['best_metric']}")
				print(f"  All Metrics: {', '.join(row['metrics'][:3])}{'...' if len(row['metrics']) > 3 else ''}")
				print()
			
			print(f"Sorted cluster analysis saved to: {os.path.join(outdir, 'sorted_cluster_analysis.png')}")
			print(f"Sorted clusters CSV saved to: {cluster_out}")
		else:
			print("No clustering analysis performed due to insufficient high-performing metrics.")"""

    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
