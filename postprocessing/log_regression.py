import argparse
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score
from sklearn.model_selection import train_test_split
from sklearn.preprocessing import StandardScaler


def evaluate_ap_score(x_train, x_test, y_train, y_test, use_logistic=True):
    """Train model and return AP score."""
    if use_logistic:
        model = LogisticRegression(random_state=42, max_iter=1000)
        model.fit(x_train, y_train)
        y_pred_proba = model.predict_proba(x_test)[:, 1]
    else:
        # Linear combination: compute weighted sum of features
        # Use least squares to find optimal weights
        weights = np.linalg.lstsq(x_train, y_train, rcond=None)[0]
        y_pred_proba = x_test @ weights

    return average_precision_score(y_test, y_pred_proba)


def greedy_feature_selection(
    df,
    binder_col,
    feature_names,
    use_logistic=True,
    max_features=50,
):
    """Greedy forward feature selection: iteratively add feature that improves AP."""
    df_clean = df.fillna(0)
    print(
        "Total samples: before=",
        len(df),
        ", after=",
        len(df_clean),
    )
    positives = int(df_clean[binder_col].sum())
    negatives = len(df_clean) - positives
    print(f"Number of positive samples: {positives}, negatives: {negatives}")
    y = df_clean[binder_col].values

    # Split data once for consistent evaluation
    x_train_full, x_test_full, y_train, y_test = train_test_split(
        df_clean[feature_names],
        y,
        test_size=0.3,
        random_state=42,
        stratify=y,
    )

    # Scale features
    scaler = StandardScaler()
    x_train_scaled = scaler.fit_transform(x_train_full)
    x_test_scaled = scaler.transform(x_test_full)

    selected_features = []
    selected_indices = []
    remaining_features = list(range(len(feature_names)))
    ap_history = []

    model_type = "Logistic Regression" if use_logistic else "Linear Combination"
    print("\n" + "=" * 80)
    print(f"GREEDY FEATURE SELECTION - {model_type}")
    print("=" * 80)

    best_ap = 0.0

    for iteration in range(min(max_features, len(feature_names))):
        best_candidate_idx = None
        best_candidate_ap = best_ap

        # Try adding each remaining feature
        for candidate_idx in remaining_features:
            test_indices = selected_indices + [candidate_idx]
            x_train_subset = x_train_scaled[:, test_indices]
            x_test_subset = x_test_scaled[:, test_indices]

            try:
                ap = evaluate_ap_score(
                    x_train_subset,
                    x_test_subset,
                    y_train,
                    y_test,
                    use_logistic,
                )

                if ap > best_candidate_ap:
                    best_candidate_ap = ap
                    best_candidate_idx = candidate_idx
            except Exception:
                # Skip features that cause errors
                continue

        # If no improvement, stop
        if best_candidate_idx is None:
            print("\nStopping: No feature improves AP further.")
            break

        # Add best feature
        selected_indices.append(best_candidate_idx)
        selected_features.append(feature_names[best_candidate_idx])
        remaining_features.remove(best_candidate_idx)
        best_ap = best_candidate_ap
        ap_history.append(best_ap)

        feature_name = feature_names[best_candidate_idx]
        print("Iteration", iteration + 1, ": Added", feature_name)
        print("-> AP =", f"{best_ap:.4f}")

    results_df = pd.DataFrame(
        {
            "n_features": range(1, len(selected_features) + 1),
            "feature_added": selected_features,
            "average_precision": ap_history,
        },
    )

    return results_df, selected_features


def visualize_results(logistic_results, linear_results, outdir):
    """Create visualizations comparing both approaches"""
    fig, axes = plt.subplots(1, 2, figsize=(16, 6))

    # Plot 1: AP vs Number of Features
    axes[0].plot(
        logistic_results["n_features"],
        logistic_results["average_precision"],
        marker="o",
        label="Logistic Regression",
        linewidth=2,
    )
    axes[0].plot(
        linear_results["n_features"],
        linear_results["average_precision"],
        marker="s",
        label="Linear Combination",
        linewidth=2,
    )
    axes[0].set_xlabel("Number of Features", fontsize=12)
    axes[0].set_ylabel("Average Precision", fontsize=12)
    axes[0].set_title("Greedy Feature Selection: AP vs Number of Features", fontsize=14)
    axes[0].legend()
    axes[0].grid(True, alpha=0.3)

    # Plot 2: Feature Addition Order (Top 15)
    max_features_to_show = min(15, len(logistic_results))
    y_pos = np.arange(max_features_to_show)

    axes[1].barh(
        y_pos,
        logistic_results.head(max_features_to_show)["average_precision"],
        alpha=0.7,
        label="Logistic Regression",
    )
    axes[1].set_yticks(y_pos)
    axes[1].set_yticklabels(
        logistic_results.head(max_features_to_show)["feature_added"],
        fontsize=8,
    )
    axes[1].set_xlabel("Average Precision", fontsize=12)
    axes[1].set_title("Top 15 Features by Addition Order (Logistic)", fontsize=14)
    axes[1].invert_yaxis()
    axes[1].grid(True, alpha=0.3, axis="x")

    plt.tight_layout()
    plot_path = os.path.join(outdir, "greedy_feature_selection.png")
    plt.savefig(plot_path, dpi=300, bbox_inches="tight")
    print(f"\nVisualization saved to: {plot_path}")
    plt.close()


if __name__ == "__main__":
    p = argparse.ArgumentParser(
        description="Greedy Feature Selection for Binder Prediction",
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
        help="Name of the label column (default: binder)",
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
    p.add_argument(
        "--max-features",
        type=int,
        default=50,
        help="Maximum number of features to select (default: 50)",
    )
    args = p.parse_args()

    # Read in csv
    in_path = args.csv
    if not os.path.isfile(in_path):
        print(f"Input file not found: {in_path}", file=sys.stderr)
        sys.exit(2)
    outdir = args.outdir or os.path.dirname(os.path.abspath(in_path)) or os.getcwd()
    os.makedirs(outdir, exist_ok=True)
    df = pd.read_csv(in_path)

    # Check for required columns
    required = {args.binder_col, args.target_id_col, args.binder_id_col}
    missing = [c for c in required if c not in df.columns]
    if missing:
        print(f"Missing required columns: {', '.join(missing)}", file=sys.stderr)
        sys.exit(2)

    of_interest = [
        "tm_score",
        "interface_rmsd",
        "diff_radius_of_gyration",
        "diff_com_distance",
        "contact_score",
    ]

    created_nan_features = []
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

    if of_interest:
        existing_cols = [c for c in of_interest if c in df.columns]
        if existing_cols:
            df = df.drop(columns=existing_cols)

    if missing_of_interest:
        print("Warning: some of_interest columns missing:", file=sys.stderr)
        print(missing_of_interest, file=sys.stderr)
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
        sys.exit(2)

    # Keep only metric candidates and binder_col
    cols_to_keep = metric_candidates + [args.binder_col]
    training_df = df[cols_to_keep]

    # Greedy feature selection - Logistic Regression
    logistic_results, logistic_features = greedy_feature_selection(
        training_df,
        args.binder_col,
        metric_candidates,
        use_logistic=True,
        max_features=args.max_features,
    )

    # Save logistic regression results
    logistic_out = os.path.join(outdir, "greedy_logistic_results.csv")
    logistic_results.to_csv(logistic_out, index=False)
    print(f"\nLogistic regression greedy results saved to: {logistic_out}")

    best_log_ap = logistic_results["average_precision"].max()
    best_log_n = logistic_results["average_precision"].idxmax() + 1
    print(f"\nBest Logistic AP: {best_log_ap:.4f} with {best_log_n} features")
    print("\nTop 10 selected features (Logistic):")
    print(
        logistic_results.head(10)[["feature_added", "average_precision"]].to_string(
            index=False,
        ),
    )

    # Greedy feature selection - Linear Combination
    linear_results, linear_features = greedy_feature_selection(
        training_df,
        args.binder_col,
        metric_candidates,
        use_logistic=False,
        max_features=args.max_features,
    )

    # Save linear combination results
    linear_out = os.path.join(outdir, "greedy_linear_results.csv")
    linear_results.to_csv(linear_out, index=False)
    print(f"\nLinear combination greedy results saved to: {linear_out}")

    best_lin_ap = linear_results["average_precision"].max()
    best_lin_n = linear_results["average_precision"].idxmax() + 1
    print(f"\nBest Linear AP: {best_lin_ap:.4f} with {best_lin_n} features")
    print("\nTop 10 selected features (Linear):")
    print(
        linear_results.head(10)[["feature_added", "average_precision"]].to_string(
            index=False,
        ),
    )

    # Create visualizations
    visualize_results(logistic_results, linear_results, outdir)

    # Summary comparison
    print("\n" + "=" * 80)
    print("SUMMARY COMPARISON")
    print("=" * 80)
    print(f"Logistic Regression: Best AP = {best_log_ap:.4f}")
    print(f"Linear Combination:  Best AP = {best_lin_ap:.4f}")
    print(f"\nTotal features available: {len(metric_candidates)}")
    print(f"Features tested: {len(logistic_results)}")

    # Save final summary
    summary_df = pd.DataFrame(
        [
            {
                "model": "Logistic Regression",
                "best_ap": logistic_results["average_precision"].max(),
                "n_features_at_best": logistic_results["average_precision"].idxmax()
                + 1,
                "features": ", ".join(
                    logistic_results.head(10)["feature_added"].tolist(),
                ),
            },
            {
                "model": "Linear Combination",
                "best_ap": linear_results["average_precision"].max(),
                "n_features_at_best": linear_results["average_precision"].idxmax() + 1,
                "features": ", ".join(
                    linear_results.head(10)["feature_added"].tolist(),
                ),
            },
        ],
    )
    summary_out = os.path.join(outdir, "model_summary.csv")
    summary_df.to_csv(summary_out, index=False)
    print(f"\nSummary saved to: {summary_out}")
