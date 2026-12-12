"""Generate final report plots from results/benchmark_combined.csv.

Plots generated:
  - Plot 1: Architectural Signatures of Genomic Repeats (4 Mb)
  - Plot 2: Algorithm Runtime Scaling (1 kb–4 Mb, all 5 algorithms)
  - Plot 3: Algorithm Peak Memory Scaling (1 kb–4 Mb, all 5 algorithms)
  - Plot 4: 4 Mb Per-Repeat-Class Runtime & Peak Memory Comparison
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib import ticker

# Match styling from presentation_plots.py
sns.set_theme(style="whitegrid", context="talk")

DEFAULT_CSV_PATH = "results/benchmark_combined.csv"

CLASS_ORDER = ["CONTROL", "STR", "SINE", "SEGDUP", "LINE", "TANDEM", "HAPLOTYPE"]

CLASS_PALETTE = {
    "CONTROL": "#4d4d4d",
    "STR": "#377eb8",
    "SINE": "#4daf4a",
    "SEGDUP": "#984ea3",
    "LINE": "#ff7f00",
    "TANDEM": "#a65628",
    "HAPLOTYPE": "#e41a1c",
}

ALGO_ORDER_TIME = ["naive", "manber_myers", "larsson_sadakane", "pfp", "sais"]
ALGO_ORDER_MEM = ["pfp", "sais", "manber_myers", "larsson_sadakane", "naive"]
ALGO_ORDER_4MB = ["sais", "pfp", "larsson_sadakane", "manber_myers"]

ALGO_LABELS = {
    "naive": "Naive (≤100 kb)",
    "manber_myers": "Manber–Myers",
    "larsson_sadakane": "Larsson–Sadakane",
    "pfp": "PFP",
    "sais": "SA-IS",
}
ALGO_PALETTE = {
    "naive": "#636363",
    "manber_myers": "#d62728",
    "larsson_sadakane": "#2ca02c",
    "pfp": "#ff7f0e",
    "sais": "#1f77b4",
}
ALGO_MARKERS = {
    "naive": "X",
    "manber_myers": "D",
    "larsson_sadakane": "^",
    "pfp": "s",
    "sais": "o",
}


def load_benchmark_data(csv_path=DEFAULT_CSV_PATH):
    """Load the combined benchmark CSV."""
    if not os.path.exists(csv_path):
        raise FileNotFoundError(f"Could not find benchmark CSV at: {csv_path}")
    return pd.read_csv(csv_path)


def format_length_ticks(ax, lengths):
    """Apply clean log-scale x-ticks for the exact benchmark lengths."""
    tick_labels = [
        f"{int(x / 1000)} kb" if x < 1_000_000 else f"{int(x / 1_000_000)} Mb"
        for x in lengths
    ]
    ax.set_xticks(lengths)
    ax.set_xticklabels(tick_labels, rotation=32, ha="right", fontsize=13)
    ax.xaxis.set_minor_locator(ticker.NullLocator())


def plot_lcp_signatures(df, output_dir, target_length=4_000_000):
    """Plot 1: Mean vs. Max LCP log-log scatter across 4 Mb repeat classes."""
    seq_df = (
        df[df["Length"] == target_length]
        .drop_duplicates(subset=["Dataset", "Class", "Seed"])
        .copy()
    )

    fig, ax = plt.subplots(figsize=(10, 6))

    sns.scatterplot(
        data=seq_df,
        x="Mean_LCP",
        y="Max_LCP",
        hue="Class",
        hue_order=CLASS_ORDER,
        style="Class",
        style_order=CLASS_ORDER,
        palette=CLASS_PALETTE,
        s=160,
        alpha=0.88,
        edgecolor="black",
        linewidth=1.2,
        ax=ax,
    )

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(6, 3000)
    ax.set_ylim(12, 20000)

    ax.set_title(
        "Architectural Signatures of Genomic Repeats (4 Mb)",
        pad=16,
        fontweight="bold",
    )
    ax.set_xlabel("Mean LCP (Log Scale)")
    ax.set_ylabel("Maximum LCP (Log Scale)")

    ax.legend(
        title="Repeat Class",
        bbox_to_anchor=(1.03, 1),
        loc="upper left",
        frameon=True,
    )

    fig.tight_layout()
    out_path = os.path.join(output_dir, "plot_1_lcp_signatures.png")
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out_path} ({len(seq_df)} unique sequences)")


def plot_time_scaling(df, output_dir):
    """Plot 2: Log-log runtime scaling across all benchmark lengths (1 kb–4 Mb)."""
    stats = (
        df.groupby(["Algorithm", "Length"])["Runtime"]
        .agg(["mean", "min", "max"])
        .reset_index()
    )

    fig, ax = plt.subplots(figsize=(11, 6))

    for algo in ALGO_ORDER_TIME:
        algo_df = stats[stats["Algorithm"] == algo].sort_values("Length")
        if algo_df.empty:
            continue
        color = ALGO_PALETTE[algo]
        ax.plot(
            algo_df["Length"],
            algo_df["mean"],
            label=ALGO_LABELS[algo],
            color=color,
            marker=ALGO_MARKERS[algo],
            linewidth=2.8,
            markersize=8.5,
            linestyle="--" if algo == "naive" else "-",
            zorder=4 if algo == "sais" else 3,
        )
        ax.fill_between(
            algo_df["Length"],
            algo_df["min"],
            algo_df["max"],
            color=color,
            alpha=0.13,
            zorder=2,
        )

    ax.set_xscale("log")
    ax.set_yscale("log")

    lengths = sorted(df["Length"].unique())
    format_length_ticks(ax, lengths)

    ax.set_xlim(750, 5_500_000)
    ax.set_ylim(5e-4, 180)

    # Mark the 100 kb cutoff where Naive was omitted for runtime reasons
    ax.axvline(100_000, color="#636363", linestyle=":", linewidth=1.6, alpha=0.75)
    ax.text(
        118_000,
        0.0009,
        "Naive omitted > 100 kb",
        fontsize=12,
        color="#555555",
        style="italic",
        va="bottom",
    )

    ax.set_title(
        "Algorithm Runtime Scaling (1 kb–4 Mb)",
        pad=16,
        fontweight="bold",
    )
    ax.set_xlabel("Sequence Length (Log Scale)")
    ax.set_ylabel("Wall Time in Seconds (Log Scale)")
    ax.legend(
        title="Algorithm (mean & min–max)",
        bbox_to_anchor=(1.03, 1),
        loc="upper left",
        frameon=True,
    )

    fig.tight_layout()
    out_path = os.path.join(output_dir, "plot_2_time_scaling.png")
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out_path} ({len(lengths)} lengths, {stats['Algorithm'].nunique()} algorithms)")


def plot_memory_scaling(df, output_dir):
    """Plot 3: Log-log peak RSS memory scaling across all benchmark lengths (1 kb–4 Mb)."""
    stats = (
        df.groupby(["Algorithm", "Length"])["Peak_Memory_MB"]
        .agg(["mean", "min", "max"])
        .reset_index()
    )
    baseline_mib = df["Memory_Before_MB"].mean()

    fig, ax = plt.subplots(figsize=(11, 6))

    for algo in ALGO_ORDER_MEM:
        algo_df = stats[stats["Algorithm"] == algo].sort_values("Length")
        if algo_df.empty:
            continue
        color = ALGO_PALETTE[algo]
        ax.plot(
            algo_df["Length"],
            algo_df["mean"],
            label=ALGO_LABELS[algo],
            color=color,
            marker=ALGO_MARKERS[algo],
            linewidth=2.8,
            markersize=8.5,
            linestyle="--" if algo == "naive" else "-",
            zorder=4 if algo == "larsson_sadakane" else 3,
        )
        ax.fill_between(
            algo_df["Length"],
            algo_df["min"],
            algo_df["max"],
            color=color,
            alpha=0.14,
            zorder=2,
        )

    # Dashed reference line for the ~72 MiB baseline Python process RSS
    ax.axhline(
        baseline_mib,
        color="#444444",
        linestyle="--",
        linewidth=1.6,
        alpha=0.8,
        zorder=1,
        label=f"Python RSS baseline (~{baseline_mib:.0f} MiB)",
    )

    ax.set_xscale("log")
    ax.set_yscale("log")

    lengths = sorted(df["Length"].unique())
    format_length_ticks(ax, lengths)

    ax.set_xlim(750, 5_500_000)
    ax.set_ylim(55, 2200)
    ax.set_yticks([100, 200, 400, 800, 1600])
    ax.yaxis.set_major_formatter(ticker.FuncFormatter(lambda y, _: f"{int(y):,}"))
    ax.yaxis.set_minor_locator(ticker.NullLocator())

    # Mark the 100 kb cutoff where Naive was omitted
    ax.axvline(100_000, color="#636363", linestyle=":", linewidth=1.6, alpha=0.75)
    ax.text(
        82_000,
        1550,
        "Naive omitted > 100 kb",
        fontsize=12,
        color="#555555",
        style="italic",
        ha="right",
        va="top",
    )

    ax.set_title(
        "Algorithm Peak Memory Scaling (1 kb–4 Mb)",
        pad=16,
        fontweight="bold",
    )
    ax.set_xlabel("Sequence Length (Log Scale)")
    ax.set_ylabel("Peak Memory RSS in MiB (Log Scale)")
    ax.legend(
        title="Algorithm (mean & min–max)",
        bbox_to_anchor=(1.03, 1),
        loc="upper left",
        frameon=True,
    )

    fig.tight_layout()
    out_path = os.path.join(output_dir, "plot_3_memory_tradeoff.png")
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out_path} ({len(lengths)} lengths, baseline ~{baseline_mib:.1f} MiB)")


def _draw_grouped_bars(ax, df_sub, value_col):
    """Helper to draw version-safe grouped bars with ±1 SD error bars."""
    stats = (
        df_sub.groupby(["Class", "Algorithm"])[value_col]
        .agg(["mean", "std"])
        .unstack()
    )
    means = stats["mean"].reindex(CLASS_ORDER)
    stds = stats["std"].reindex(CLASS_ORDER)

    x = np.arange(len(CLASS_ORDER))
    n_algos = len(ALGO_ORDER_4MB)
    bar_width = 0.80 / n_algos

    for i, algo in enumerate(ALGO_ORDER_4MB):
        offset = (i - (n_algos - 1) / 2) * bar_width
        ax.bar(
            x + offset,
            means[algo].values,
            width=bar_width,
            yerr=stds[algo].values,
            capsize=3,
            error_kw={"elinewidth": 1.3, "ecolor": "#222222"},
            color=ALGO_PALETTE[algo],
            edgecolor="black",
            linewidth=0.7,
            label=ALGO_LABELS[algo],
            zorder=3,
        )

    ax.set_xticks(x)
    ax.set_xticklabels(CLASS_ORDER, rotation=28, ha="right", fontsize=12)
    ax.grid(axis="x", visible=False)


def plot_repeat_class_4mb(df, output_dir, target_length=4_000_000):
    """Plot 4: 4 Mb per-repeat-class runtime and peak memory (2-panel grouped bars)."""
    df_4mb = df[df["Length"] == target_length].copy()
    baseline_mib = df_4mb["Memory_Before_MB"].mean()

    fig, axes = plt.subplots(1, 2, figsize=(16, 6.2))

    # Panel A: Construction Runtime
    _draw_grouped_bars(axes[0], df_4mb, "Runtime")
    axes[0].set_title("(A) Construction Runtime by Repeat Class (4 Mb)", pad=12, fontweight="bold")
    axes[0].set_xlabel("Repeat Class")
    axes[0].set_ylabel("Wall Time (Seconds)")
    axes[0].set_ylim(0, 112)

    # Panel B: Peak Memory RSS
    _draw_grouped_bars(axes[1], df_4mb, "Peak_Memory_MB")
    axes[1].axhline(
        baseline_mib,
        color="#444444",
        linestyle="--",
        linewidth=1.5,
        alpha=0.85,
        zorder=4,
    )
    axes[1].set_title("(B) Peak Memory Usage by Repeat Class (4 Mb)", pad=12, fontweight="bold")
    axes[1].set_xlabel("Repeat Class")
    axes[1].set_ylabel("Peak Memory RSS (MiB)")
    axes[1].set_ylim(0, 1720)
    axes[1].yaxis.set_major_formatter(ticker.FuncFormatter(lambda y, _: f"{int(y):,}"))

    # Single shared legend above both panels
    handles, labels = axes[0].get_legend_handles_labels()
    baseline_handle = plt.Line2D(
        [0], [0], color="#444444", linestyle="--", linewidth=1.6
    )
    handles.append(baseline_handle)
    labels.append(f"Python RSS baseline (~{baseline_mib:.0f} MiB)")

    fig.legend(
        handles,
        labels,
        title="Algorithm (mean ± 1 SD, n = 3 seeds)",
        loc="upper center",
        bbox_to_anchor=(0.5, 1.09),
        ncol=5,
        frameon=True,
        fontsize=12.5,
        title_fontsize=13.5,
    )

    fig.tight_layout(rect=[0, 0, 1, 0.93])
    out_path = os.path.join(output_dir, "plot_4_repeat_class_4mb.png")
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out_path} ({len(df_4mb)} benchmark rows at 4 Mb)")


def main():
    output_dir = "report_plots"
    os.makedirs(output_dir, exist_ok=True)

    df = load_benchmark_data()
    plot_lcp_signatures(df, output_dir)
    plot_time_scaling(df, output_dir)
    plot_memory_scaling(df, output_dir)
    plot_repeat_class_4mb(df, output_dir)


if __name__ == "__main__":
    main()
    