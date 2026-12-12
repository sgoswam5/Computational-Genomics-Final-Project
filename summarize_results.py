#we used AI to help write and revise the code that builds the summary tables
import argparse
from pathlib import Path

import pandas as pd


def average_trials(results):
    #use successful runs to average timing trials for each dataset
    successful = results[results["Status"] == "success"]
    return successful.groupby(
        ["Dataset", "Class", "Length", "Algorithm"], as_index=False
    ).agg({
        "Runtime": "mean",
        "Peak_Memory_MB": "mean",
        "Memory_Increase_MB": "mean",
        "Mean_LCP": "first",
        "Max_LCP": "first",
        "BWT_Runs": "first",
        "n_over_r": "first",
        "r_over_n": "first"
    })


def main():
    parser = argparse.ArgumentParser(description="Summarize benchmark results")
    parser.add_argument("--real", action="store_true", help="summarize the CHM13 runs in results/real")
    args = parser.parse_args()

    #choose the input files and keep the real summaries in their own directory
    results_dir = Path("results")
    output_dir = results_dir
    if args.real:
        files = [results_dir / "benchmark_real_chm13.csv"]
        output_dir = results_dir / "real"
    else:
        labels = ["1kb", "10kb", "50kb", "100kb", "1Mb", "2Mb", "4Mb"]
        files = [results_dir / f"benchmark_{label}.csv" for label in labels]
        files = [path for path in files if path.exists()]

    if not files:
        raise FileNotFoundError("No benchmark results found")

    #combine all experimental results
    frames = []
    for path in files:
        print("Loading:", path)
        frames.append(pd.read_csv(path))

    df = pd.concat(frames, ignore_index=True)

    #check for duplicate experiments
    if df.duplicated(["Dataset", "Algorithm", "Trial"]).any():
        raise ValueError("Duplicate benchmark runs found")

    #save the synthetic runs before checking their status
    if not args.real:
        df.to_csv(output_dir / "benchmark_combined.csv", index=False)

    #summarize experiment statuses
    status = df.groupby(["Algorithm", "Length", "Status"]).size()

    if not df["Status"].eq("success").any():
        raise ValueError("No successful benchmark runs")
    successful = average_trials(df)

    #average results across inputs in each class
    summary = successful.groupby(["Class", "Length", "Algorithm"]).agg({
        "Runtime": ["mean", "std", "count"],
        "Peak_Memory_MB": ["mean", "std"],
        "Memory_Increase_MB": ["mean", "std"],
        "Mean_LCP": "mean",
        "Max_LCP": "mean",
        "BWT_Runs": "mean",
        "n_over_r": "mean",
        "r_over_n": "mean"
    })

    #extract inherent metrics once per dataset
    metrics = successful.drop_duplicates(subset=["Dataset"])
    metrics = metrics[[
        "Dataset", "Class", "Length", "Mean_LCP", "Max_LCP",
        "BWT_Runs", "n_over_r", "r_over_n"
    ]]
    #use the synthetic random controls as the reference for CHM13
    controls = successful[successful["Class"] == "CONTROL"]
    if args.real:
        synthetic = pd.read_csv(results_dir / "benchmark_combined.csv")
        controls = average_trials(synthetic[synthetic["Class"] == "CONTROL"])
    baseline = controls.groupby(["Length", "Algorithm"], as_index=False)["Runtime"].mean()
    baseline = baseline.rename(columns={"Runtime": "Control_Runtime"})

    #match the control runtime for each algorithm and sequence length
    slowdown = successful.merge(baseline, on=["Length", "Algorithm"], how="left" if args.real else "inner")
    if args.real and slowdown["Control_Runtime"].isna().any():
        raise ValueError("Missing a synthetic random control for at least one CHM13 length and algorithm")
    slowdown["Slowdown"] = slowdown["Runtime"] / slowdown["Control_Runtime"]

    slowdown_summary = slowdown.groupby(
        ["Class", "Length", "Algorithm"]
    )["Slowdown"].agg(["mean", "std", "count"])
    slowdown_label = "Runtime slowdown compared to control"
    if args.real:
        slowdown_summary["Reference"] = "Synthetic random DNA"
        slowdown_label = "Runtime relative to synthetic random DNA"

    #save the real runs by size and write the summary tables
    if args.real:
        output_dir.mkdir(parents=True, exist_ok=True)
        df.to_csv(output_dir / "benchmark_combined.csv", index=False)
        for length, runs in df.groupby("Length"):
            runs.to_csv(output_dir / f"benchmark_{length / 1_000_000:g}Mb.csv", index=False)
    summary.to_csv(output_dir / "benchmark_summary.csv")
    metrics.to_csv(output_dir / "metrics_summary.csv", index=False)
    slowdown_summary.to_csv(output_dir / "slowdown_summary.csv")

    #save all summaries to a readable text file
    with open(output_dir / "summary.txt", "w") as f:
        f.write("Experiment Summary\n")
        f.write(f"Total experiments: {len(df)}\n")
        f.write(f"Successful runs: {(df['Status'] == 'success').sum()}\n")
        f.write(f"Timeouts: {(df['Status'] == 'timeout').sum()}\n")
        f.write(f"Errors: {(df['Status'] == 'error').sum()}\n")
        f.write(f"Incorrect: {(df['Status'] == 'incorrect').sum()}\n")
        f.write(f"Skipped: {(df['Status'] == 'skipped').sum()}\n\n")

        f.write("Experiment Statuses\n")
        f.write(status.to_string())
        f.write("\n\n")

        f.write("Benchmark performance (time in seconds, memory in MiB)\n")
        f.write(summary.round(4).to_string())
        f.write("\n\n")

        f.write(f"{slowdown_label}\n")
        f.write(slowdown_summary.round(4).to_string())
        f.write("\n")

    print("Saved combined results and summaries")


if __name__ == "__main__":
    main()
