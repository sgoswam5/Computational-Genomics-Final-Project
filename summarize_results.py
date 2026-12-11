import pandas as pd
from pathlib import Path


def main():
    #find all benchmark result files
    results_dir = Path("results")
    labels = ["1kb", "10kb", "50kb", "100kb", "1Mb", "2Mb", "4Mb"]
    files = [results_dir / f"benchmark_{label}.csv" for label in labels]

    #only include the files from the combined experiment script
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

    #save all results
    df.to_csv(results_dir / "benchmark_combined.csv", index=False)

    #summarize experiment statuses
    status = df.groupby(["Algorithm", "Length", "Status"]).size()

    #only use successful runs for performance statistics
    successful = df[df["Status"] == "success"].copy()

    if successful.empty:
        raise ValueError("No successful benchmark runs")

    #average repeated timing trials for each dataset
    successful = successful.groupby(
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

    #average results across dataset seeds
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

    #save the summarized results
    summary.to_csv(results_dir / "benchmark_summary.csv")

    #extract inherent metrics once per dataset
    metrics = successful.drop_duplicates(subset=["Dataset"])
    metrics = metrics[[
        "Dataset", "Class", "Length", "Mean_LCP", "Max_LCP",
        "BWT_Runs", "n_over_r", "r_over_n"
    ]]
    metrics.to_csv(results_dir / "metrics_summary.csv", index=False)

    #calculate runtime slowdown relative to controls
    controls = successful[successful["Class"] == "CONTROL"]
    baseline = controls.groupby(["Length", "Algorithm"], as_index=False)["Runtime"].mean()
    baseline = baseline.rename(columns={"Runtime": "Control_Runtime"})

    #match the control runtime for each algorithm and sequence length
    slowdown = successful.merge(baseline, on=["Length", "Algorithm"])
    slowdown["Slowdown"] = slowdown["Runtime"] / slowdown["Control_Runtime"]

    slowdown_summary = slowdown.groupby(
        ["Class", "Length", "Algorithm"]
    )["Slowdown"].agg(["mean", "std", "count"])
    slowdown_summary.to_csv(results_dir / "slowdown_summary.csv")

    #save all summaries to a readable text file
    with open(results_dir / "summary.txt", "w") as f:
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

        f.write("Runtime slowdown compared to control\n")
        f.write(slowdown_summary.round(4).to_string())
        f.write("\n")

    print("Saved combined results and summaries")


if __name__ == "__main__":
    main()
