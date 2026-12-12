import argparse
import csv
from pathlib import Path

from benchmarking.benchmark import run_experiment
from reporting.compute_metrics import save_metrics


def main():
    #read the manifest and output options
    parser = argparse.ArgumentParser(description="Benchmark the CHM13 windows in a dataset manifest")
    parser.add_argument("--manifest", type=Path, default=Path("Datasets/Real/data/manifest.tsv"))
    parser.add_argument("--output", type=Path, default=Path("results/benchmark_real_chm13.csv"))
    args = parser.parse_args()

    if not args.manifest.is_file():
        parser.error(f"manifest not found: {args.manifest}. Run python -m data_preparation.build_report_data first")

    #read the windows listed by the dataset generator
    with args.manifest.open(newline="", encoding="utf-8") as file:
        windows = list(csv.DictReader(file, delimiter="\t"))

    if not windows:
        parser.error(f"no windows listed in {args.manifest}")

    #use the same four algorithms as the synthetic benchmarks at 1 Mb and above
    algorithms = ("manber_myers", "larsson_sadakane", "sais", "pfp")
    results = []

    #run all four algorithms on each window in the manifest
    for window in windows:
        #find the FASTA path relative to the manifest
        path = args.manifest.parent / window["file"]

        for algorithm in algorithms:
            result = run_experiment(path, algorithm, timeout=300)

            #save the window coordinates with the benchmark results
            results.append({
                "Dataset": str(path),
                "Source": "CHM13",
                "Class": window["cls"],
                "Length": int(window["length"]),
                "Chromosome": window["chrom"],
                "Start": int(window["start"]),
                "End": int(window["end"]),
                "Algorithm": algorithm,
                "Trial": 1,
                **result,
            })

            #save the results after each run
            save_metrics(results, args.output)
            print(f"{path} {algorithm}: {result['Status']}", flush=True)

    #return a failure status if any run was unsuccessful
    failures = sum(row["Status"] != "success" for row in results)
    print(f"Saved {len(results)} runs to {args.output} ({failures} unsuccessful)")
    return int(failures > 0)


if __name__ == "__main__":
    raise SystemExit(main())
