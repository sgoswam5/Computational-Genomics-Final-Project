# Reproducing the suffix-array benchmarks

## 1. Set up the environment

We ran the benchmarks in WSL2 with Python 3.11.18. To use the same setup, open Bash on Linux or WSL2 in the folder that contains this README. Run the commands below from that folder. On Windows, run Conda inside WSL2 so the benchmark can record peak memory.

```bash
conda env create --name seq_project --file environment.yml
conda activate seq_project
python -m pip install pydivsufsort==0.0.23
python test_algorithms.py
```

All five algorithms passed the 159 test cases in our run. We saved the package versions in [`results/environment.txt`](results/environment.txt) and the machine details in the [experiment log](results/logs/experiments_all.txt).

## 2. Generate the input files

We generated the benchmark inputs in FASTA format. Start with a fresh copy of the repository because the benchmark picks up extra FASTA files in the input folders. We used seeds 1, 2, and 3 for the 1 Mb and 2 Mb random controls and seeds 42, 41, and 4 for the 4 Mb controls.

```bash
control=Datasets/Controls/generate_synethetic_control.py

for seed in 1 2 3; do
    python "$control" --length 1000000 --seed "$seed" \
        --output "Datasets/Controls/synthetic_control_1Mb_${seed}.fa"
    python "$control" --length 2000000 --seed "$seed" \
        --output "Datasets/Controls/synthetic_control_2Mb_${seed}.fa"
done

python "$control" --length 4000000 --seed 42 --output Datasets/Controls/synthetic_control_1.fa
python "$control" --length 4000000 --seed 41 --output Datasets/Controls/synthetic_control_2.fa
python "$control" --length 4000000 --seed 4 --output Datasets/Controls/synthetic_control_3.fa
```

We used the same repeat presets at 1, 2, and 4 Mb. Each command below writes three seeded FASTA files for each of the six repeat classes. The JSON files alongside them record the settings and repeat coverage.

```bash
python Datasets/Experimental/make_dataset.py --length 1000000 --seeds 1 2 3 \
    --out Datasets/Experimental/data/synthetic_1Mb
python Datasets/Experimental/make_dataset.py --length 2000000 --seeds 1 2 3 \
    --out Datasets/Experimental/data/synthetic_2Mb
python Datasets/Experimental/make_dataset.py --length 4000000 --seeds 1 2 3 \
    --out Datasets/Experimental/data/synthetic_4Mb
```

For the smaller inputs, we took the first 1,000, 10,000, 50,000, and 100,000 bases of each 1 Mb sequence. The runner does this for you with [`generate_small_datasets.py`](generate_small_datasets.py).

## 3. Run the benchmarks

Once the inputs are ready, run [`run_experiments.sh`](run_experiments.sh). Save a copy of `results/` first if you want to keep the submitted CSVs next to your rerun. We used `results/preliminary.csv` for both the preliminary run and its validation. If your copy of the script writes `results/preliminary_temp.csv`, set its `--output` back to `results/preliminary.csv` before running it.

```bash
bash run_experiments.sh
```

We set the numerical libraries to one thread and checked the four faster algorithms on one 1 Mb input before starting the full run. We ran all five algorithms through 100 kb, then ran Manber–Myers, Larsson–Sadakane, SA-IS, and PFP at 1, 2, and 4 Mb. We ran one trial per algorithm and input. The timeout was 120 seconds through 100 kb and 300 seconds at larger sizes. The full run took about 78 minutes.

The runner calls [`benchmark.py`](benchmark.py) to record construction time, peak memory, correctness, longest common prefix (LCP) statistics, and Burrows–Wheeler transform (BWT) run counts. After the last size, it calls [`summarize_results.py`](summarize_results.py) to put the tables together.

## 4. Find the generated files

We benchmarked 147 inputs and recorded 672 successful runs. The runner writes the counts to [`results/summary.txt`](results/summary.txt) and the tables to `results/`.

| File | What it contains |
| --- | --- |
| `results/benchmark_1kb.csv` through `results/benchmark_4Mb.csv` | Individual runs, split by sequence length |
| [`results/benchmark_combined.csv`](results/benchmark_combined.csv) | All individual runs in one table |
| [`results/benchmark_summary.csv`](results/benchmark_summary.csv) | Runtime, memory, and sequence metrics averaged by repeat class, length, and algorithm |
| [`results/slowdown_summary.csv`](results/slowdown_summary.csv) | Runtime relative to the mean control runtime for the same length and algorithm |
| [`results/metrics_summary.csv`](results/metrics_summary.csv) | LCP and BWT statistics, with one row per dataset |
| [`results/benchmark_results_charts.xlsx`](results/benchmark_results_charts.xlsx) | The saved chart workbook |

## Reproducing the report tables and figures in Excel

We used the CSVs in `results/` for the synthetic benchmarks and `results/real/` for CHM13. The [submission README](submission/README.md) gives the commands to generate both sets.

1. Open `benchmark_summary.csv` in Excel. For the overall runtime and peak-memory plots, average the class means for each algorithm at each sequence length.
2. For the 4 Mb performance tables, filter `benchmark_summary.csv` to 4,000,000 bases and keep the values by repeat class and algorithm. Use `slowdown_summary.csv` for the runtime ratios relative to the synthetic random controls.
3. For the 4 Mb LCP and BWT table, filter `metrics_summary.csv` to 4,000,000 bases. Average the per-input mean LCP, maximum LCP, BWT run count, and runs per base within each class.

The saved charts are in the [synthetic workbook](results/benchmark_results_charts.xlsx) and the [CHM13 workbook](results/real/benchmark_results_charts.xlsx).

## AI usage

We used OpenAI Codex to extract and organize raw benchmark results into tables and to help create and format the Excel worksheets and charts. We also used it to help write and revise the Bash benchmark runners and the Python scripts that create the summary CSVs and plots. It assisted with code-comment edits and suggested wording for parts of the report.

## Where to find the code

| Part of the project | Source files |
| --- | --- |
| Suffix-array constructors | [`naive.py`](naive.py), [`manber_myers.py`](manber_myers.py), [`larsson_sadakane.py`](larsson_sadakane.py), [`sa_is.py`](sa_is.py), and [`pfp.py`](pfp.py) |
| Control and repeat inputs | [Control generator](Datasets/Controls/generate_synethetic_control.py), [repeat generator](Datasets/Experimental/generate_synethetic_experimental.py), [dataset builder](Datasets/Experimental/make_dataset.py), and [prefix generator](generate_small_datasets.py) |
| Tests and benchmark runner | [`test_algorithms.py`](test_algorithms.py), [`run_experiments.sh`](run_experiments.sh), and [`benchmark.py`](benchmark.py) |
| Metrics and output tables | [`compute_metrics.py`](compute_metrics.py) reads inputs and writes individual results. [`compute_metrics_full_pipeline.py`](compute_metrics_full_pipeline.py) computes the sequence metrics. [`summarize_results.py`](summarize_results.py) builds the combined tables. |
| Other project scripts | [`extract_real_windows.py`](extract_real_windows.py), [`synthetic_generator.py`](synthetic_generator.py), and [`presentation_plots.py`](presentation_plots.py) |
