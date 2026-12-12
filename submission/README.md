# Reproducing the suffix-array benchmarks

## 1. Set up the environment

We ran the benchmarks in WSL2 with Python 3.11.18. To use the same setup, open Bash on Linux or WSL2 in the folder that contains this README. Run the commands below from that folder. On Windows, run Conda inside WSL2 so the benchmark can record peak memory.

```bash
conda env create --name suffix-array-submission --file environment.yml
conda activate suffix-array-submission
python -m pip install pydivsufsort==0.0.23 twobitreader
python -m verification.test_algorithms
```

All five algorithms passed the 159 test cases in our run. The runner saves your package versions in `results/environment.txt` and machine details in `results/logs/experiments_all.txt`.

## 2. Generate the synthetic inputs

We generated the benchmark inputs in FASTA format. These commands generate the inputs inside this folder. We used seeds 1, 2, and 3 for the 1 Mb and 2 Mb random controls and seeds 42, 41, and 4 for the 4 Mb controls.

```bash
mkdir -p Datasets/Controls
control=data_preparation/generate_synethetic_control.py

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
python data_preparation/make_dataset.py --length 1000000 --seeds 1 2 3 \
    --out Datasets/Experimental/data/synthetic_1Mb
python data_preparation/make_dataset.py --length 2000000 --seeds 1 2 3 \
    --out Datasets/Experimental/data/synthetic_2Mb
python data_preparation/make_dataset.py --length 4000000 --seeds 1 2 3 \
    --out Datasets/Experimental/data/synthetic_4Mb
```

For the smaller inputs, we took the first 1,000, 10,000, 50,000, and 100,000 bases of each 1 Mb sequence. The runner does this for you with [`generate_small_datasets.py`](data_preparation/generate_small_datasets.py).

## 3. Run the synthetic benchmarks

Once the inputs are ready, run [`run_experiments.sh`](benchmarking/run_experiments.sh). It creates a `results/` directory inside this folder and writes and validates the preliminary run before starting the full benchmark.

```bash
bash benchmarking/run_experiments.sh
```

We set the numerical libraries to one thread and checked the four faster algorithms on one 1 Mb input before starting the full run. We ran all five algorithms through 100 kb, then ran Manber–Myers, Larsson–Sadakane, SA-IS, and PFP at 1, 2, and 4 Mb. We ran one trial per algorithm and input. The timeout was 120 seconds through 100 kb and 300 seconds at larger sizes. The full run took about 78 minutes.

The runner calls [`benchmark.py`](benchmarking/benchmark.py) to record construction time, peak memory, correctness, longest common prefix (LCP) statistics, and Burrows–Wheeler transform (BWT) run counts. After the last size, it calls [`summarize_results.py`](reporting/summarize_results.py) to put the tables together.

## 4. Generate and benchmark the CHM13 inputs

We used the T2T-CHM13 v2.0 human reference to extract two repeat-rich windows per class at 1, 2, and 4 Mb. The six classes were STR, HSAT, tandem repeats, SINE, LINE, and segmental duplications. The first command downloads the reference and annotations and caches them in `Datasets/Real/downloads/`. It writes the FASTAs and their genomic coordinates to `Datasets/Real/data/`, with one row per window in `manifest.tsv`.

Run these commands after the synthetic benchmarks. The CHM13 summary uses the random controls in `results/benchmark_combined.csv` to calculate relative runtime for the same length and algorithm.

```bash
python -m data_preparation.build_report_data --sizes 1 2 4 --n 2
bash benchmarking/run_real_experiments.sh
python -m reporting.summarize_results --real
```

We ran Manber–Myers, Larsson–Sadakane, SA-IS, and PFP once per CHM13 window, with a 300-second timeout. The launcher writes the individual runs to `results/benchmark_real_chm13.csv`.

## 5. Find the generated files

We recorded 672 successful runs across 147 synthetic inputs and 144 successful runs across 36 CHM13 windows. The synthetic tables are written to `results/` and the CHM13 tables to `results/real/`.

| File | What it contains |
| --- | --- |
| `benchmark_<size>.csv` | Individual runs, split by sequence length |
| `benchmark_combined.csv` | All individual runs for the input set |
| `benchmark_summary.csv` | Runtime, memory, and sequence metrics averaged by repeat class, length, and algorithm |
| `slowdown_summary.csv` | Runtime relative to the mean for synthetic random controls of the same length and algorithm |
| `metrics_summary.csv` | LCP and BWT statistics, with one row per input |
| `summary.txt` | Run counts and a text version of the summaries |

## Reproducing the report tables and figures in Excel

We used the CSVs in `results/` for the synthetic benchmarks and `results/real/` for CHM13.

1. Open `benchmark_summary.csv` in Excel. For the overall runtime and peak-memory plots, average the class means for each algorithm at each sequence length.
2. For the 4 Mb performance tables, filter `benchmark_summary.csv` to 4,000,000 bases and keep the values by repeat class and algorithm. Use `slowdown_summary.csv` for the runtime ratios relative to the synthetic random controls.
3. For the 4 Mb LCP and BWT table, filter `metrics_summary.csv` to 4,000,000 bases. Average the per-input mean LCP, maximum LCP, BWT run count, and runs per base within each class.

## Generating the plots
1. run in terminal: python3 generate_report_plots.py

## AI usage

We used LLMs to extract and organize raw benchmark results into tables and to help create and format the Excel worksheets and charts. We also used it to help write and revise the Bash benchmark runners and the `reporting\summarize_results.py` script that creates the summary CSVs, as well as `generate_report_plots.py`. Finally, We used AI to help write and review the benchmark code `benchmark_real.py` and `benchmark.py`, including the parts that load the synthetic and CHM13 datasets, pass each sequence to the selected suffix-array algorithm, and record runtime, peak memory, and correctness. 

## Where to find the code

| Part of the project | Source files |
| --- | --- |
| Suffix-array constructors | [`naive.py`](algorithms/naive.py), [`manber_myers.py`](algorithms/manber_myers.py), [`larsson_sadakane.py`](algorithms/larsson_sadakane.py), [`sa_is.py`](algorithms/sa_is.py), and [`pfp.py`](algorithms/pfp.py) |
| Synthetic inputs | [Control generator](data_preparation/generate_synethetic_control.py), [repeat generator](data_preparation/generate_synethetic_experimental.py), [dataset builder](data_preparation/make_dataset.py), and [prefix generator](data_preparation/generate_small_datasets.py) |
| CHM13 inputs | [Reference window builder](data_preparation/build_report_data.py) |
| Tests and synthetic benchmark | [`test_algorithms.py`](verification/test_algorithms.py), [`run_experiments.sh`](benchmarking/run_experiments.sh), and [`benchmark.py`](benchmarking/benchmark.py) |
| CHM13 benchmark | [`run_real_experiments.sh`](benchmarking/run_real_experiments.sh) runs [`benchmark_real.py`](benchmarking/benchmark_real.py), which uses the same benchmark worker |
| Metrics and output tables | [`compute_metrics.py`](reporting/compute_metrics.py) reads inputs and writes individual results. [`compute_metrics_full_pipeline.py`](reporting/compute_metrics_full_pipeline.py) computes the sequence metrics. [`summarize_results.py`](reporting/summarize_results.py) builds the combined tables. |
