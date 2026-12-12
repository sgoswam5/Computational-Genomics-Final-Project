# Reproducing the suffix-array benchmarks

## 1. Set up the environment

We ran the benchmarks in WSL2 with Python 3.11.18. To use the same setup, open Bash on Linux or WSL2 in the folder that contains this README. Run the commands below from that folder. On Windows, run Conda inside WSL2 so the benchmark can record peak memory.

```bash
conda env create --name suffix-array-submission --file environment.yml
conda activate suffix-array-submission
python -m pip install pydivsufsort==0.0.23
python -m verification.test_algorithms
```

All five algorithms passed the 159 test cases in our run. The runner saves your package versions in `results/environment.txt` and machine details in `results/logs/experiments_all.txt`.

## 2. Generate the input files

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

## 3. Run the benchmarks

Once the inputs are ready, run [`run_experiments.sh`](benchmarking/run_experiments.sh). It creates a `results/` directory inside this folder and writes and validates the preliminary run before starting the full benchmark.

```bash
bash benchmarking/run_experiments.sh
```

We set the numerical libraries to one thread and checked the four faster algorithms on one 1 Mb input before starting the full run. We ran all five algorithms through 100 kb, then ran Manber–Myers, Larsson–Sadakane, SA-IS, and PFP at 1, 2, and 4 Mb. We ran one trial per algorithm and input. The timeout was 120 seconds through 100 kb and 300 seconds at larger sizes. The full run took about 78 minutes.

The runner calls [`benchmark.py`](benchmarking/benchmark.py) to record construction time, peak memory, correctness, longest common prefix (LCP) statistics, and Burrows–Wheeler transform (BWT) run counts. After the last size, it calls [`summarize_results.py`](reporting/summarize_results.py) to put the tables together.

## 4. Find the generated files

We benchmarked 147 inputs and recorded 672 successful runs. The runner writes the counts to `results/summary.txt` and the tables to `results/`.

| File | What it contains |
| --- | --- |
| `results/benchmark_1kb.csv` through `results/benchmark_4Mb.csv` | Individual runs, split by sequence length |
| `results/benchmark_combined.csv` | All individual runs in one table |
| `results/benchmark_summary.csv` | Runtime, memory, and sequence metrics averaged by repeat class, length, and algorithm |
| `results/slowdown_summary.csv` | Runtime relative to the mean control runtime for the same length and algorithm |
| `results/metrics_summary.csv` | LCP and BWT statistics, with one row per dataset |

## Where to find the code

| Part of the project | Source files |
| --- | --- |
| Suffix-array constructors | [`naive.py`](algorithms/naive.py), [`manber_myers.py`](algorithms/manber_myers.py), [`larsson_sadakane.py`](algorithms/larsson_sadakane.py), [`sa_is.py`](algorithms/sa_is.py), and [`pfp.py`](algorithms/pfp.py) |
| Control and repeat inputs | [Control generator](data_preparation/generate_synethetic_control.py), [repeat generator](data_preparation/generate_synethetic_experimental.py), [dataset builder](data_preparation/make_dataset.py), and [prefix generator](data_preparation/generate_small_datasets.py) |
| Tests and benchmark runner | [`test_algorithms.py`](verification/test_algorithms.py), [`run_experiments.sh`](benchmarking/run_experiments.sh), and [`benchmark.py`](benchmarking/benchmark.py) |
| Metrics and output tables | [`compute_metrics.py`](reporting/compute_metrics.py) reads inputs and writes individual results. [`compute_metrics_full_pipeline.py`](reporting/compute_metrics_full_pipeline.py) computes the sequence metrics. [`summarize_results.py`](reporting/summarize_results.py) builds the combined tables. |
