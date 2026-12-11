
#!/bin/bash

#set up the experiment environment
set -e
set -o pipefail

cd "$(dirname "$0")"

#use a single thread
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

#create output directories
mkdir -p results
mkdir -p results/logs

#save all terminal output to a text file
exec > >(tee -a results/logs/experiments.txt) 2>&1

echo "========================================"
echo "Computational Genomics Experiments"
echo "Started: $(date)"
echo "========================================"

#record system information
echo "System information:"
uname -a
lscpu
free -h
python --version

#record installed packages
python -m pip freeze > results/environment.txt

#validate the constructors
echo ""
echo "Running correctness tests"
python test_algorithms.py

#generate smaller datasets
echo ""
echo "Generating small datasets"
python generate_small_datasets.py

#experiment 0: preliminary pipeline test
echo ""
echo "========================================"
echo "Experiment 0: Preliminary Test"
echo "========================================"

python -u benchmark.py \
    --algorithms naive manber_myers larsson_sadakane \
    --sizes 1000000 \
    --limit 1 \
    --trials 1 \
    --timeout 300 \
    --output results/preliminary.csv

#experiment 1: all algorithms on 1kb sequences
echo ""
echo "========================================"
echo "Experiment 1: 1kb Sequences"
echo "========================================"

python -u benchmark.py \
    --algorithms naive manber_myers larsson_sadakane \
    --sizes 1000 \
    --trials 1 \
    --timeout 120 \
    --output results/benchmark_1kb.csv

#experiment 2: all algorithms on 10kb sequences
echo ""
echo "========================================"
echo "Experiment 2: 10kb Sequences"
echo "========================================"

python -u benchmark.py \
    --algorithms naive manber_myers larsson_sadakane \
    --sizes 10000 \
    --trials 1 \
    --timeout 120 \
    --output results/benchmark_10kb.csv

#experiment 3: all algorithms on 50kb sequences
echo ""
echo "========================================"
echo "Experiment 3: 50kb Sequences"
echo "========================================"

python -u benchmark.py \
    --algorithms naive manber_myers larsson_sadakane \
    --sizes 50000 \
    --trials 1 \
    --timeout 120 \
    --output results/benchmark_50kb.csv

#experiment 4: all algorithms on 100kb sequences
echo ""
echo "========================================"
echo "Experiment 4: 100kb Sequences"
echo "========================================"

python -u benchmark.py \
    --algorithms naive manber_myers larsson_sadakane \
    --sizes 100000 \
    --trials 1 \
    --timeout 120 \
    --output results/benchmark_100kb.csv

#experiment 5: 1Mb sequences
echo ""
echo "========================================"
echo "Experiment 5: 1Mb Sequences"
echo "========================================"

python -u benchmark.py \
    --algorithms manber_myers larsson_sadakane \
    --sizes 1000000 \
    --trials 1 \
    --timeout 300 \
    --output results/benchmark_1Mb.csv

#experiment 6: 2Mb sequences
echo ""
echo "========================================"
echo "Experiment 6: 2Mb Sequences"
echo "========================================"

python -u benchmark.py \
    --algorithms manber_myers larsson_sadakane \
    --sizes 2000000 \
    --trials 1 \
    --timeout 300 \
    --output results/benchmark_2Mb.csv

#experiment 7: 4Mb sequences
echo ""
echo "========================================"
echo "Experiment 7: 4Mb Sequences"
echo "========================================"

python -u benchmark.py \
    --algorithms manber_myers larsson_sadakane \
    --sizes 4000000 \
    --trials 1 \
    --timeout 300 \
    --output results/benchmark_4Mb.csv

#combine the experiment results
echo ""
echo "Combining experiment results"

python summarize_results.py

echo ""
echo "========================================"
echo "All experiments finished"
echo "Finished: $(date)"
echo "========================================"
