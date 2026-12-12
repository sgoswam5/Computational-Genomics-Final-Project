#!/bin/bash

#we used AI to help write and revise this benchmark bash script
set -e
set -o pipefail

cd "$(dirname "$0")/.."

#use a single thread for all experiments
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

#set the number of trials for each experiment
trials=1

#create directories for the results
mkdir -p results/logs

#save terminal output to a text file
exec > >(tee -a results/logs/experiments_all.txt) 2>&1

echo "Starting experiments: $(date)"

#save system information
uname -a
lscpu
free -h
python --version
python -m pip freeze > results/environment.txt

#test the correctness of the algorithms
echo "Testing algorithms"
python -m verification.test_algorithms

#generate the smaller datasets
echo "Generating small datasets"
python -m data_preparation.generate_small_datasets

#run a preliminary experiment
echo "Running preliminary experiment"

python -u -m benchmarking.benchmark \
    --algorithms manber_myers larsson_sadakane sais pfp \
    --sizes 1000000 \
    --limit 1 \
    --trials 1 \
    --timeout 300 \
    --output results/preliminary.csv

#check that the preliminary experiments were successful
python - <<'PY'
import pandas as pd

df = pd.read_csv("results/preliminary.csv")

if len(df) != 4 or not df["Status"].eq("success").all():
    raise SystemExit("Preliminary experiment failed")
PY

#sequence lengths to test
sizes=(1000 10000 50000 100000 1000000 2000000 4000000)
labels=(1kb 10kb 50kb 100kb 1Mb 2Mb 4Mb)

#run the experiments for each sequence length
for i in "${!sizes[@]}"; do

    size=${sizes[$i]}
    label=${labels[$i]}

    #only run naive on the smaller datasets
    if [ "$size" -le 100000 ]; then
        algorithms=(naive manber_myers larsson_sadakane sais pfp)
        timeout=120
    else
        algorithms=(manber_myers larsson_sadakane sais pfp)
        timeout=300
    fi

    echo ""
    echo "Running experiments for $label"
    echo "Algorithms: ${algorithms[*]}"

    #run each algorithm on the datasets of the current size
    python -u -m benchmarking.benchmark \
        --algorithms "${algorithms[@]}" \
        --sizes "$size" \
        --trials "$trials" \
        --timeout "$timeout" \
        --output "results/benchmark_${label}.csv"

    echo "Finished experiments for $label"

done

#combine and summarize the results
echo "Summarizing results"
python -m reporting.summarize_results

echo "Finished all experiments: $(date)"
