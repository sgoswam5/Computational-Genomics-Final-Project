#!/bin/bash

#we used AI to help write and revise this benchmark bash script
set -e

#run from the project root so the default paths work
cd "$(dirname "$0")/.."

#use the same thread settings as the synthetic benchmarks
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

#pass command line arguments to the benchmark script
exec python -u -m benchmarking.benchmark_real "$@"
