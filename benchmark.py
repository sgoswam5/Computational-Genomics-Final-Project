
import argparse
import json
import os
import resource
import subprocess
import sys
import time
from pathlib import Path


#names of algorithms to benchmark
ALGORITHMS = [
    "naive",
    "manber_myers",
    "larsson_sadakane",
    "sais",
    "pfp"
]


def get_algorithm(name):

    #import the selected constructor
    if name == "naive":
        from naive import suffix_array_naive
        return suffix_array_naive

    elif name == "manber_myers":
        from manber_myers import suffix_array_manber_myers
        return suffix_array_manber_myers

    elif name == "larsson_sadakane":
        from larsson_sadakane import suffix_array_larsson_sadakane
        return suffix_array_larsson_sadakane

    elif name == "sais":
        from sa_is import suffix_array_sais
        return suffix_array_sais

    elif name == "pfp":
        from pfp import suffix_array_pfp
        return suffix_array_pfp

    else:
        raise ValueError(f"Unknown algorithm: {name}")

def get_memory():

    #get peak memory usage in MB (Linux/WSL)
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024


def run_constructor(path, algorithm_name):

    import numpy as np
    from pydivsufsort import divsufsort

    from compute_metrics import (
        read_sequence,
        get_metadata,
        compute_metrics
    )

    #read the DNA sequence
    sequence = read_sequence(path)

    #get the information about the dataset
    result = get_metadata(path, sequence)

    result["Algorithm"] = algorithm_name

    #get the selected constructor
    algorithm = get_algorithm(algorithm_name)

    #get memory usage before construction
    memory_before = get_memory()

    #start recording the runtime
    start_time = time.perf_counter()

    #construct the suffix array
    sa = algorithm(sequence)

    #stop recording the runtime
    end_time = time.perf_counter()

    #get peak memory usage after construction
    memory_after = get_memory()

    #calculate runtime and memory usage
    result["Runtime"] = end_time - start_time
    result["Peak_Memory_MB"] = memory_after
    result["Memory_Before_MB"] = memory_before
    result["Memory_Increase_MB"] = max(
        0, memory_after - memory_before
    )

    #convert the suffix array to numpy array
    sa = np.asarray(sa, dtype=np.int32)

    #construct reference suffix array for validation
    seq_bytes = np.frombuffer(
        sequence.encode("ascii"), dtype=np.uint8
    ).copy()

    reference_sa = divsufsort(seq_bytes)

    #check that the constructed suffix array is correct
    correct = np.array_equal(sa, reference_sa)

    result["Correct"] = bool(correct)

    if correct:

        #calculate LCP and BWT metrics
        metrics = compute_metrics(sequence, sa)

        result.update(metrics)
        result["Status"] = "success"

    else:
        result["Status"] = "incorrect"

    return result


def run_experiment(path, algorithm, timeout):

    #run each constructor in a separate process
    command = [
        sys.executable,
        str(Path(__file__).resolve()),
        "--worker",
        "--file", str(path),
        "--algorithm", algorithm
    ]

    #use one thread for the reference implementation
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"

    try:

        process = subprocess.run(
            command,
            capture_output=True,
            text=True,
            timeout=timeout,
            env=env
        )

        #check whether the process completed successfully
        if process.returncode != 0:

            return {
                "Dataset": str(path),
                "Algorithm": algorithm,
                "Status": "error",
                "Error": process.stderr.strip()
            }

        #read the results returned by the worker
        return json.loads(process.stdout.strip().splitlines()[-1])

    except subprocess.TimeoutExpired:

        #record timeouts without stopping other experiments
        return {
            "Dataset": str(path),
            "Algorithm": algorithm,
            "Status": "timeout",
            "Timeout_Seconds": timeout
        }


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument("--worker", action="store_true")
    parser.add_argument("--file", type=str)
    parser.add_argument("--algorithm", type=str)

    parser.add_argument(
        "--algorithms",
        nargs="+",
        choices=ALGORITHMS,
        default=ALGORITHMS
    )

    parser.add_argument(
        "--sizes",
        nargs="+",
        type=int,
        default=[1000000, 2000000, 4000000]
    )

    parser.add_argument(
        "--timeout",
        type=int,
        default=300
    )

    parser.add_argument(
        "--trials",
        type=int,
        default=1
    )

    parser.add_argument(
        "--output",
        default="data/benchmark_results.csv"
    )

    parser.add_argument(
        "--naive-max",
        type=int,
        default=100000
    )

    parser.add_argument(
        "--limit",
        type=int,
        default=None
    )

    args = parser.parse_args()

    #worker process runs one constructor on one sequence
    if args.worker:

        result = run_constructor(
            Path(args.file), args.algorithm
        )

        print(json.dumps(result))
        return

    from compute_metrics import (
        read_sequence,
        get_metadata,
        save_metrics
    )

    #define dataset directories
    controls_dir = Path("Datasets/Controls")
    experimental_dir = Path("Datasets/Experimental/data")

    #find all fasta files
    control_files = sorted(
        controls_dir.rglob("*.fa")
    )

    experimental_files = sorted(
        experimental_dir.rglob("*.fa")
    )

    files = control_files + experimental_files

    #filter files based on sequence length
    datasets = []

    for path in files:

        sequence = read_sequence(path)

        if len(sequence) in args.sizes:

            metadata = get_metadata(path, sequence)
            datasets.append((path, metadata))

    if args.limit is not None:
        datasets = datasets[:args.limit]

    if not datasets:
        raise FileNotFoundError("No matching FASTA files found")

    results = []

    total = (
        len(datasets) *
        len(args.algorithms) *
        args.trials
    )

    count = 0

    print("Number of datasets:", len(datasets))
    print("Number of experiments:", total)

    #run each algorithm on each dataset
    for path, metadata in datasets:

        for algorithm in args.algorithms:

            for trial in range(1, args.trials + 1):

                count += 1

                print(
                    f"[{count}/{total}] "
                    f"{path.parent.name}/{path.name} "
                    f"{algorithm} Trial {trial}",
                    flush=True
                )

                #skip very large inputs for the naive algorithm
                if (
                    algorithm == "naive" and
                    metadata["Length"] > args.naive_max
                ):

                    result = {
                        "Algorithm": algorithm,
                        "Status": "skipped"
                    }

                else:

                    #run the experiment
                    result = run_experiment(
                        path,
                        algorithm,
                        args.timeout
                    )

                #store the metadata and experiment results
                result = {**metadata, **result}
                result["Trial"] = trial

                results.append(result)

                #save results after each experiment
                save_metrics(results, args.output)

                print("Status:", result["Status"])

                if result["Status"] == "success":

                    print(
                        "Runtime:",
                        round(result["Runtime"], 4),
                        "seconds"
                    )

                    print(
                        "Peak Memory:",
                        round(result["Peak_Memory_MB"], 2),
                        "MB"
                    )

                    print("Correct:", result["Correct"])

                print()

    print("Finished all experiments")
    print("Results saved to", args.output)


if __name__ == "__main__":
    main()
