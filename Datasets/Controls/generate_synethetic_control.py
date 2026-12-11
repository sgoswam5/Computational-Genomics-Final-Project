'''
Truest control
Creates a randomized uniform ATGC sequence (control 1)
with parameters for length and seed, and writes it to a FASTA file.



how to use
python Datasets/Controls/generate_synethetic_control.py

flags
-n --length: length of the sequence to generate (in bp) (default 4,000,000)
-s --seed: random seed for reproducibility (default 42)
-o --output: output FASTA file path (default control_uniform.fa)


eg: python .\Datasets\Controls\generate_synethetic_control.py -s 1 -o Datasets/Controls/synthetic_control_1.fa
(this has seed 1 and name synthetic_control_1.fa)
'''


import argparse

import numpy as np


def generate_uniform_sequence(length, seed):
    rng = np.random.default_rng(seed)
    return np.frombuffer(b"ATGC", dtype=np.uint8)[rng.integers(0, 4, size=length)].tobytes().decode()


def write_fasta(seq, path, header, width=60):
    with open(path, "w") as f:
        f.write(f">{header}\n")
        for i in range(0, len(seq), width):
            f.write(seq[i:i + width] + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Generate a uniform random ATGC control FASTA.")
    parser.add_argument("-n", "--length", type=int, default=4_000_000)
    parser.add_argument("-s", "--seed", type=int, default=42)
    parser.add_argument("-o", "--output", default="control_uniform.fa")
    args = parser.parse_args()

    seq = generate_uniform_sequence(args.length, args.seed)
    write_fasta(seq, args.output, f"control_uniform length={args.length} seed={args.seed}")
    print(f"Wrote {args.length} bp to {args.output}")
