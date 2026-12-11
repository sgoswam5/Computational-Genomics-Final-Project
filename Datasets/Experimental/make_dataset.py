#!/usr/bin/env python3
"""
Build the full synthetic repeat dataset in one command.

Usage (run from the folder containing generate_synethetic_experimental.py):

RUN THESE, THAT'S IT:

    python make_dataset.py --length 1e6 --out data/synthetic_1Mb
    python make_dataset.py --length 2e6 --out data/synthetic_2Mb
    python make_dataset.py --length 4e6 --out data/synthetic_4Mb

For each repeat type, writes 3 replicates with identical (default/preset) parameters
and seeds 1, 2, 3:

    data/synthetic/
        STR_1.fa        STR_2.fa        STR_3.fa         short tandem repeats      (str)
        TANDEM_1.fa     TANDEM_2.fa     TANDEM_3.fa      alpha-satellite HOR array (tandem)
        SINE_1.fa       SINE_2.fa       SINE_3.fa        Alu-like interspersed     (alu)
        LINE_1.fa       LINE_2.fa       LINE_3.fa        L1-like interspersed      (l1)
        SEGDUP_1.fa     SEGDUP_2.fa     SEGDUP_3.fa      segmental duplications    (segdup)
        HAPLOTYPE_1.fa  HAPLOTYPE_2.fa  HAPLOTYPE_3.fa   pangenome-like haplotypes (haplotypes)

Each FASTA has a .json sidecar of the same name (parameters, seed, repeat coordinates),
and manifest.tsv lists every file.

"""

import argparse
import importlib.util
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

# output prefix -> generator kind (in the order they appear in the generator's usage)
TYPES = {
    "STR": "str",
    "TANDEM": "tandem",
    "SINE": "alu",
    "LINE": "l1",
    "SEGDUP": "segdup",
    "HAPLOTYPE": "haplotypes",
}


def load_generator(path):
    spec = importlib.util.spec_from_file_location("repeat_generator", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--length", type=float, default=1e6, help="sequence length in bp (default 1e6)")
    ap.add_argument("--seeds", nargs="+", type=int, default=[1, 2, 3])
    ap.add_argument("--out", default="data/synthetic")
    ap.add_argument("--generator", default=os.path.join(HERE, "generate_synethetic_experimental.py"))
    a = ap.parse_args()

    gen = load_generator(a.generator)
    L = int(a.length)
    os.makedirs(a.out, exist_ok=True)
    rows = []

    for prefix, kind in TYPES.items():
        for seed in a.seeds:
            name = f"{prefix}_{seed}"
            seq, feats, params = gen.generate(kind, L, seed)
            repeat_bp = int(sum(f["end"] - f["start"] for f in feats))

            gen.write_fasta(os.path.join(a.out, name + ".fa"), name, seq,
                            desc=f"kind={kind} len={seq.size} seed={seed}")
            meta = dict(name=name, kind=kind, length=int(seq.size), seed=seed, params=params,
                        repeat_bp=repeat_bp, repeat_frac_realized=repeat_bp / seq.size,
                        gc_realized=float(np.isin(seq, (1, 2)).mean()),
                        n_features=len(feats), features=feats)
            with open(os.path.join(a.out, name + ".json"), "w") as fh:
                json.dump(meta, fh, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))

            rows.append((name, kind, seed, seq.size, repeat_bp / seq.size, len(feats)))
            print(f"{name + '.fa':18s} {kind:11s} seed={seed}  {seq.size:,} bp  "
                  f"repeat={repeat_bp / seq.size:.3f}  features={len(feats)}")

    with open(os.path.join(a.out, "manifest.tsv"), "w") as fh:
        fh.write("file\tkind\tseed\tlength\trepeat_frac\tn_features\n")
        for name, kind, seed, n, rf, nf in rows:
            fh.write(f"{name}.fa\t{kind}\t{seed}\t{n}\t{rf:.4f}\t{nf}\n")
    print(f"\n{len(rows)} FASTA files written to {os.path.abspath(a.out)}")


if __name__ == "__main__":
    main()