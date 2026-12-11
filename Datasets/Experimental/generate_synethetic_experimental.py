#!/usr/bin/env python3
"""
Synthetic repeat generator 

Generates ACGT-only FASTA files of an exact target length, one
repeat class per file, plus a JSON sidecar with every parameter, the seed, and the
ground-truth coordinates of every inserted repeat copy. 

-----------------------------------------------------------------------------------------
Usage by repeat type (sample parameters; any preset key can be changed with --set KEY=VALUE)
-----------------------------------------------------------------------------------------

  Each command writes <kind>_<tag>_<length>_s<seed>.fa plus a matching .json sidecar
  into --out. Unset keys keep the preset values in KINDS (see the `list` command).

  # SHORT TANDEM REPEATS (str): microsatellites, short motif, many loci, ~2% interruptions

  #   motif_len  motif length in bp            
  #   units_mean   mean copies per locus
  #   n_motifs   distinct motifs shared by loci 
  #   purity       1 - per-base interruption rate
  #   repeat_frac fraction of the sequence that is STR (1.0 = one wall-to-wall STR)

  run: 
  
  python generate_synethetic_experimental.py one str --length 4e6 --set motif_len=5 --set n_motifs=3 --set units_mean=40 --set purity=0.98 --set repeat_frac=0.03
  
  # LONG TANDEM REPEATS (tandem): alpha-satellite-like 171 bp monomers organised in HORs

  #   monomer_len  monomer length (171 = alpha satellite)   
  #   hor_monomers  monomers per HOR unit (1 = monomeric)
  #   monomer_div  divergence between monomer types         
  #   hor_div       divergence between HOR copies (~0.02 = 98% identical)
  #   exact_dup_frac  fraction of HOR copies that are exact duplicates (raises max LCP)
  #   repeat_frac  fraction of the sequence that is array   
  #   copies        fixed number of HOR copies (overrides repeat_frac)

  
  # INTERSPERSED REPEATS, SINE / Alu-like (alu): ~300 bp elements, ~10% of the genome

  #   consensus_len  element length            
  #   div_mean / div_sd  per-copy divergence ~ N(mean, sd) (age of copies)
  #   n_subfamilies  number of subfamilies     
  #   rc_frac            fraction inserted on the reverse strand
  #   repeat_frac    fraction of the sequence  
  #   consensus          FASTA path of a real consensus (e.g. AluY from Dfam)


  # INTERSPERSED REPEATS, LINE / L1-like (l1): ~6 kb elements, mostly 5'-truncated, ~17% of the genome

  #   consensus_len  full-length element (6000)   
  #   trunc_frac / trunc_mean  fraction 5'-truncated / mean kept length
  #   div_mean / div_sd  per-copy divergence      
  #   repeat_frac   fraction of the sequence


  # SEGMENTAL DUPLICATIONS (segdup): few, long (>1 kb), near-identical copies

  #   seg_len   segment length in bp               
  #   identity     pairwise identity of copies (0.90 - 1.0)
  #   copies    copies per family                   
  #   n_families   fixed number of families (else filled to repeat_frac)
  #   arrangement  dispersed | tandem               
  #   seg_len_sigma  log-normal spread of segment lengths


  # HAPLOTYPES (haplotypes): n near-identical copies of one locus (pangenome-like)

  #   n_haplotypes  number of copies    
  #   snv_rate  pairwise divergence between haplotypes
  
  Add --seeds 1 2 3 to any command for replicates, and --out <dir> to choose the output folder.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
from typing import Callable

import numpy as np

# --------------------------------------------------------------------------------------
# Sequence primitives. Encoding: A=0 C=1 G=2 T=3, so
#   complement = 3 - x,  transition = x ^ 2 (A<->G, C<->T),  transversion = x ^ 1 | x ^ 3
# --------------------------------------------------------------------------------------
ALPHABET = np.frombuffer(b"ACGT", dtype=np.uint8)
LOOKUP = np.full(256, 255, dtype=np.uint8)
for _i, _c in enumerate(b"ACGT"):
    LOOKUP[_c] = _i
    LOOKUP[_c + 32] = _i  # lowercase


def random_seq(rng: np.random.Generator, n: int, gc: float = 0.5) -> np.ndarray:
    if n <= 0:
        return np.zeros(0, dtype=np.uint8)
    at, cg = (1 - gc) / 2, gc / 2
    return rng.choice(4, size=n, p=[at, cg, cg, at]).astype(np.uint8)


def revcomp(s: np.ndarray) -> np.ndarray:
    return (3 - s)[::-1].copy()


def encode(text: str) -> np.ndarray:
    arr = LOOKUP[np.frombuffer(text.encode(), dtype=np.uint8)]
    return arr[arr != 255]  # drops N / IUPAC / whitespace


def mutate(rng, seq, rate, indel_ratio=0.1, ts_tv=2.0, gc=0.41, mean_indel_len=2.0):
    """Substitutions at per-site `rate` (Ts/Tv = ts_tv) plus indels at rate*indel_ratio."""
    s = seq.copy()
    n = s.size
    if n == 0 or rate <= 0:
        return s
    hits = np.flatnonzero(rng.random(n) < rate)
    if hits.size:
        is_ts = rng.random(hits.size) < ts_tv / (ts_tv + 1.0)
        tv = rng.choice(np.array([1, 3], dtype=np.uint8), size=hits.size)
        s[hits] = np.where(is_ts, s[hits] ^ 2, s[hits] ^ tv)
    k = rng.binomial(n, min(1.0, rate * indel_ratio)) if indel_ratio > 0 else 0
    if k:
        pos = np.unique(rng.integers(0, n, size=k))
        lens = rng.geometric(1.0 / mean_indel_len, size=pos.size)
        is_ins = rng.random(pos.size) < 0.5
        pieces, prev = [], 0
        for p, ln, ins in zip(pos, lens, is_ins):
            if p < prev:  # inside a previous deletion
                continue
            pieces.append(s[prev:p])
            if ins:
                pieces.append(random_seq(rng, int(ln), gc))
                prev = p
            else:
                prev = min(n, p + int(ln))
        pieces.append(s[prev:])
        s = np.concatenate(pieces)
    return s


def maybe_rc(rng, s, rc_frac):
    if rc_frac > 0 and rng.random() < rc_frac:
        return revcomp(s), "-"
    return s, "+"


# --------------------------------------------------------------------------------------
# Assembly helpers
# --------------------------------------------------------------------------------------
class Builder:
    """Concatenates pieces and records feature coordinates (0-based, half-open)."""

    def __init__(self):
        self.parts, self.features, self.pos = [], [], 0

    def add(self, arr, label=None, strand="+", **meta):
        if arr.size == 0:
            return
        if label is not None:
            self.features.append(
                dict(start=self.pos, end=self.pos + int(arr.size), label=label, strand=strand, **meta)
            )
        self.parts.append(arr)
        self.pos += int(arr.size)

    def build(self):
        return np.concatenate(self.parts) if self.parts else np.zeros(0, dtype=np.uint8)


def fill_elements(make: Callable[[int], tuple], target_bp: int):
    """Call make(i) -> (arr, label, strand, meta) until target_bp is reached exactly
    (the last element is trimmed)."""
    elems, total, i = [], 0, 0
    while total < target_bp:
        arr, label, strand, meta = make(i)
        if arr.size == 0:
            i += 1
            continue
        take = min(arr.size, target_bp - total)
        if take < arr.size:
            # keep the 3' end for "+" elements (as truncation does), else the 5' end
            arr = arr[-take:] if strand == "+" else arr[:take]
            meta = dict(meta, trimmed=True)
        elems.append((arr, label, strand, meta))
        total += arr.size
        i += 1
    return elems, total


def intersperse(rng, L, elements, gc, tsd_range=None):
    """Insert elements at random points of a random background so that the final
    length is exactly L. Optional target-site duplications (TSDs) flank each insertion."""
    tsd = [int(rng.integers(tsd_range[0], tsd_range[1] + 1)) if tsd_range else 0 for _ in elements]
    inserted = sum(e[0].size for e in elements) + sum(tsd)
    B = L - inserted
    if B < 0:
        raise ValueError(f"repeats ({inserted} bp) exceed target length {L}; lower repeat_frac")
    bg = random_seq(rng, B, gc)
    lo = max(tsd) if tsd else 0
    if B < lo:  # no room for TSDs
        tsd, lo = [0] * len(elements), 0
        bg = random_seq(rng, L - sum(e[0].size for e in elements), gc)
        B = bg.size
    pts = np.sort(rng.integers(lo, B + 1, size=len(elements)))
    b, prev = Builder(), 0
    for (arr, label, strand, meta), p, t in zip(elements, pts, tsd):
        b.add(bg[prev:p])
        b.add(arr, label, strand, **meta)
        if t:
            b.add(bg[p - t:p])  # target-site duplication: same bases on both sides
        prev = p
    b.add(bg[prev:])
    seq = b.build()
    assert seq.size == L, (seq.size, L)
    return seq, b.features


# --------------------------------------------------------------------------------------
# Generators. Each returns (seq: uint8 array of length L, features: list[dict]).
# --------------------------------------------------------------------------------------
def gen_random(rng, L, gc=0.5):
    return random_seq(rng, L, gc), []


def _is_primitive(m: np.ndarray) -> bool:
    k = m.size
    return not any(k % d == 0 and np.array_equal(m, np.roll(m, d)) for d in range(1, k))


def gen_str(rng, L, motif_len=5, n_motifs=3, motifs=None, units_mean=40, min_units=5,
            purity=0.98, repeat_frac=0.03, rc_frac=0.5, gc=0.41, ts_tv=2.0):
    """Microsatellites. Loci draw a motif from a shared pool (the same motif at many loci
    makes cross-locus LCPs), a random phase, Poisson(units_mean) units, and point
    interruptions at rate 1-purity. repeat_frac=1 gives one wall-to-wall STR (worst case)."""
    if motifs:
        pool = [encode(m) for m in motifs]
    else:
        pool, seen, tries = [], set(), 0
        while len(pool) < n_motifs and tries < 10000:
            tries += 1
            m = random_seq(rng, motif_len, gc)
            key = min(bytes(np.roll(m, r)) for r in range(motif_len))  # rotation-canonical
            if (motif_len == 1 or _is_primitive(m)) and key not in seen:
                seen.add(key)
                pool.append(m)

    def make(i):
        mi = int(rng.integers(len(pool)))
        m = np.roll(pool[mi], int(rng.integers(pool[mi].size)))
        units = max(min_units, int(rng.poisson(units_mean)))
        arr = mutate(rng, np.tile(m, units), 1 - purity, indel_ratio=0.0, ts_tv=ts_tv, gc=gc)
        arr, strand = maybe_rc(rng, arr, rc_frac)
        return arr, "STR", strand, dict(motif=bytes(ALPHABET[pool[mi]]).decode(), units=units)

    elems, _ = fill_elements(make, int(round(repeat_frac * L)))
    order = rng.permutation(len(elems))
    return intersperse(rng, L, [elems[i] for i in order], gc)


def gen_tandem(rng, L, monomer_len=171, hor_monomers=12, monomer_div=0.25, hor_div=0.02,
               exact_dup_frac=0.0, copies=None, repeat_frac=1.0, indel_ratio=0.05,
               ts_tv=2.0, gc=0.39):
    """Alpha-satellite-like HOR array. k monomer types are diverged from one ancestral
    monomer (pairwise monomer_div); the HOR unit is their concatenation; HOR copies are
    star-mutated from the unit (pairwise hor_div). exact_dup_frac: fraction of copies that
    are exact duplicates of their left neighbour (recent unequal crossover); this raises
    max LCP without changing the typical divergence. hor_monomers=1 gives a monomeric array."""
    anc = random_seq(rng, monomer_len, gc)
    monos = [mutate(rng, anc, monomer_div / 2, indel_ratio, ts_tv, gc) for _ in range(hor_monomers)]
    unit = np.concatenate(monos)
    explicit = copies is not None
    if not explicit:
        copies = max(1, math.ceil(repeat_frac * L / unit.size) + 1)  # +1: indels can shrink
    reps, b = [], Builder()
    for c in range(copies):
        if c > 0 and exact_dup_frac > 0 and rng.random() < exact_dup_frac:
            reps.append(reps[-1])
        else:
            reps.append(mutate(rng, unit, hor_div / 2, indel_ratio, ts_tv, gc))
        b.add(reps[-1], "HOR", "+", copy=c)
    array, feats = b.build(), b.features
    target = min(array.size, L) if explicit else min(array.size, L, int(round(repeat_frac * L)))
    if target == L:
        return array[:L], [dict(f, end=min(f["end"], L)) for f in feats if f["start"] < L]
    array = array[:target]
    feats = [dict(f, end=min(f["end"], target)) for f in feats if f["start"] < target]
    bg_left = int(rng.integers(0, L - array.size + 1))
    left = random_seq(rng, bg_left, gc)
    right = random_seq(rng, L - array.size - bg_left, gc)
    feats = [dict(f, start=f["start"] + bg_left, end=f["end"] + bg_left) for f in feats]
    return np.concatenate([left, array, right]), feats


def _load_consensus(path):
    with open(path) as fh:
        return encode("".join(l.strip() for l in fh if not l.startswith(">")))


def gen_interspersed(rng, L, family="alu", consensus=None, consensus_len=282,
                     n_subfamilies=3, subfamily_div=0.02, div_mean=0.08, div_sd=0.04,
                     div_min=0.0, div_max=0.35, trunc_frac=0.0, trunc_mean=1000,
                     polyA=(10, 40), polyA_purity=0.9, tsd=(7, 20), repeat_frac=0.10,
                     rc_frac=0.5, indel_ratio=0.1, ts_tv=2.0, gc=0.41):
    """Retrotransposon family (Alu or L1). Consensus -> n_subfamilies (diagnostic
    divergence subfamily_div) -> copies, each diverged from its subfamily consensus by
    ~N(div_mean, div_sd). L1 copies are 5'-truncated with prob trunc_frac (keep the 3'
    end; length ~ Exp(trunc_mean)). A-rich tail and TSDs are added. Pass consensus=<FASTA>
    (e.g. AluY / L1HS from Dfam) for real internal structure; otherwise a random one."""
    cons = _load_consensus(consensus) if consensus else random_seq(rng, consensus_len, gc)
    subs = [mutate(rng, cons, subfamily_div, indel_ratio, ts_tv, gc) for _ in range(n_subfamilies)]
    label = family.upper()

    def make(i):
        si = int(rng.integers(n_subfamilies))
        src = subs[si]
        truncated = trunc_frac > 0 and rng.random() < trunc_frac
        if truncated:
            keep = int(min(src.size, max(50, rng.exponential(trunc_mean))))
            src = src[-keep:]
        d = float(np.clip(rng.normal(div_mean, div_sd) if div_sd > 0 else div_mean, div_min, div_max))
        body = mutate(rng, src, d, indel_ratio, ts_tv, gc)
        if polyA:
            tail = np.zeros(int(rng.integers(polyA[0], polyA[1] + 1)), dtype=np.uint8)
            tail = mutate(rng, tail, 1 - polyA_purity, 0.0, ts_tv, gc)
            body = np.concatenate([body, tail])
        body, strand = maybe_rc(rng, body, rc_frac)
        return body, label, strand, dict(subfamily=si, div=round(d, 4), truncated=bool(truncated))

    elems, _ = fill_elements(make, int(round(repeat_frac * L)))
    return intersperse(rng, L, elems, gc, tuple(tsd) if tsd else None)


def gen_segdup(rng, L, n_families=None, copies=2, seg_len=20000, seg_len_sigma=0.0,
               identity=0.98, arrangement="dispersed", repeat_frac=0.5, rc_frac=0.5,
               indel_ratio=0.1, ts_tv=2.0, gc=0.41):
    """Segmental duplications. Each family is a random segment (length ~ LogNormal around
    seg_len if seg_len_sigma > 0) present in `copies` copies at pairwise `identity`.
    arrangement='tandem' places a family's copies back to back; 'dispersed' scatters them.
    If n_families is None, families are added until repeat_frac of L is reached."""
    branch = (1 - identity) / 2
    target = L if n_families is not None else int(round(repeat_frac * L))
    elems, total, fam = [], 0, 0
    while (n_families is None and total < target) or (n_families is not None and fam < n_families):
        ln = int(seg_len * math.exp(rng.normal(0, seg_len_sigma))) if seg_len_sigma > 0 else int(seg_len)
        src = random_seq(rng, max(1000, ln), gc)
        fam_copies = []
        for c in range(copies):
            arr = mutate(rng, src, branch, indel_ratio, ts_tv, gc)
            arr, strand = maybe_rc(rng, arr, rc_frac) if c > 0 else (arr, "+")
            fam_copies.append((arr, "SD", strand, dict(family=fam, copy=c)))
        if arrangement == "tandem":
            b = Builder()
            for arr, lab, st, meta in fam_copies:
                b.add(arr, lab, st, **meta)
            elems.append((b.build(), "SD_cluster", "+", dict(family=fam, sub=b.features)))
        else:
            elems.extend(fam_copies)
        total += sum(e[0].size for e in fam_copies)
        fam += 1
    if total > L:
        raise ValueError(f"SDs ({total} bp) exceed L={L}; lower seg_len/copies/repeat_frac")
    order = rng.permutation(len(elems))
    seq, feats = intersperse(rng, L, [elems[i] for i in order], gc)
    out = []  # expand tandem clusters into per-copy features
    for f in feats:
        if f["label"] == "SD_cluster":
            out.extend(dict(s, start=s["start"] + f["start"], end=s["end"] + f["start"]) for s in f["sub"])
        else:
            out.append(f)
    return seq, out


def gen_haplotypes(rng, L, n_haplotypes=8, snv_rate=0.001, indel_ratio=0.1, ts_tv=2.0, gc=0.41,
                   reference=None):
    """n_haplotypes copies of one locus at pairwise divergence snv_rate (star phylogeny:
    private variants only, no shared population structure), concatenated to length L."""
    ref_len = math.ceil(L / n_haplotypes)
    ref = _load_consensus(reference)[:ref_len] if reference else random_seq(rng, ref_len, gc)
    b = Builder()
    for h in range(n_haplotypes):
        b.add(mutate(rng, ref, snv_rate / 2, indel_ratio, ts_tv, gc), "HAP", "+", haplotype=h)
    seq = b.build()
    if seq.size < L:
        seq = np.concatenate([seq, random_seq(rng, L - seq.size, gc)])
    seq = seq[:L]
    feats = [dict(f, end=min(f["end"], L)) for f in b.features if f["start"] < L]
    return seq, feats


# --------------------------------------------------------------------------------------
# Presets (one per class) and one-at-a-time sweeps
# --------------------------------------------------------------------------------------
KINDS: dict[str, tuple[Callable, dict]] = {
    "random": (gen_random, dict(gc=0.5)),
    "str": (gen_str, dict(motif_len=5, n_motifs=3, units_mean=40, purity=0.98, repeat_frac=0.03)),
    "tandem": (gen_tandem, dict(monomer_len=171, hor_monomers=12, monomer_div=0.25, hor_div=0.02,
                                repeat_frac=1.0)),
    "alu": (gen_interspersed, dict(family="alu", consensus_len=282, div_mean=0.08, div_sd=0.04,
                                   trunc_frac=0.0, repeat_frac=0.10)),
    "l1": (gen_interspersed, dict(family="l1", consensus_len=6000, div_mean=0.10, div_sd=0.05,
                                  trunc_frac=0.95, trunc_mean=1000, repeat_frac=0.17)),
    "segdup": (gen_segdup, dict(copies=2, seg_len=20000, identity=0.98, repeat_frac=0.5)),
    "haplotypes": (gen_haplotypes, dict(n_haplotypes=8, snv_rate=0.001)),
}

# Extra overrides applied to every sweep of a kind, so only the swept parameter varies.
SWEEP_BASE = {
    "alu": dict(div_sd=0.0),
    "l1": dict(div_sd=0.0),
    "str": dict(n_motifs=1),
}

SWEEPS = {
    "str": {
        "motif_len": [1, 2, 3, 4, 5, 6],
        "units_mean": [10, 20, 40, 100, 400],
        "purity": [1.0, 0.99, 0.97, 0.93, 0.85],
        "repeat_frac": [0.03, 0.1, 0.3, 0.6, 1.0],
    },
    "tandem": {
        "hor_div": [0.0, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1],
        "hor_monomers": [1, 2, 4, 8, 16, 34],
        "repeat_frac": [0.1, 0.25, 0.5, 1.0],
        "exact_dup_frac": [0.0, 0.05, 0.2, 0.5],
    },
    "alu": {
        "div_mean": [0.01, 0.03, 0.06, 0.10, 0.15, 0.20],
        "repeat_frac": [0.05, 0.10, 0.20, 0.40],
        "rc_frac": [0.0, 0.5, 1.0],
    },
    "l1": {
        "trunc_frac": [0.0, 0.5, 0.95],
        "div_mean": [0.01, 0.05, 0.10, 0.20],
        "repeat_frac": [0.05, 0.17, 0.35],
    },
    "segdup": {
        "identity": [0.90, 0.95, 0.98, 0.99, 0.999, 1.0],
        "seg_len": [1000, 5000, 20000, 100000],
        "copies": [2, 3, 5, 10],
        "repeat_frac": [0.1, 0.25, 0.5, 0.9],
    },
    "haplotypes": {
        "n_haplotypes": [2, 4, 8, 16, 32],
        "snv_rate": [0.0001, 0.001, 0.005, 0.01],
    },
}


def generate(kind, L, seed=0, **overrides):
    func, defaults = KINDS[kind]
    params = {**defaults, **overrides}
    rng = np.random.default_rng(seed)
    seq, feats = func(rng, int(L), **params)
    return seq, feats, params


# --------------------------------------------------------------------------------------
# I/O
# --------------------------------------------------------------------------------------
def fmt_len(L):
    L = int(L)
    if L % 1_000_000 == 0:
        return f"{L // 1_000_000}Mb"
    if L % 1000 == 0:
        return f"{L // 1000}kb"
    return f"{L}bp"


def write_fasta(path, name, seq, width=80, desc=""):
    data = ALPHABET[seq].tobytes()
    with open(path, "wb") as fh:
        fh.write(f">{name} {desc}".rstrip().encode() + b"\n")
        for i in range(0, len(data), width):
            fh.write(data[i:i + width] + b"\n")


def emit(out_dir, kind, L, seed, overrides, tag=None):
    seq, feats, params = generate(kind, L, seed, **overrides)
    os.makedirs(out_dir, exist_ok=True)
    name = f"{kind}_{tag}_{fmt_len(L)}_s{seed}" if tag else f"{kind}_{fmt_len(L)}_s{seed}"
    fa = os.path.join(out_dir, name + ".fa")
    repeat_bp = int(sum(f["end"] - f["start"] for f in feats))
    gc = float(np.isin(seq, (1, 2)).mean())
    write_fasta(fa, name, seq, desc=f"kind={kind} len={seq.size} seed={seed}")
    meta = dict(name=name, kind=kind, length=int(seq.size), seed=seed, params=params,
                repeat_bp=repeat_bp, repeat_frac_realized=repeat_bp / seq.size,
                gc_realized=gc, n_features=len(feats), features=feats)
    with open(os.path.join(out_dir, name + ".json"), "w") as fh:
        json.dump(meta, fh, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))
    print(f"{fa}\t{seq.size} bp\trepeat={repeat_bp / seq.size:.3f}\tfeatures={len(feats)}")
    return fa


def parse_value(v):
    try:
        return json.loads(v)
    except json.JSONDecodeError:
        return v


def parse_sets(pairs):
    out = {}
    for p in pairs or []:
        k, _, v = p.partition("=")
        out[k.strip()] = parse_value(v.strip())
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    def common(p, multi_len=True):
        if multi_len:
            p.add_argument("--lengths", nargs="+", type=float, default=[1e6, 2e6, 4e6])
        p.add_argument("--out", default="data/synthetic")
        p.add_argument("--seeds", nargs="+", type=int, default=[0], help="replicate seeds")
        p.add_argument("--set", action="append", metavar="KEY=VALUE", help="override a parameter")

    p = sub.add_parser("presets", help="one file per kind at preset parameters")
    common(p)
    p.add_argument("--kinds", nargs="+", default=list(KINDS))

    p = sub.add_parser("sweep", help="vary one parameter of one kind")
    p.add_argument("kind", choices=list(KINDS))
    p.add_argument("param")
    p.add_argument("--values", nargs="+", type=parse_value, default=None)
    common(p)

    p = sub.add_parser("sweep-all", help="run every sweep in SWEEPS")
    common(p)

    p = sub.add_parser("one", help="a single file")
    p.add_argument("kind", choices=list(KINDS))
    p.add_argument("--length", type=float, default=1e6)
    common(p, multi_len=False)

    sub.add_parser("list", help="show kinds, presets and sweeps")

    a = ap.parse_args(argv)
    if a.cmd == "list":
        for k, (f, d) in KINDS.items():
            print(f"{k:11s} preset={d}\n{'':11s} sweeps={list(SWEEPS.get(k, {}))}")
        return

    extra = parse_sets(a.set)
    if a.cmd == "presets":
        for k in a.kinds:
            for L in a.lengths:
                for s in a.seeds:
                    emit(a.out, k, L, s, extra)
    elif a.cmd == "one":
        for s in a.seeds:
            tag = "_".join(f"{k}-{v}" for k, v in extra.items()) or None
            emit(a.out, a.kind, a.length, s, extra, tag=tag)
    elif a.cmd in ("sweep", "sweep-all"):
        jobs = ([(a.kind, a.param, a.values or SWEEPS[a.kind][a.param])] if a.cmd == "sweep"
                else [(k, p, v) for k, ps in SWEEPS.items() for p, v in ps.items()])
        for kind, param, values in jobs:
            base = {**SWEEP_BASE.get(kind, {}), **extra}
            for v in values:
                for L in a.lengths:
                    for s in a.seeds:
                        emit(os.path.join(a.out, f"sweep_{kind}_{param}"), kind, L, s,
                             {**base, param: v}, tag=f"{param}-{v}")


if __name__ == "__main__":
    main()