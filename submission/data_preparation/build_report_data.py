#!/usr/bin/env python3
"""
build_report_data.py: extract real repeat-rich windows from T2T-CHM13 for the benchmark.

    python -m data_preparation.build_report_data                  # 1/2/4 Mb, 2 windows per repeat class
    python -m data_preparation.build_report_data --sizes 1        # only 1 Mb
    python -m data_preparation.build_report_data --n 1            # one window per class and size

Output (default Datasets/Real/data):

    data/
      1Mb/, 2Mb/, 4Mb/   STR_1..n  HSAT_1..n  TANDEM_1..n  SINE_1..n  LINE_1..n  SEGDUP_1..n
                         (.fa + .json, same naming as the synthetic set so that
                          compute_metrics.get_metadata reads class, replicate and repeat fraction)
      manifest.tsv       one row per FASTA: coordinates and repeat composition
      README.md          layout, sources, selection rules
    downloads/           cached source files (re-runs skip finished downloads)

Windows come from T2T-CHM13v2.0 (UCSC hs1), chr1-22 + X. For each class and size, the
n highest-coverage non-overlapping windows (100 kb sliding step) according to:
    STR     RepeatMasker Simple_repeat + Low_complexity
    HSAT    HSat2 / HSat3 arrays                (T2T censat v2.1)
    TANDEM  alpha-satellite HOR arrays          (T2T censat v2.1)
    SINE    RepeatMasker SINE/Alu
    LINE    RepeatMasker LINE/L1
    SEGDUP  T2T segmental-duplication annotation
The class's coverage of the window is written as repeat_frac_realized in the .json file.
All sequences are uppercase ACGT only (windows containing N are skipped).

Requirements:
    pip install numpy twobitreader
"""

import argparse
import gzip
import json
import os
import shutil
import sys
import time
import urllib.request
from array import array
from collections import defaultdict

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REAL_DIR = os.path.join(os.path.dirname(HERE), "Datasets", "Real")

URLS = {
    "hs1.2bit": "https://hgdownload.soe.ucsc.edu/goldenPath/hs1/bigZips/hs1.2bit",
    "hs1.repeatMasker.out.gz": "https://hgdownload.soe.ucsc.edu/goldenPath/hs1/bigZips/hs1.repeatMasker.out.gz",
    "chm13v2.0_censat_v2.1.bed": "https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/annotation/chm13v2.0_censat_v2.1.bed",
    "chm13v2.0_SD.bed": "https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/annotation/chm13v2.0_SD.bed",
}

BIN = 100_000
CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
CLASSES = ["STR", "HSAT", "TANDEM", "SINE", "LINE", "SEGDUP"]


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


# ===================================================================== downloads
def download(name, dl_dir):
    path = os.path.join(dl_dir, name)
    if os.path.exists(path) and os.path.getsize(path) > 0:
        return path
    url = URLS[name]
    log(f"downloading {url}")
    tmp = path + ".part"
    req = urllib.request.Request(url, headers={"User-Agent": "build_report_data/1.0"})
    with urllib.request.urlopen(req) as r, open(tmp, "wb") as fh:
        total = int(r.headers.get("Content-Length") or 0)
        done, last = 0, 0
        while True:
            chunk = r.read(1 << 22)
            if not chunk:
                break
            fh.write(chunk)
            done += len(chunk)
            if total and done - last > total / 20:
                last = done
                print(f"    {done / 1e6:,.0f} / {total / 1e6:,.0f} MB", flush=True)
    os.replace(tmp, path)
    return path


def write_fasta(path, name, seq, desc=""):
    with open(path, "w") as fh:
        fh.write(f">{name} {desc}".rstrip() + "\n")
        for i in range(0, len(seq), 80):
            fh.write(seq[i:i + 80] + "\n")


# ===================================================================== annotations
def read_rmsk(path):
    """RepeatMasker .out -> track -> chrom -> (starts, ends) as compact arrays."""
    tr = {k: defaultdict(lambda: (array("q"), array("q"))) for k in ("SINE", "LINE", "STR")}
    with (gzip.open(path, "rt") if path.endswith(".gz") else open(path)) as fh:
        for line in fh:
            f = line.split()
            if len(f) < 11 or not f[0].isdigit():
                continue
            cls = f[10]
            key = ("SINE" if cls == "SINE/Alu" else
                   "LINE" if cls == "LINE/L1" else
                   "STR" if cls in ("Simple_repeat", "Low_complexity") else None)
            if key:
                a = tr[key][f[4]]
                a[0].append(int(f[5]) - 1)
                a[1].append(int(f[6]))
    return tr


def read_bed(path, keep=lambda name: True):
    tr = defaultdict(lambda: (array("q"), array("q")))
    with open(path) as fh:
        for line in fh:
            if line.startswith(("#", "track", "browser")) or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if keep(f[3].lower() if len(f) > 3 else ""):
                tr[f[0]][0].append(int(f[1]))
                tr[f[0]][1].append(int(f[2]))
    return tr


# ===================================================================== window scoring
def bin_coverage(track, chrom_len):
    """Merge intervals per chromosome, then bp covered per 100 kb bin."""
    cov = {}
    for c, L in chrom_len.items():
        arr = np.zeros(-(-L // BIN), dtype=np.int64)
        if c in track and len(track[c][0]):
            s = np.frombuffer(track[c][0], dtype=np.int64)
            e = np.frombuffer(track[c][1], dtype=np.int64)
            o = np.argsort(s, kind="stable")
            s, e = s[o], np.minimum(e[o], L)
            runmax = np.maximum.accumulate(e)
            new = np.ones(s.size, dtype=bool)
            new[1:] = s[1:] > runmax[:-1]
            gid = np.cumsum(new) - 1
            ms = s[new]
            me = np.zeros(ms.size, dtype=np.int64)
            np.maximum.at(me, gid, e)
            bs, be = ms // BIN, (me - 1) // BIN
            one = bs == be
            np.add.at(arr, bs[one], (me - ms)[one])
            for s1, e1, b1, b2 in zip(ms[~one], me[~one], bs[~one], be[~one]):
                arr[b1] += (b1 + 1) * BIN - s1
                arr[b2] += e1 - b2 * BIN
                arr[b1 + 1:b2] += BIN
        cov[c] = arr
    return cov


def window_frac(cov, chrom_len, wb):
    """Fraction of each wb-bin window covered; index i = window starting at bin i."""
    out = {}
    for c, arr in cov.items():
        nfull = chrom_len[c] // BIN
        if nfull >= wb:
            cs = np.concatenate([[0], np.cumsum(arr[:nfull])])
            out[c] = (cs[wb:] - cs[:-wb]) / (wb * BIN)
    return out


def ranked_windows(frac, wb):
    """Yield non-overlapping (chrom, start, end, score), highest coverage first."""
    cands = [(v, c, i) for c, sc in frac.items() for i, v in enumerate(sc)]
    cands.sort(key=lambda t: -t[0])
    used = defaultdict(list)
    for v, c, i in cands:
        if v <= 0:
            return
        if any(abs(i - j) < wb for j in used[c]):
            continue
        used[c].append(i)
        yield c, i * BIN, (i + wb) * BIN, float(v)


# ===================================================================== build
def build(sizes, n, out_root, dl_dir):
    import twobitreader

    tb_path = download("hs1.2bit", dl_dir)
    rm_path = download("hs1.repeatMasker.out.gz", dl_dir)
    cs_path = download("chm13v2.0_censat_v2.1.bed", dl_dir)
    sd_path = download("chm13v2.0_SD.bed", dl_dir)

    genome = twobitreader.TwoBitFile(tb_path)
    sizes_all = genome.sequence_sizes()
    chrom_len = {c: sizes_all[c] for c in CHROMS if c in sizes_all}

    log("parsing RepeatMasker (a few minutes) ...")
    rm = read_rmsk(rm_path)
    hor = read_bed(cs_path, lambda n: "hor" in n and not n.startswith(("dhor", "mon")))
    hsat = read_bed(cs_path, lambda n: n.startswith(("hsat2", "hsat3")))
    sd = read_bed(sd_path)
    if not any(len(v[0]) for v in hor.values()):
        sys.exit("no HOR rows matched in the censat BED; check its name column")
    tracks = {"STR": rm["STR"], "HSAT": hsat, "TANDEM": hor,
              "SINE": rm["SINE"], "LINE": rm["LINE"], "SEGDUP": sd}

    log("computing per-bin coverage ...")
    covs = {k: bin_coverage(v, chrom_len) for k, v in tracks.items()}

    manifest = []
    for mb in sizes:
        size, tag = int(mb * 1_000_000), f"{mb:g}Mb"
        wb = size // BIN
        frac = {k: window_frac(cv, chrom_len, wb) for k, cv in covs.items()}
        outdir = os.path.join(out_root, tag)
        os.makedirs(outdir, exist_ok=True)
        for cls in CLASSES:
            k = 0
            for c, s, e, score in ranked_windows(frac[cls], wb):
                seq = genome[c][s:e].upper()
                if len(seq) != size or seq.count("N"):
                    continue
                k += 1
                name = f"{cls}_{k}"
                coord = f"{c}:{s}-{e}"
                write_fasta(os.path.join(outdir, name + ".fa"), name, seq, f"T2T-CHM13v2.0 {coord}")
                comp = {t: round(float(frac[t][c][s // BIN]), 4) for t in CLASSES}
                with open(os.path.join(outdir, name + ".json"), "w") as fh:
                    json.dump(dict(name=name, kind=cls, length=size, seed=k,
                                   source="T2T-CHM13v2.0 (UCSC hs1)", chrom=c, start=s, end=e,
                                   repeat_frac_realized=comp[cls], composition=comp), fh, indent=1)
                manifest.append(dict(size=tag, file=f"{tag}/{name}.fa", cls=cls, chrom=c,
                                     start=s, end=e, length=size,
                                     **{f"frac_{t}": v for t, v in comp.items()}))
                log(f"{tag} {name:9s} {coord:28s} {cls}={comp[cls]:.2f}")
                if k == n:
                    break
            if k < n:
                log(f"WARNING: only {k} {cls} windows found at {tag}")
    return manifest


# ===================================================================== outputs
def write_manifest(out_root, rows):
    cols = ["size", "file", "cls", "chrom", "start", "end", "length"] + [f"frac_{t}" for t in CLASSES]
    with open(os.path.join(out_root, "manifest.tsv"), "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")


def write_readme(out_root):
    with open(os.path.join(out_root, "README.md"), "w") as fh:
        fh.write(f"# Real CHM13 repeat windows\n\nBuilt {time.strftime('%Y-%m-%d %H:%M')} with "
                 f"`python {' '.join(sys.argv)}`\n\n")
        fh.write(__doc__.split("Requirements")[0])
        fh.write("\n## Sources\n\n")
        for k, u in URLS.items():
            fh.write(f"- {k}: {u}\n")
        fh.write("\nSee manifest.tsv for the coordinates and repeat composition of every window.\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=os.path.join(REAL_DIR, "data"))
    ap.add_argument("--downloads", default=os.path.join(REAL_DIR, "downloads"))
    ap.add_argument("--sizes", nargs="+", type=float, default=[1, 2, 4], help="window sizes in Mb")
    ap.add_argument("--n", type=int, default=2, help="windows per class and size")
    ap.add_argument("--clean", action="store_true", help="delete --out before building")
    a = ap.parse_args()

    if a.clean and os.path.isdir(a.out):
        shutil.rmtree(a.out)
    os.makedirs(a.out, exist_ok=True)
    os.makedirs(a.downloads, exist_ok=True)

    manifest = build(a.sizes, a.n, a.out, a.downloads)
    write_manifest(a.out, manifest)
    write_readme(a.out)
    log(f"done: {len(manifest)} FASTA files under {os.path.abspath(a.out)} (see manifest.tsv)")


if __name__ == "__main__":
    main()
