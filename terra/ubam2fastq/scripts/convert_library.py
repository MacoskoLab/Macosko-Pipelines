#!/usr/bin/env python3
"""Convert the uBAM shards of one library into per-lane Cell Ranger-named FASTQ pairs, plus barcode QC.

Inputs are `<BCL>.<index>.unmapped.<N>.bam` shards (queryname-sorted, paired, unaligned; flag 77 = R1,
141 = R2; R1 sequence = 16 bp cell barcode + 12 bp UMI; `XC` tag = *corrected* cell barcode). Each shard is
downloaded, split by read group, converted with `samtools fastq`, checked, and its barcodes are QC'd against
the 10x whitelist. The lane of a read group is the last dot-separated field of its `PU`
(`<BCL>.<i7>.<i5>.<lane>`). Shards are then concatenated per lane in numeric order into

    <out-dir>/<index>_S<sample>_L<lane>_R1_001.fastq.gz
    <out-dir>/<index>_S<sample>_L<lane>_R2_001.fastq.gz
    <out-dir>/<index>_barcode_qc.tsv
    <out-dir>/<index>_run_args.json

Only lanes that have reads are written. Any unexpected condition (unpaired reads, R1/R2 count mismatch,
reads without a read group, no shards, bad barcode length) stops the run.
"""
import argparse
import gzip
import json
import re
import shutil
import subprocess
import sys
import time
from collections import defaultdict
from multiprocessing import Pool
from pathlib import Path

import numpy as np

BC_LEN = 16
_CODE = np.full(256, 255, dtype=np.uint8)
for _i, _b in enumerate(b"ACGT"):
    _CODE[_b] = _i
_POWERS = (4 ** np.arange(BC_LEN - 1, -1, -1)).astype(np.uint32)

# Set once in the parent before the pool forks, so workers share it copy-on-write.
WHITELIST = None
ARGS = None


class Fatal(RuntimeError):
    """Unexpected condition; stops the run (raised, not sys.exit, so pool workers propagate it)."""


def die(msg):
    """Stop the run with a clear error message."""
    raise Fatal(msg)


def run(cmd, **kw):
    """subprocess.run with check=True and a readable failure."""
    try:
        return subprocess.run(cmd, check=True, text=True, **kw)
    except subprocess.CalledProcessError as e:
        die(f"command failed ({e.returncode}): {' '.join(map(str, cmd))}\n{e.stderr or ''}")


def encode(barcodes):
    """Encode 16-mer strings as uint32 (2 bits/base). Returns (codes, valid); valid is False where a base is not ACGT."""
    if not barcodes:
        return np.zeros(0, dtype=np.uint32), np.zeros(0, dtype=bool)
    arr = np.frombuffer("".join(barcodes).encode(), dtype=np.uint8).reshape(-1, BC_LEN)
    codes = _CODE[arr]
    valid = (codes != 255).all(axis=1)
    codes = np.where(codes == 255, 0, codes).astype(np.uint32)
    return (codes * _POWERS).sum(axis=1).astype(np.uint32), valid


def load_whitelist(path):
    """Load a 10x whitelist (one 16-mer per line, plain or .gz) as a sorted uint32 array."""
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as f:
        bcs = [line.strip() for line in f if line.strip()]
    bad = [b for b in bcs if len(b) != BC_LEN]
    if bad:
        die(f"whitelist {path} has {len(bad)} entries that are not {BC_LEN} bp (e.g. {bad[0]})")
    codes, valid = encode(bcs)
    if not valid.all():
        die(f"whitelist {path} contains non-ACGT barcodes")
    return np.sort(codes)


def not_in_whitelist(barcodes):
    """Count barcodes (strings) that are not in WHITELIST; barcodes containing N count as outside."""
    codes, valid = encode(barcodes)
    idx = np.searchsorted(WHITELIST, codes)
    idx[idx == len(WHITELIST)] = 0
    inside = valid & (WHITELIST[idx] == codes)
    return int((~inside).sum()), [b for b, ok in zip(barcodes, inside) if not ok]


def barcode_qc(bam, chunk=200_000):
    """Stream R1 records of a BAM and return barcode QC counts for that shard."""
    qc = dict(n_pairs=0, xc_missing=0, xc_ne_raw=0, xc_not_in_whitelist=0, raw_not_in_whitelist=0)
    examples = []
    proc = subprocess.Popen(["samtools", "view", "-f", "64", str(bam)], stdout=subprocess.PIPE, text=True)
    raws, xcs = [], []

    def flush():
        if not raws:
            return
        n_raw_out, _ = not_in_whitelist(raws)
        n_xc_out, ex = not_in_whitelist(xcs)
        qc["raw_not_in_whitelist"] += n_raw_out
        qc["xc_not_in_whitelist"] += n_xc_out
        qc["xc_ne_raw"] += sum(r != x for r, x in zip(raws, xcs))
        examples.extend(ex[: max(0, 10 - len(examples))])
        raws.clear()
        xcs.clear()

    for line in proc.stdout:
        f = line.rstrip("\n").split("\t")
        qc["n_pairs"] += 1
        xc = next((t[5:] for t in f[11:] if t.startswith("XC:Z:")), None)
        if xc is None:
            qc["xc_missing"] += 1
            continue
        if len(xc) != BC_LEN or len(f[9]) < BC_LEN:
            die(f"{bam}: read {f[0]} has XC={xc!r} (len {len(xc)}) / R1 length {len(f[9])}; expected {BC_LEN} bp barcodes")
        raws.append(f[9][:BC_LEN])
        xcs.append(xc)
        if len(raws) >= chunk:
            flush()
    flush()
    if proc.wait() != 0:
        die(f"samtools view failed on {bam}")
    return qc, examples


def flagcounts(bam):
    """Return (total, read1, read2) record counts of a BAM in one pass (QC-pass and QC-fail summed)."""
    out = run(["samtools", "flagstat", "-O", "tsv", str(bam)], capture_output=True).stdout
    counts = {}
    for line in out.splitlines():
        f = line.split("\t")
        if f[0].isdigit() and f[1].isdigit():  # skips the "<x>%\tN/A" percentage rows
            counts.setdefault(f[2].split()[0], int(f[0]) + int(f[1]))
    if not {"total", "read1", "read2"} <= counts.keys():
        die(f"cannot parse samtools flagstat output for {bam}:\n{out}")
    return counts["total"], counts["read1"], counts["read2"]


def read_group_lanes(bam):
    """Map read-group ID -> lane number from the `PU` field (`<BCL>.<i7>.<i5>.<lane>`) of the header."""
    header = run(["samtools", "view", "-H", str(bam)], capture_output=True).stdout
    lanes = {}
    for line in header.splitlines():
        if not line.startswith("@RG"):
            continue
        tags = dict(t.split(":", 1) for t in line.split("\t")[1:] if ":" in t)
        rg, pu = tags.get("ID"), tags.get("PU")
        lane = pu.split(".")[-1] if pu else ""
        if not rg or not lane.isdigit():
            die(f"{bam}: @RG line needs ID and a PU ending in a lane number: {line}")
        lanes[rg] = int(lane)
    if not lanes:
        die(f"{bam}: no @RG header lines, cannot determine lanes")
    return lanes


def fastq_lines(path):
    """Number of lines in a gzipped FASTQ."""
    p = subprocess.run(f"pigz -dc {path} | wc -l", shell=True, check=True, capture_output=True, text=True)
    return int(p.stdout)


def process_shard(job):
    """Download, split by read group, convert, verify and QC one shard.

    Returns (shard_number, parts, qc, examples); parts is a list of (lane, rg, r1_path, r2_path, n_pairs).
    """
    uri, num = job
    work = Path(ARGS.work_dir)
    bam = work / f"shard{num}.bam"
    if ARGS.local:
        bam.symlink_to(Path(uri).resolve())
    else:
        run(["gcloud", "storage", "cp", uri, str(bam)], capture_output=True)

    lanes = read_group_lanes(bam)
    total, n1, n2 = flagcounts(bam)
    if total != n1 + n2:
        die(f"{uri}: {total - n1 - n2} records are neither read 1 nor read 2")
    if n1 != n2:
        die(f"{uri}: {n1} read-1 vs {n2} read-2 records; shard is not fully paired")
    if n1 == 0:
        die(f"{uri}: no reads")

    qc, examples = barcode_qc(bam)
    if qc["n_pairs"] != n1:
        die(f"{uri}: QC saw {qc['n_pairs']} R1 records, expected {n1}")

    split = work / f"split{num}"
    split.mkdir()
    run(["samtools", "split", "-u", str(split / "unassigned.bam"), "-f", str(split / "%!.%."),
         "--output-fmt", "bam,level=1", str(bam)], capture_output=True)
    bam.unlink()  # symlink in --local mode, so the source is never removed
    unassigned = split / "unassigned.bam"
    if unassigned.exists() and flagcounts(unassigned)[0]:
        die(f"{uri}: {flagcounts(unassigned)[0]} records have no read group in the header")

    parts, n_done = [], 0
    for rg, lane in sorted(lanes.items(), key=lambda kv: (kv[1], kv[0])):
        rgbam = split / f"{rg}.bam"
        if not rgbam.exists():
            continue
        t, a, b = flagcounts(rgbam)
        if t == 0:
            continue
        if a != b or t != a + b:
            die(f"{uri}: read group {rg} (lane {lane}) is not fully paired ({a} R1 / {b} R2 / {t} total)")
        r1 = work / f"shard{num}.L{lane:03d}.{rg}.R1.fastq.gz"
        r2 = work / f"shard{num}.L{lane:03d}.{rg}.R2.fastq.gz"
        run(["samtools", "fastq", "-n", "-@", "1", "-c", "4", "-1", str(r1), "-2", str(r2), "-0", "/dev/null", "-s", "/dev/null",
             str(rgbam)], capture_output=True)
        for fq in (r1, r2):
            got = fastq_lines(fq)
            if got != 4 * a:
                die(f"{uri}: {fq.name} has {got // 4} reads, expected {a}")
        parts.append((lane, rg, r1, r2, a))
        n_done += a
    shutil.rmtree(split)
    if n_done != n1:
        die(f"{uri}: {n1} pairs in the shard but {n_done} in read groups declared in the header (reads with an undeclared RG?)")
    print(f"[{time.strftime('%H:%M:%S')}] shard {num}: {n1} pairs, lanes {sorted({p[0] for p in parts})}", flush=True)
    return num, parts, qc, examples


def main():
    global WHITELIST, ARGS
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--bcl", required=True)
    p.add_argument("--index", required=True, help="RNA index / library name, e.g. v173_10X-GEMX-3P_Pu_rxn7")
    p.add_argument("--sample-number", type=int, required=True, help="the S# in Cell Ranger FASTQ names")
    p.add_argument("--shard-list", required=True, help="text file, one shard URI (or path with --local) per line")
    p.add_argument("--whitelist", required=True)
    p.add_argument("--out-dir", required=True)
    p.add_argument("--work-dir", required=True)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--fail-on-xc-outside-whitelist", action="store_true")
    p.add_argument("--local", action="store_true", help="shards are local paths (testing); skip gcloud download")
    ARGS = p.parse_args()

    shards = [l.strip() for l in open(ARGS.shard_list) if l.strip()]
    if not shards:
        die(f"{ARGS.shard_list} lists no shards")
    pat = re.compile(r"\.unmapped\.(\d+)\.bam$")
    jobs = []
    for s in shards:
        m = pat.search(s)
        if not m:
            die(f"shard name does not match <BCL>.<index>.unmapped.<N>.bam: {s}")
        jobs.append((s, int(m.group(1))))
    jobs.sort(key=lambda j: j[1])
    if len({n for _, n in jobs}) != len(jobs):
        die("duplicate shard numbers in shard list")

    out, work = Path(ARGS.out_dir), Path(ARGS.work_dir)
    out.mkdir(parents=True, exist_ok=True)
    work.mkdir(parents=True, exist_ok=True)
    WHITELIST = load_whitelist(ARGS.whitelist)
    print(f"whitelist: {len(WHITELIST)} barcodes; {len(jobs)} shards; {ARGS.threads} workers", flush=True)

    with Pool(ARGS.threads) as pool:
        results = pool.map(process_shard, jobs, chunksize=1)

    # Concatenate per lane, shards in numeric order (concatenated gzip members are a valid gzip stream)
    by_lane = defaultdict(list)
    for num, parts, _, _ in sorted(results, key=lambda r: r[0]):
        for lane, rg, r1, r2, n in parts:
            by_lane[lane].append((r1, r2, n))
    pairs_per_lane = {}
    for lane in sorted(by_lane):
        stem = f"{ARGS.index}_S{ARGS.sample_number}_L{lane:03d}"
        for read, col in (("R1", 0), ("R2", 1)):
            dst_path = out / f"{stem}_{read}_001.fastq.gz"
            expected = 0
            with open(dst_path, "wb") as dst:
                for part in by_lane[lane]:
                    data = part[col].read_bytes()
                    expected += len(data)
                    dst.write(data)
                    part[col].unlink()
            if dst_path.stat().st_size != expected:
                die(f"{dst_path.name}: size {dst_path.stat().st_size} != sum of parts {expected}")
        pairs_per_lane[f"L{lane:03d}"] = sum(n for _, _, n in by_lane[lane])

    totals = {k: sum(r[2][k] for r in results) for k in results[0][2]}
    examples = [e for r in results for e in r[3]][:10]
    n = totals["n_pairs"]
    if sum(pairs_per_lane.values()) != n:
        die(f"{sum(pairs_per_lane.values())} pairs written but {n} read")

    cols = ["bcl", "index", "n_shards", *totals, "frac_xc_ne_raw", "frac_xc_not_in_whitelist", "frac_raw_not_in_whitelist",
            "pairs_per_lane", "example_xc_not_in_whitelist"]
    row = [ARGS.bcl, ARGS.index, len(jobs), *totals.values(), totals["xc_ne_raw"] / n, totals["xc_not_in_whitelist"] / n,
           totals["raw_not_in_whitelist"] / n, ";".join(f"{k}:{v}" for k, v in pairs_per_lane.items()), ",".join(examples)]
    (out / f"{ARGS.index}_barcode_qc.tsv").write_text("\t".join(cols) + "\n" + "\t".join(map(str, row)) + "\n")
    (out / f"{ARGS.index}_run_args.json").write_text(json.dumps(
        {**vars(ARGS), "shards": [j[0] for j in jobs], "totals": totals, "pairs_per_lane": pairs_per_lane}, indent=2) + "\n")
    print(f"done: {n} read pairs in {len(pairs_per_lane)} lanes -> {out}/{ARGS.index}_S{ARGS.sample_number}_L*_R{{1,2}}_001.fastq.gz", flush=True)

    if ARGS.fail_on_xc_outside_whitelist and (totals["xc_not_in_whitelist"] or totals["xc_missing"]):
        die(f"{totals['xc_not_in_whitelist']} XC values outside the whitelist and {totals['xc_missing']} reads without XC "
            f"(e.g. {examples[:3]}); see {ARGS.index}_barcode_qc.tsv")


if __name__ == "__main__":
    try:
        main()
    except Fatal as e:
        print(f"ERROR: {e}", file=sys.stderr)
        sys.exit(1)
