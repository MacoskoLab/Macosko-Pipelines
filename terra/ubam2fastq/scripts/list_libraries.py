#!/usr/bin/env python3
"""Group uBAM shards found under a folder into libraries, using the shard file names.

Input is the output of `gcloud storage ls -l "<folder>/**"`. A `.bam` whose name contains `.unmapped.` is a
uBAM shard and must be named `<BCL>.<RNA_INDEX>.unmapped.<N>.bam`; the BCL and RNA index are taken from the
name. Other `.bam` files (e.g. aligned BAMs in an `alignment/` folder) are not uBAMs and are ignored. The run
stops if a shard name does not match, the same shard appears twice, a library's shard numbers are not
contiguous from 0 (a missing shard would silently drop cells), or there are no shards at all.

Writes to --out-dir:
    libraries.tsv   bcl, index, sample_number, n_shards, bytes   (one row per library)
    shards.tsv      bcl, index, uri, bytes                        (one row per shard)
    bcls.txt, indexes.txt, sample_numbers.txt                     (one line per library, same order, for WDL)

sample_number is the 1-based rank of the library among the libraries of its BCL (natural order of the
RNA index), used as the `S#` in Cell Ranger FASTQ names.
"""
import argparse
import re
import sys
from collections import defaultdict
from pathlib import Path

NAME = re.compile(r"^([^.]+)\.([^.]+)\.unmapped\.(\d+)\.bam$")


def natural_key(s):
    """Sort key that orders embedded integers numerically (rxn2 before rxn10)."""
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", s)]


def parse_listing(path):
    """Yield (uri, bytes) for every .bam in a `gcloud storage ls -l` listing."""
    for line in open(path):
        f = line.split()
        if len(f) != 3 or f[0].startswith("TOTAL"):
            continue
        size, _, uri = f
        if uri.endswith(".bam"):
            yield uri, int(size)


def group(entries):
    """Group (uri, bytes) entries into {(bcl, index): [(shard_number, uri, bytes)]}; non-uBAM .bam files are skipped."""
    libs = defaultdict(list)
    seen = {}
    for uri, size in entries:
        if ".unmapped." not in uri.rsplit("/", 1)[-1]:
            continue
        m = NAME.match(uri.rsplit("/", 1)[-1])
        if not m:
            raise SystemExit(f"ERROR: {uri} does not match <BCL>.<RNA_INDEX>.unmapped.<N>.bam")
        bcl, index, num = m.group(1), m.group(2), int(m.group(3))
        if (bcl, index, num) in seen:
            raise SystemExit(f"ERROR: shard {bcl}.{index}.unmapped.{num}.bam found twice:\n  {seen[(bcl, index, num)]}\n  {uri}")
        seen[(bcl, index, num)] = uri
        libs[(bcl, index)].append((num, uri, size))
    if not libs:
        raise SystemExit("ERROR: no *.unmapped.<N>.bam shards found")
    for (bcl, index), shards in libs.items():
        nums = {n for n, _, _ in shards}
        missing = sorted(set(range(max(nums) + 1)) - nums)
        if missing:
            raise SystemExit(f"ERROR: {bcl} {index}: shards numbered 0..{max(nums)} but {len(missing)} missing: "
                             f"{missing[:20]}{' ...' if len(missing) > 20 else ''}")
    return libs


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--listing", required=True)
    p.add_argument("--out-dir", required=True)
    a = p.parse_args()

    libs = group(parse_listing(a.listing))
    order = sorted(libs, key=lambda k: (natural_key(k[0]), natural_key(k[1])))
    rank = defaultdict(int)
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    rows, shard_rows = [], []
    for bcl, index in order:
        rank[bcl] += 1
        shards = sorted(libs[(bcl, index)])
        rows.append((bcl, index, rank[bcl], len(shards), sum(s[2] for s in shards)))
        shard_rows += [(bcl, index, uri, size) for _, uri, size in shards]
    (out / "libraries.tsv").write_text("".join("\t".join(map(str, r)) + "\n" for r in rows))
    (out / "shards.tsv").write_text("".join("\t".join(map(str, r)) + "\n" for r in shard_rows))
    for name, col in (("bcls", 0), ("indexes", 1), ("sample_numbers", 2)):
        (out / f"{name}.txt").write_text("".join(f"{r[col]}\n" for r in rows))
    for bcl, index, s, n, size in rows:
        print(f"{bcl}\t{index}\tS{s}\t{n} shards\t{size / 1e9:.2f} GB", file=sys.stderr)


if __name__ == "__main__":
    main()
