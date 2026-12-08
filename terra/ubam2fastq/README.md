# ubam2fastq Workflow

Converts unaligned BAM (uBAM) shards back into Cell Ranger-ready, per-lane FASTQs, so they can go straight into `terra/cellranger-count.wdl`.

Give it a `gs://` folder. It finds every `<BCL>.<RNA_INDEX>.unmapped.<N>.bam` shard under it, reads the BCL and RNA index from the file names, and writes each library's FASTQs to `fastqs/<BCL>/`.

This directory contains: a WDL, a `scripts/` directory the WDL uses, the 10x barcode whitelist used for QC, and a Dockerfile that containerizes them so Terra can pull the image directly from our repo.

---

## Expected input

The folder is searched recursively. It can be a whole flow cell (`ubams/23KLTJLT4`), one library (`ubams/23KLTJLT4/v161_10X-GEMX-3P_SN_20u_rxn2`), or `ubams/` itself.

Every uBAM shard (a `.bam` whose name contains `.unmapped.`) must be named `<BCL>.<RNA_INDEX>.unmapped.<N>.bam` (no dots inside the BCL or RNA index), e.g. `23KLTJLT4.v161_10X-GEMX-3P_SN_20u_rxn2.unmapped.1.bam` gives BCL `23KLTJLT4` and RNA index `v161_10X-GEMX-3P_SN_20u_rxn2`. Everything else is ignored: non-`.bam` files (`*.bam_list`, `*.split_bam_report`, metrics, logs, ...) and `.bam` files that are not uBAM shards, such as the aligned `<index>.<N>.bam` files under `GRCh38.../alignment/`. A library's shard numbers must run contiguously from 0 (e.g. `0..66`); a gap means a missing shard and stops the run.

The shards are expected to be as produced by the McCarroll-lab pipeline (SplitBamByCell):

- unaligned, queryname-sorted, paired: flag 77 = read 1, 141 = read 2
- read 1 sequence is the raw 28 bp 10x read (16 bp cell barcode + 12 bp UMI); read 2 is the cDNA read
- one `@RG` per lane whose `PU` ends in the lane number (`<BCL>.<i7>.<i5>.<lane>`); each read carries its `RG`
- `XC` tag = *corrected* cell barcode (used only for QC; FASTQs are built from the raw read sequence)

---

## Inputs

| Argument | Description |
|---|---|
| `ubam_folder` | A `gs://` folder searched recursively for uBAM shards (see above). |
| `fail_on_xc_outside_whitelist` | Boolean. If `true`, fail when any `XC` is outside the whitelist or missing. Defaults to `false` (report only; Cell Ranger corrects the raw barcodes itself). |
| `whitelist` | Path inside the image to the barcode whitelist. Defaults to `/scripts/3M-3pgex-may-2023.txt.gz` (GEM-X 3' v4). |
| `convert_cpu` / `convert_mem_GB` | CPUs (shards processed in parallel) and memory for each library conversion. Defaults 8 / 16. |
| `disk_multiplier` | Disk = `ceil(total shard GB * disk_multiplier) + 50` GB. Defaults to 3 (peak use is about 1.3x the shard size plus a few GB per worker). |
| `docker` | Docker image to use. Defaults to the standard ubam2fastq image. |
| `bucket` | GCS bucket for outputs. Defaults to the standard Terra bucket. |

Fast failure occurs if `ubam_folder` is not a `gs://` path or contains no shards, if a uBAM shard name does not match the naming pattern, if the same shard appears twice, if a library's shard numbers have a gap, or if FASTQs for a library already exist (`fastqs/<BCL>/<RNA_INDEX>_S*_L*_R1_001.fastq.gz`). To finish a partly converted flow cell, point `ubam_folder` at the missing libraries.

---

## Outputs

Per library, written to `gs://<bucket>/fastqs/<BCL>/`:

- `<RNA_INDEX>_S<n>_L<lane>_R1_001.fastq.gz` and `..._R2_001.fastq.gz`, one pair per lane that has reads (`L001`, `L002`, ...), named so `cellranger count --sample=<RNA_INDEX>` and `submit.py` (`fastq_match: "_S"`) work unchanged. Libraries stay separate samples.
- `ubam2fastq_qc/<RNA_INDEX>_barcode_qc.tsv` — barcode QC (below).
- `ubam2fastq_qc/<RNA_INDEX>_run_args.json` — the arguments, shard list and read counts used for the run.
- `ubam2fastq_qc/<RNA_INDEX>_fastqs.txt` — the FASTQ URIs written.

`S<n>` is the 1-based rank of the library among the libraries found for its BCL in this run (natural order, so `rxn2` precedes `rxn10`). It only labels the files; Cell Ranger does not use it. Running a subset of a flow cell therefore numbers that subset from 1; since a library's FASTQs are never overwritten, a later run can produce another `S1` for a different library, which is harmless because the sample name is the RNA index.

The lane of each read comes from its read group (`PU` field), so the output lanes are the sequencing lanes. Shards are concatenated in numeric order (1, 2, ..., 10), R1 and R2 in the same order, so read names stay paired.

Not produced: `I1`/`I2` index reads (not in the uBAMs; Cell Ranger does not need them) and the demultiplexing stats files that come with the original BCL-convert output.

---

## Checks during conversion

Each shard must be fully paired (every record is read 1 or read 2, equal counts, also within each read group), non-empty, every read must belong to a read group declared in the header, and the FASTQ line counts must match the BAM; merged files are checked against the sum of their parts. Any failure stops the task.

## Barcode QC

`<RNA_INDEX>_barcode_qc.tsv` has one row per library:

| Column | Meaning |
|---|---|
| `n_pairs` | Read pairs converted |
| `xc_missing` | Reads with no `XC` tag |
| `xc_ne_raw`, `frac_xc_ne_raw` | Reads whose `XC` differs from the raw first 16 bp of R1 (i.e. were corrected) |
| `xc_not_in_whitelist` | Reads whose `XC` is not in the whitelist (the pipeline's corrected barcode, not the raw one) |
| `raw_not_in_whitelist` | Reads whose raw R1 barcode is not in the whitelist (sequencing errors; expected) |
| `pairs_per_lane` | Read pairs per output lane, e.g. `L001:54;L002:10` |
| `example_xc_not_in_whitelist` | Up to 10 example barcodes |

In the test shard (first 44 read pairs of one library) `XC` equals the raw barcode for 43/44 reads, and 10/44 `XC` values (all uncorrected) are outside `3M-3pgex-may-2023`, so `XC` is **not** whitelist-restricted. That is why `fail_on_xc_outside_whitelist` defaults to `false`. The test shard is the first tile edge of the lane, so check the real rates in your first `barcode_qc.tsv`.

---

## Notes

- `3M-3pgex-may-2023.txt.gz` (from Cell Ranger 8.0.1) is the whitelist for GEM-X 3' v4. Other chemistries need a different whitelist file and `whitelist` input.
- Libraries are converted in parallel (one VM per library); shards within a library in parallel across `convert_cpu` workers.
- Splitting by read group writes a temporary BAM per lane for each shard; this is included in `disk_multiplier`.

## Testing

`bash test/run_local_test.sh` runs the listing and conversion scripts locally (no Terra; needs `samtools`, `pigz`, `python3` + `numpy`) on a 2-shard library built from the real test records plus simulated pairs in three lanes with planted barcode problems. `miniwdl check ubam2fastq.wdl` validates the WDL.

Build and push the image from this directory: `docker build -t us-central1-docker.pkg.dev/velina-208320/terra/ubam2fastq:latest .`
