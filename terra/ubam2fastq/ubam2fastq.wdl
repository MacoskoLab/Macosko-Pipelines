version 1.0

# ubam2fastq Terra Pipeline
# Converts unaligned BAM shards back into Cell Ranger-named, per-lane FASTQs.
#
# Input is a gs:// folder, searched recursively for <BCL>.<RNA_INDEX>.unmapped.<N>.bam shards. The BCL and
# RNA index of every library come from the shard file names and decide where its FASTQs go.
#
# Workflow steps:
#   1. list_libraries  — list the folder, group shards into libraries by file name, assign S# within each BCL;
#                        fail fast on unexpected .bam names or if an output FASTQ already exists
#   2. get_shards      — scattered over libraries; the library's shard list and total size
#   3. convert_library — scattered over libraries; split each shard by read group (lane), samtools fastq,
#                        merge shards per lane, barcode QC against the 10x whitelist, upload
#
# Docker image: us-central1-docker.pkg.dev/velina-208320/terra/ubam2fastq:latest
# Default outputs: gs://{bucket}/fastqs/{BCL}/{RNA_INDEX}_S{n}_L00{lane}_R{1,2}_001.fastq.gz
#                  gs://{bucket}/fastqs/{BCL}/ubam2fastq_qc/{RNA_INDEX}_{barcode_qc.tsv,run_args.json,fastqs.txt}

# ---------------------------------------------------------------------------
# Task 1: list libraries, fail fast on existing outputs
# ---------------------------------------------------------------------------
task list_libraries {
  input {
    String ubam_folder
    String bucket
    String docker
  }

  String fastq_root = "gs://~{bucket}/fastqs"

  command <<<
    set -euo pipefail

    echo "====== list_libraries ======"
    folder="~{ubam_folder}"
    folder="${folder%/}"
    case "$folder" in
      gs://*) ;;
      *) echo "ERROR: ubam_folder must be a gs:// path, got: $folder" >&2; exit 1 ;;
    esac
    echo "folder: $folder"
    echo "output: ~{fastq_root}/<BCL>/"

    gcloud storage ls -l "$folder/**" > listing.txt \
      || { echo "ERROR: nothing found under $folder/" >&2; exit 1; }

    python3 /scripts/list_libraries.py --listing listing.txt --out-dir libs
    echo "libraries: $(wc -l < libs/libraries.tsv)"

    # Fail fast if any output already exists
    conflicts=0
    while IFS=$'\t' read -r bcl index sample n bytes; do
      if gcloud storage ls "~{fastq_root}/${bcl}/${index}_S*_L*_R1_001.fastq.gz" >/dev/null 2>&1; then
        echo "ERROR: FASTQs already exist for ${bcl} ${index}: ~{fastq_root}/${bcl}/${index}_S*_L*_R1_001.fastq.gz" >&2
        conflicts=$((conflicts + 1))
      fi
    done < libs/libraries.tsv
    if [ "$conflicts" -gt 0 ]; then
      echo "Delete the existing FASTQs or point ubam_folder at the libraries that are still missing." >&2
      exit 1
    fi
  >>>

  runtime {
    cpu:    1
    memory: "2 GB"
    disks:  "local-disk 10 HDD"
    docker: "~{docker}"
  }

  output {
    Array[String] bcls           = read_lines("libs/bcls.txt")
    Array[String] indexes        = read_lines("libs/indexes.txt")
    Array[String] sample_numbers = read_lines("libs/sample_numbers.txt")
    File          shards_tsv     = "libs/shards.tsv"
  }
}

# ---------------------------------------------------------------------------
# Task 2: the shards of one library and their total size (for disk sizing)
# ---------------------------------------------------------------------------
task get_shards {
  input {
    File   shards_tsv
    String bcl
    String index
    String docker
  }

  command <<<
    set -euo pipefail
    awk -F'\t' -v b="~{bcl}" -v i="~{index}" '$1 == b && $2 == i {print $3}' ~{shards_tsv} > shards.txt
    [ -s shards.txt ] || { echo "ERROR: no shards for ~{bcl} ~{index}" >&2; exit 1; }
    awk -F'\t' -v b="~{bcl}" -v i="~{index}" '$1 == b && $2 == i {s += $4} END {printf "%d\n", int(s / 1e9) + 1}' ~{shards_tsv} > input_GB.txt
    echo "~{bcl} ~{index}: $(wc -l < shards.txt) shards, $(cat input_GB.txt) GB"
  >>>

  runtime {
    cpu:    1
    memory: "2 GB"
    disks:  "local-disk 10 HDD"
    docker: "~{docker}"
  }

  output {
    File shard_list = "shards.txt"
    Int  input_GB   = read_int("input_GB.txt")
  }
}

# ---------------------------------------------------------------------------
# Task 3: convert one library
# ---------------------------------------------------------------------------
task convert_library {
  input {
    String  bcl
    String  bucket
    String  index
    String  sample_number
    File    shard_list
    Int     input_GB
    Boolean fail_on_xc_outside_whitelist
    String  whitelist
    Int     cpu                = 8
    Int     mem_GB             = 16
    # Shard FASTQ parts, the merged FASTQs and a shard's split BAMs are on disk together; BAM bytes ~ FASTQ.gz bytes
    Float   disk_multiplier    = 3.0
    String  docker
  }

  String fastq_root = "gs://~{bucket}/fastqs/~{bcl}"
  String stem       = "~{index}_S~{sample_number}"
  Int    disk_GB    = ceil(input_GB * disk_multiplier) + 50

  command <<<
    set -euo pipefail

    echo "====== convert_library ======"
    echo "bcl:      ~{bcl}"
    echo "index:    ~{index}  (S~{sample_number})"
    echo "shards:   $(wc -l < ~{shard_list})  (~{input_GB} GB)"
    echo "output:   ~{fastq_root}/~{stem}_L*_R{1,2}_001.fastq.gz"
    echo "cwd:      $(pwd)"
    df -h . | tail -1 | xargs -I{} echo "disk:     {}" || true
    echo "samtools: $(samtools --version | head -1)"

    # Fail fast if outputs already exist
    if gcloud storage ls "~{fastq_root}/~{index}_S*_L*_R1_001.fastq.gz" >/dev/null 2>&1; then
      echo "ERROR: FASTQs already exist: ~{fastq_root}/~{index}_S*_L*_R1_001.fastq.gz" >&2
      exit 1
    fi

    python3 /scripts/convert_library.py \
      --bcl           "~{bcl}" \
      --index         "~{index}" \
      --sample-number ~{sample_number} \
      --shard-list    "~{shard_list}" \
      --whitelist     "~{whitelist}" \
      --out-dir       out \
      --work-dir      work \
      --threads       ~{cpu} \
      ~{if fail_on_xc_outside_whitelist then "--fail-on-xc-outside-whitelist" else ""}

    echo "----- Uploading -----"
    n_local=$(ls out/*.fastq.gz | wc -l)
    ls out/*.fastq.gz | xargs -n1 basename | sed "s#^#~{fastq_root}/#" > "out/~{index}_fastqs.txt"
    gcloud storage cp out/*.fastq.gz "~{fastq_root}/"
    gcloud storage cp "out/~{index}_barcode_qc.tsv" "out/~{index}_run_args.json" "out/~{index}_fastqs.txt" "~{fastq_root}/ubam2fastq_qc/"

    n_remote=$(gcloud storage ls "~{fastq_root}/~{stem}_L*_R?_001.fastq.gz" | wc -l)
    if [ "$n_remote" -ne "$n_local" ]; then
      echo "ERROR: uploaded $n_remote FASTQs but expected $n_local" >&2
      exit 1
    fi
    echo "====== done: $n_remote FASTQs ======"
  >>>

  runtime {
    cpu:         cpu
    memory:      "~{mem_GB} GB"
    disks:       "local-disk ~{disk_GB} SSD"
    docker:      "~{docker}"
    preemptible: 0
  }

  output {
    File barcode_qc     = "out/~{index}_barcode_qc.tsv"
    File run_args       = "out/~{index}_run_args.json"
    File fastq_manifest = "out/~{index}_fastqs.txt"
  }
}

# ---------------------------------------------------------------------------
# Workflow
# ---------------------------------------------------------------------------
workflow ubam2fastq {
  input {
    # --- Required: a folder to search recursively for <BCL>.<RNA_INDEX>.unmapped.<N>.bam ---
    # e.g. gs://<bucket>/ubams/23KLTJLT4                       (a flow cell)
    #      gs://<bucket>/ubams/23KLTJLT4/v161_10X-GEMX-3P_SN_20u_rxn2   (one library)
    String ubam_folder

    # --- QC ---
    # If true, fail when any XC (corrected cell barcode) is outside the whitelist or missing. Default is
    # report-only: the FASTQs are built from the raw R1 sequence, which Cell Ranger corrects itself.
    Boolean fail_on_xc_outside_whitelist = false
    String  whitelist = "/scripts/3M-3pgex-may-2023.txt.gz"

    # --- Resource hints (can be overridden in Terra) ---
    Int   convert_cpu     = 8
    Int   convert_mem_GB  = 16
    Float disk_multiplier = 3.0

    # --- Infrastructure ---
    String docker = "us-central1-docker.pkg.dev/velina-208320/terra/ubam2fastq:latest"
    String bucket = "fc-secure-d99fbd65-eb27-4989-95b4-4cf559aa7d36"
  }

  call list_libraries {
    input:
      ubam_folder = ubam_folder,
      bucket      = bucket,
      docker      = docker,
  }

  scatter (i in range(length(list_libraries.bcls))) {
    call get_shards {
      input:
        shards_tsv = list_libraries.shards_tsv,
        bcl        = list_libraries.bcls[i],
        index      = list_libraries.indexes[i],
        docker     = docker,
    }

    call convert_library {
      input:
        bcl           = list_libraries.bcls[i],
        bucket        = bucket,
        index         = list_libraries.indexes[i],
        sample_number = list_libraries.sample_numbers[i],
        shard_list    = get_shards.shard_list,
        input_GB      = get_shards.input_GB,
        fail_on_xc_outside_whitelist = fail_on_xc_outside_whitelist,
        whitelist     = whitelist,
        cpu           = convert_cpu,
        mem_GB        = convert_mem_GB,
        disk_multiplier = disk_multiplier,
        docker        = docker,
    }
  }

  output {
    Array[File] fastq_manifests = convert_library.fastq_manifest
    Array[File] barcode_qc      = convert_library.barcode_qc
    Array[File] run_args        = convert_library.run_args
  }
}
