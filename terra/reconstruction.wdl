version 1.0

task recon {
    input {
        String bcl
        String index
        Int mem_GB
        Int disk_GB
        Int bc1
        Int bc2
        Int lanes
        String params
        String docker
        String bucket
        Float downsample_prop
        String branch
        Int? pr
        String? subfolder
        String? selection
    }
    command <<<
    set -euo pipefail

    # Resolve the git ref to pull scripts from: a PR number (refs/pull/<n>/head) wins,
    # otherwise ~{branch} is used as a raw ref (branch/tag name or commit SHA).
    BRANCH="~{branch}"
    PR="~{default="" pr}"
    if [ -n "$PR" ]; then REF="refs/pull/$PR/head"; else REF="$BRANCH"; fi

    # A selection is a curated subset of the beads, living in its own subfolder alongside
    # the full reconstruction it was cut from. Resolved here because it decides whether the
    # tools/ scripts below are needed at all.
    SELECTION="~{default="" selection}"

    # Download the entire reconstruction/ folder for this ref into the working dir
    # (recon-count.jl includes other .jl files, so fetching individual files is not enough)
    wget -q -O repo.tar.gz "https://codeload.github.com/MacoskoLab/Macosko-Pipelines/tar.gz/$REF"
    mkdir repo && tar xzf repo.tar.gz -C repo --strip-components=1
    cp repo/reconstruction/* .

    # tools/ is only needed to build a selection. Guarded so that a plain run never fails
    # over scripts it will not execute, and so a selection run says why if they are absent.
    if [ -n "$SELECTION" ]; then
        cp repo/tools/puck-select.py repo/tools/subset-matrix.py . 2>/dev/null || {
            echo "ERROR: tools/puck-select.py + tools/subset-matrix.py are not present at ref '$REF'"
            echo "       commit and push them, or point branch/pr at a ref that has them"
            exit 1; }
    fi

    rm -rf repo repo.tar.gz

    # PY, resolve_subfolder, run_dir, replay_selection, selection_diameter_flag, run_knn, run_recon
    source ./recon-common.sh

    BUCKET="~{bucket}"
    fastq_dir="gs://$BUCKET/fastqs/~{bcl}"

    SUBFOLDER=$(resolve_subfolder "$BRANCH" "$PR" "~{default="" subfolder}")

    base_dir=$(run_dir "$BUCKET" "~{bcl}" "~{index}" "~{lanes}")
    root_dir="$base_dir"   # un-namespaced: the finished base run a branch/PR reads from
    if [ -n "$SUBFOLDER" ]; then
        base_dir="$base_dir/$SUBFOLDER"
    fi

    # The selection subfolder is appended after the PR/branch one, so a PR test and a
    # selection compose rather than clobbering each other.
    if [ -n "$SELECTION" ]; then work_dir="$base_dir/$SELECTION"; else work_dir="$base_dir"; fi

    echo "==================== START RECONSTRUCTION ===================="
    echo "Output directory: $work_dir"

    # True when $1 holds a complete recon-count.jl output set matching the requested barcode
    # counts. The greps are guarded because a missing key would otherwise trip set -e.
    count_cached() {
        local dir="$1" meta m1 m2
        for f in matrix.csv.gz sb1.txt.gz sb2.txt.gz metadata.csv; do
            gsutil -q stat "$dir/$f" || return 1
        done
        meta=$(gcloud storage cat "$dir/metadata.csv")
        m1=$(grep -m1 '^R1_barcodes_manual,' <<< "$meta" | cut -d',' -f2 || true)
        m2=$(grep -m1 '^R2_barcodes_manual,' <<< "$meta" | cut -d',' -f2 || true)
        [ -n "$m1" ] && [ -n "$m2" ] && [ "$m1" -eq ~{bc1} ] && [ "$m2" -eq ~{bc2} ]
    }

    ##### Stage 1: the diffusion matrix #####

    mkdir cache
    if count_cached "$work_dir"; then
        echo "----- Using cached matrix from $work_dir -----"
        gcloud storage cp "$work_dir/matrix.csv.gz" "$work_dir/sb1.txt.gz" \
                          "$work_dir/sb2.txt.gz"    "$work_dir/metadata.csv" cache
        FRESH_MATRIX=false
    else
        FRESH_MATRIX=true
        mkdir base

        # A branch/PR run namespaces base_dir under its own subfolder, so fall through to the
        # un-namespaced base run rather than re-counting FASTQs into the sandbox. On main
        # root_dir == base_dir, so the second test can never fire and nothing changes.
        SRC=""
        if   [ "$work_dir" != "$base_dir" ] && count_cached "$base_dir"; then SRC="$base_dir"
        elif [ "$base_dir" != "$root_dir" ] && count_cached "$root_dir"; then SRC="$root_dir"
        fi

        if [ -n "$SRC" ]; then
            echo "----- Using cached matrix from $SRC -----"
            gcloud storage cp "$SRC/matrix.csv.gz" "$SRC/sb1.txt.gz" \
                              "$SRC/sb2.txt.gz"    "$SRC/metadata.csv" base
        else
            echo "----- Running recon-count.jl -----"
            mkdir fastqs
            gcloud storage cp "$fastq_dir/~{index}_*_L00[~{lanes}]_*" fastqs
            ls -1 fastqs
            julia --threads 8 recon-count.jl fastqs base -x ~{bc1} -y ~{bc2} -r '_L00[~{lanes}]_' -p ~{downsample_prop}
            rm -rf fastqs
            # Uploaded before knn.py gets a chance to fail, so a later OOM does not
            # discard hours of Julia work
            echo "----- Uploading recon-count.jl output -----"
            gcloud storage cp base/* "$base_dir/"
        fi

        if [ -n "$SELECTION" ]; then
            echo "----- Running puck-select.py + subset-matrix.py -----"
            gsutil -q stat "$work_dir/selection.json" || {
                echo "ERROR: no $work_dir/selection.json - run tools/puck-select.py first"; exit 1; }
            gcloud storage cp "$work_dir/selection.json" base/

            # The puck sits beside whichever matrix was reused, which for a branch/PR run is
            # the un-namespaced base run rather than this run's own subfolder
            replay_selection . "${SRC:-$base_dir}" base cache
            gcloud storage cp cache/* "$work_dir/"
        else
            mv base/* cache/  # work_dir == base_dir, so this is already uploaded
        fi

        rm -rf base  # free the disk the base matrix held before knn.py allocates
    fi

    ##### Stage 2: the KNN graph #####

    # knn2.npz is only reusable if the matrix underneath it was reused too
    if [ "$FRESH_MATRIX" = false ] && gsutil -q stat "$work_dir/knn2.npz"; then
        echo "----- Using cached knn.py output -----"
        gcloud storage cp "$work_dir/knn2.npz" cache
    else
        echo "----- Running knn.py -----"
        run_knn . cache
        gcloud storage cp cache/knn2.npz "$work_dir/"
    fi
    ls -1 cache

    ##### Stage 3: the embedding #####

    # A selection keeps the full puck's diameter estimate unless params sets one
    DIAM=""
    if [ -n "$SELECTION" ]; then DIAM=$(selection_diameter_flag cache/metadata.csv "~{params}"); fi

    echo "----- Running recon.py -----"
    run_recon . cache output $DIAM ~{params}

    echo "----- Uploading results -----"
    gcloud storage cp -r output/* "$work_dir/"

    echo "==================== END RECONSTRUCTION ===================="

    >>>
    runtime {
        cpu: 8
        memory: "~{mem_GB} GB"
        disks: "local-disk ~{disk_GB} SSD"
        docker: docker
        preemptible: 0
    }
}

workflow reconstruction {
    input {
        String bcl
        String index
        Int mem_GB
        Int disk_GB
        Int bc1 = 0
        Int bc2 = 0
        Int lanes = 12345678
        String params = ""
        String docker = "us-central1-docker.pkg.dev/velina-208320/terra/pipeline-image:latest"
        # Workspace bucket holding fastqs/ and recon/. Required, so a config that forgets it fails
        # validation rather than reading and writing another workspace's bucket; submit.py sends it
        String bucket
        Float downsample_prop = 1.0
        String branch = "main"
        Int? pr
        String? subfolder
        String? selection
    }
    call recon {
        input:
            bcl = bcl,
            index = index,
            mem_GB = mem_GB,
            disk_GB = disk_GB,
            bc1 = bc1,
            bc2 = bc2,
            lanes = lanes,
            params = params,
            docker = docker,
            bucket = bucket,
            downsample_prop = downsample_prop,
            branch = branch,
            pr = pr,
            subfolder = subfolder,
            selection = selection
    }
}
