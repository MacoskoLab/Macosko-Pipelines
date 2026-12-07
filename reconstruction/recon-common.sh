# Shell helpers shared by terra/reconstruction.wdl (serial) and terra/reconstruction-scatter.wdl.
# Sourced, not executed. It lives in reconstruction/ so both workflows fetch it from the same git
# ref as the scripts it drives, and a --branch/--pr test picks up changes here too.

PY="/root/.local/bin/micromamba run python"

# resolve_subfolder BRANCH PR SUBFOLDER
# Echo the output subfolder: an explicit SUBFOLDER wins, else a PR names it pr-<n>, else a
# non-main branch names it, else none (main writes to the run directory itself).
resolve_subfolder() {
    local branch="$1" pr="$2" sub="$3"
    if [ -z "$sub" ]; then
        if   [ -n "$pr" ];            then sub="pr-$pr"
        elif [ "$branch" != "main" ]; then sub="$branch"
        fi
    fi
    echo "$sub"
}

# run_dir BUCKET BCL INDEX LANES
# Echo gs://BUCKET/recon/BCL/INDEX[-LANES]; the lanes suffix is dropped when all 8 lanes are used.
run_dir() {
    local dir="gs://$1/recon/$2/$3-$4"
    echo "${dir%-12345678}"
}

# start_mem_monitor
# Julia's logged "GB" is live memory after a GC, not the peak, so sample the VM's used memory
# every 10 s and report the real peak on exit, even when the task is OOM-killed.
start_mem_monitor() {
    ( while sleep 10; do
        awk '/^MemTotal/{t=$2} /^MemAvailable/{a=$2} END{print int((t-a)/1024)}' /proc/meminfo >> mem.log
      done ) &
    MEM_MON=$!
    trap 'kill $MEM_MON 2>/dev/null; echo "Peak memory used: $(sort -n mem.log 2>/dev/null | tail -1) MB"' EXIT
}

# replay_selection SCRIPT_DIR PUCK_ROOT IN_DIR OUT_DIR [subset-matrix.py args...]
# Replay the cut recorded by tools/puck-select.py. IN_DIR holds the base matrix and the
# selection.json sidecar; PUCK_ROOT is the gs:// run directory whose <source_puck>/Puck.csv the
# cut was drawn on. The sidecar is handed back to puck-select.py, so a circle, a polygon, or
# whatever shape comes next all replay through the same command. Writes the cut matrix plus
# Puck-selected.csv and selection.json to OUT_DIR.
replay_selection() {
    local src="$1" puck_root="$2" in="$3" out="$4" source_puck
    shift 4
    source_puck=$($PY -c "import json, sys; print(json.load(open(sys.argv[1]))['source_puck'])" "$in/selection.json")
    gcloud storage cp "$puck_root/$source_puck/Puck.csv" "$in/Puck.csv"
    $PY "$src/puck-select.py" "$in/Puck.csv" -o "$in/Puck-selected.csv" --non_interactive \
        --from_json "$in/selection.json"
    $PY "$src/subset-matrix.py" -i "$in" -o "$out" -p "$in/Puck-selected.csv" -b 2 "$@"
    cp "$in/Puck-selected.csv" "$in/selection.json" "$out/"
}

# selection_diameter_flag METADATA_CSV PARAMS
# estimate_diameter() bins on total bead count, so a large cut silently rescales the puck.
# subset-matrix.py records the pre-cut bin; echo "-D <um>" to carry it over, or nothing when
# PARAMS already sets -D or the bin did not change. Only meaningful for a selection run.
selection_diameter_flag() {
    local meta="$1" params="$2" prev new
    if grep -q -- '-D' <<< "$params"; then return 0; fi
    prev=$(grep -m1 '^subset_diameter_prev,' "$meta" | cut -d',' -f2 || true)
    new=$( grep -m1 '^subset_diameter_new,'  "$meta" | cut -d',' -f2 || true)
    if [ -n "$prev" ] && [ "$prev" != "None" ] && [ "$prev" != "$new" ]; then
        echo "NOTE: subsetting changed the estimated diameter ${prev} -> ${new}um, preserving ${prev}um" >&2
        echo "-D $prev"
    fi
}

# run_knn SCRIPT_DIR DIR
# Build the KNN graph from DIR's matrix, writing DIR/knn2.npz.
run_knn() {
    $PY "$1/knn.py" -i "$2" -o "$2" -b 2 -k 2
}

# run_recon SCRIPT_DIR IN_DIR OUT_DIR [recon.py args...]
# Embed IN_DIR's matrix + knn2.npz into OUT_DIR.
run_recon() {
    local src="$1" in="$2" out="$3"
    shift 3
    $PY "$src/recon.py" -i "$in" -o "$out" -b 2 "$@"
}
