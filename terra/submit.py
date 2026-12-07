import sys
import json
import math
import gspread
import argparse
import pandas as pd
import firecloud.api as fapi
from google.cloud import storage
from google.auth import default as google_auth_default
from google.auth import impersonated_credentials
from gspread_dataframe import get_as_dataframe

# Built-in profile defaults reproduce the Macosko-Pipelines workspace behavior.
# Pass --config <profile.json> to override these values (e.g. bican.json) and
# serve as a drop-in for another workspace.
DEFAULT_PROFILE = {
    "sa": "pipelines",
    "wnamespace": "testmybroad",
    "workspace": "Macosko-Pipelines",
    "bucket": "fc-secure-d99fbd65-eb27-4989-95b4-4cf559aa7d36",
    "sheet_key": "1NOaWXARQiSA6fquOtcouQPREPN4buYIf13tq_F6D9As",
    "fastq_match": "_S",
    "singlecell_concat": True,
    "use_sbbcl": False,
    "interactive_puck": False,
    "subfolder_aware_cache": False,
    "methods": {
        "cellranger-count": {"namespace": "macosko-pipelines", "config": "cellranger-count", "extra_inputs": []},
        "reconstruction":   {"namespace": "macosko-pipelines", "config": "reconstruction",   "extra_inputs": ["selection", "branch", "downsample_prop"]},
        # Used in place of "reconstruction" when --scatter is given (reconstruction-scatter.wdl)
        "reconstruction_scatter": {"namespace": "macosko-pipelines", "config": "reconstruction-scatter",
                                   "extra_inputs": ["branch", "pr", "subfolder", "selection", "downsample_prop"]},
        "slide-tags":       {"namespace": "macosko-pipelines", "config": "slide-tags",       "extra_inputs": []},
    },
}

def get_args():
    parser = argparse.ArgumentParser(description='Terra job submission script')
    parser.add_argument("workflow", type=str)
    parser.add_argument("bcl", type=str)
    parser.add_argument("index", type=str)
    parser.add_argument("--config", type=str, default=None, help="Path to JSON profile overriding the built-in Macosko defaults")
    parser.add_argument("--sa", type=str, default=None, help="Service account to impersonate (short name or full email) for Google Sheets access; overrides the profile 'sa'")
    parser.add_argument("--dryrun", action='store_true')
    parser.add_argument("--callcache", action='store_true', help="Let Terra reuse results of identical earlier tasks (e.g. to resume a failed scatter run)")
    parser.add_argument("--mem", type=int, default=None, help="Override memory (GB) for all jobs")
    parser.add_argument("--branch", type=str, default=None, help="Git ref to pull pipeline scripts from: branch/tag name or commit SHA (slide-tags/recon only; default: main)")
    parser.add_argument("--pr", type=int, default=None, help="Pull request number to pull pipeline scripts from; overrides --branch (slide-tags/recon only)")
    parser.add_argument("--subfolder", type=str, default=None, help="Output subfolder name override (slide-tags/recon only)")
    parser.add_argument("--selection", type=str, default=None, help="Submit curated bead selections instead of the full puck (recon only): a selection name, or 'all' for every selection found. Selections are created by tools/puck-select.py")
    parser.add_argument("--scatter", action='store_true', help="Run the scatter/gather reconstruction WDL (the profile's 'reconstruction_scatter' method) instead of the serial one (recon only)")
    parser.add_argument("--downsample_prop", type=float, default=None, help="Override downsample proportion passed to recon-count.jl (recon only); WDL default is 1.0 (no downsampling)")
    parser.add_argument("--bucket", type=str, default=None, help="Override GCS bucket name (slide-tags only)")
    parser.add_argument("--tag", type=str, default=None, help="Override docker image tag (slide-tags only; default: latest)")
    parser.add_argument("--sbbcl", action='store_true', help="Read SB FASTQs from the sheet's SBBCL column and pass it to the WDL as sb_bcl (slide-tags only); overrides the profile 'use_sbbcl'")
    args = parser.parse_args()
    return args

args = get_args()

# Load the profile (built-in defaults, overridden by --config)
profile = json.loads(json.dumps(DEFAULT_PROFILE))  # deep copy
if args.config is not None:
    with open(args.config) as f:
        override = json.load(f)
    methods_override = override.pop("methods", {})
    profile.update(override)
    for name, method in methods_override.items():
        profile["methods"].setdefault(name, {}).update(method)
if args.sa is not None:
    profile["sa"] = args.sa
if args.sbbcl:
    profile["use_sbbcl"] = True
    st = profile["methods"].setdefault("slide-tags", {})
    st["extra_inputs"] = list(dict.fromkeys(st.get("extra_inputs", []) + ["sb_bcl"]))

# --scatter swaps in the scatter method for the rest of the script, so everything below that
# reads profile["methods"]["reconstruction"] (extra_inputs, the submission) follows it
if args.scatter:
    assert args.workflow.lower() in ["recon", "reconstruction"], "--scatter is recon-only"
    profile["methods"]["reconstruction"] = profile["methods"]["reconstruction_scatter"]

# Which optional CLI overrides the active profile's method actually writes into the Terra
# config; needed both to scale memory for flags that affect it (downsample_prop) and to warn
# about flags that would otherwise be silently ignored.
_wf = "reconstruction" if args.workflow.lower() == "recon" else args.workflow.lower()
supported_extra = set(profile["methods"].get(_wf, {}).get("extra_inputs", []))

workflow = args.workflow.lower()     ; print(f"workflow: {workflow}")
bcl = args.bcl.strip("/ \t\n\r")     ; print(f"     bcl: {bcl}")
index = args.index.strip("/ \t\n\r") ; print(f"   index: {index}")
dryrun = args.dryrun                 ; print(f"  dryrun: {dryrun}")
mem_override = args.mem              ; print(f"     mem: {mem_override}")
branch = args.branch                 ; print(f"  branch: {branch}")
pr = args.pr                         ; print(f"      pr: {pr}")
subfolder = args.subfolder           ; print(f"  subfolder: {subfolder}")
selection = args.selection           ; print(f"  selection: {selection}")
downsample_prop = args.downsample_prop ; print(f"  downsample_prop: {downsample_prop}")
bucket_override = args.bucket if args.bucket is not None else profile["bucket"] ; print(f"  bucket: {bucket_override}")
tag = args.tag                       ; print(f"     tag: {tag}")
print(f"   sbbcl: {args.sbbcl}")
print(f" scatter: {args.scatter}")
print(f"workspace: {profile['wnamespace']}/{profile['workspace']}")

assert workflow in ["cellranger-count", "slide-tags", "recon", "reconstruction"]
assert not any(c.isspace() for c in bcl), f"remove whitespace from bcl ({bcl})"
assert not any(c.isspace() for c in index), f"remove whitespace from index ({index})"
assert selection is None or workflow in ["recon", "reconstruction"], "--selection is recon-only"
assert downsample_prop is None or workflow in ["recon", "reconstruction"], "--downsample_prop is recon-only"
assert not args.sbbcl or workflow == "slide-tags", "--sbbcl is slide-tags-only"

# Resolve the output subfolder exactly as the WDLs do, so every cache lookup below targets
# the same path the workflow will actually stat and reuse.
if subfolder:
    sub = subfolder
elif pr is not None:
    sub = f"pr-{pr}"
elif branch is not None and branch != "main":
    sub = branch
else:
    sub = None

# Load bucket (uses standard ADC with cloud-platform scope only)
BUCKET = profile["bucket"]
bucket = storage.Client().bucket(BUCKET)
bucket.reload()


# Load the worksheet using impersonated service account credentials
# (avoids needing a service account key file - uses ADC + impersonation)
source_creds, gcp_project = google_auth_default(scopes=["https://www.googleapis.com/auth/cloud-platform"])
if "@" in profile["sa"]:
    sa_email = profile["sa"]
else:
    assert gcp_project, "Could not infer project from ADC; pass a full SA email via --sa or profile 'sa'"
    sa_email = f"{profile['sa']}@{gcp_project}.iam.gserviceaccount.com"
sheets_creds = impersonated_credentials.Credentials(
    source_credentials=source_creds,
    target_principal=sa_email,
    target_scopes=[
        "https://www.googleapis.com/auth/spreadsheets.readonly",
        "https://www.googleapis.com/auth/drive.readonly",
    ],
    lifetime=3600,
)
sh = gspread.authorize(sheets_creds).open_by_key(profile["sheet_key"])
worksheet_titles = profile.get("worksheets", {})
if workflow in ["cellranger-count", "slide-tags"]:
    title = worksheet_titles.get("slide-tags", "Slide-tags")
    if workflow == "cellranger-count" and profile["singlecell_concat"]:
        df = pd.concat([get_as_dataframe(sh.worksheet(title), evaluate_formulas=True),
                        get_as_dataframe(sh.worksheet(worksheet_titles.get("singlecell", "SingleCell")), evaluate_formulas=True)], ignore_index=True)
    else:
        df = get_as_dataframe(sh.worksheet(title), evaluate_formulas=True)
    cols = ["BCL", "Reference", "RNAIndex", "SBIndex", "Puck", "params"]
    if profile["use_sbbcl"]:
        if "SBBCL" not in df.columns:
            df["SBBCL"] = pd.NA
        cols = ["BCL", "Reference", "RNAIndex", "SBIndex", "SBBCL", "Puck", "params"]
elif workflow in ["recon", "reconstruction"]:
    df = get_as_dataframe(sh.worksheet(worksheet_titles.get("recon", "Recon")), evaluate_formulas=True)
    cols = ["BCL", "Index", "bc1", "bc2", "params"]

# A profile may source canonical columns from differently-named sheet columns (e.g.
# a lab-tracking sheet with its own schema) via "column_map", and may lack a column
# entirely (e.g. no Reference column when GEX is never run through Terra for that
# sheet) - synthesize those as NA so the cleaning/validation below is unaffected.
column_map = profile.get("column_map", {})
df = df.rename(columns={src: canon for canon, src in column_map.items() if src in df.columns})
for c in cols:
    if c not in df.columns:
        df[c] = pd.NA

# A profile may source BCL from a raw flowcell string (e.g. "..._A23TNJFLT4") rather
# than a dedicated BCL column; bcl_regex pulls the short flowcell ID out of it.
if "bcl_regex" in profile:
    df["BCL"] = df["BCL"].str.extract(profile["bcl_regex"], expand=False)

# Clean the worksheet
assert all(col in df.columns for col in cols)
df = df[cols].apply(lambda col: col.map(lambda x: x.strip() if isinstance(x, str) else x))

print(f"Total rows found: {len(df.index)}")


# Subset the worsheet to the BCL
df = df[df["BCL"] == bcl]
print(f"BCL rows found: {len(df.index)}")
assert len(df.index) > 0, f"BCL rows not found ({bcl})"


# Subset the worksheet to the index
if workflow in ["cellranger-count", "slide-tags"]:
    idx_col = "RNAIndex"
elif workflow in ["recon", "reconstruction"]:
    idx_col = "Index"

def assert_unique_column(series):
    assert series.notna().all(), f"Column has NA values:\n{series}"
    assert (~series.str.strip().eq("")).all(), f"Column has empty values:\n{series}"
    assert series.is_unique, f"Column has repeated values:\n{series}"

assert_unique_column(df[idx_col])
df = df if index.lower() == "all" else df[df[idx_col] == index]
print(f"Index rows found: {len(df.index)}")
assert len(df.index) >= 1, f"No index rows found ({index})"


# Expand recon rows into one job per bead selection
if workflow in ["recon", "reconstruction"]:
    def recon_base(idx, subfolder=True):
        """GCS prefix reconstruction.wdl writes an index's outputs to (no trailing slash).
        subfolder=False gives the un-namespaced path a branch/PR run falls back to reading,
        matching root_dir in reconstruction.wdl."""
        d = idx[:-len("-12345678")] if idx.endswith("-12345678") else idx
        return f"recon/{bcl}/{d}" + (f"/{sub}" if sub and subfolder else "")

    df["selection"] = pd.NA
    if selection:
        # A selection is named by the folder holding the selection.json that
        # tools/puck-select.py uploads; reconstruction.wdl reads the same file.
        found = {}
        sel_blobs = [b.name for b in bucket.list_blobs(prefix=f"recon/{bcl}/")
                     if b.name.endswith("/selection.json")]
        for i in df[idx_col]:
            prefix = recon_base(i) + "/"
            for name in sel_blobs:
                if not name.startswith(prefix):
                    continue
                sel = name[len(prefix):-len("/selection.json")]
                # exactly one level down: not the base dir itself, not a nested subfolder
                if sel and "/" not in sel and selection in ("all", sel):
                    found.setdefault(i, []).append(sel)

        missing = [i for i in df[idx_col] if i not in found]
        assert not missing, (f"No selection.json found for {missing} under recon/{bcl}"
                             + (f" named '{selection}'" if selection != "all" else "")
                             + " - run tools/puck-select.py first")
        df = pd.DataFrame([{**r, "selection": s} for r in df.to_dict("records")
                                                 for s in sorted(found[r[idx_col]])])
        print(f"Selection rows found: {len(df.index)} ({sorted(set(df['selection']))})")


# Assert necessary supplementary files exist
def assert_full_column(series):
    assert series.notna().all(), "Column has NA values"
    assert (~series.str.strip().eq("")).all(), "Column has empty values"

if workflow == "cellranger-count":
    # Assert the input references exist
    assert_full_column(df["Reference"])
    ref_blobs = bucket.list_blobs(prefix=f"references")
    refs = {blob.name.split("/")[1] for blob in ref_blobs if blob.name.endswith("reference.json")}
    assert df["Reference"].isin(refs).all(), f"Reference {set(df['Reference'])-refs} does not exist in the bucket"

    # Assert the output gene-expression folder does not exist
    count_blobs = bucket.list_blobs(prefix=f"gene-expression/{bcl}/")
    counts = {blob.name.split("/")[2] for blob in count_blobs}
    assert not df["RNAIndex"].isin(counts).any(), f"Output {set(df['RNAIndex'])&counts} already exists in the bucket"

elif workflow == "slide-tags":
    # Assert RNA input exists
    count_blobs = bucket.list_blobs(prefix=f"gene-expression/{bcl}/")
    counts = {blob.name.split("/")[2] for blob in count_blobs}
    assert df["RNAIndex"].isin(counts).all(), f"GEX for {set(df['RNAIndex'])-counts} does not exist in the bucket"

    # Assert puck file exists and is unique
    assert_full_column(df["Puck"])
    recon_pucks = {blob.name: blob.size for blob in bucket.list_blobs(prefix=f"recon") if blob.name.endswith("/Puck.csv")}
    insitu_pucks = {blob.name: blob.size for blob in bucket.list_blobs(prefix=f"pucks") if blob.name.endswith(".csv")}
    puck_sizes = {**recon_pucks, **insitu_pucks}
    all_pucks = list(puck_sizes)

    # Estimate (beads, barcode length) of a puck from a ranged read of its head, without
    # downloading the whole file (recon Puck.csv runs ~50.5 B/bead, but in-situ pucks differ)
    puck_stats_cache = {}
    def puck_stats(name):
        if name not in puck_stats_cache:
            head = bucket.blob(name).download_as_bytes(start=0, end=65535).split(b"\n")
            lines = head[1:-1]  # first may be a header, last may be truncated
            assert len(lines) > 0, f"Could not sample lines from puck {name}"
            bytes_per_line = sum(len(l)+1 for l in lines) / len(lines)
            sb_len = len(lines[0].split(b",")[0].strip())
            puck_stats_cache[name] = (puck_sizes[name] / bytes_per_line, sb_len)
        return puck_stats_cache[name]

    def pucks_to_URIs(pucks):
        URIs = []
        puck_tiebreak = profile.get("puck_tiebreak")
        for puck in [s.strip() for s in pucks.split(',')]:
            matches = [s for s in all_pucks if puck in s]
            if puck_tiebreak and len(matches) > 1:
                preferred = [m for m in matches if puck_tiebreak in m]
                if len(preferred) == 1:
                    print(f"Auto-selecting the '{puck_tiebreak}' variant for '{puck}': {preferred[0]}")
                    matches = preferred
            if not profile["interactive_puck"]:
                assert len(matches) == 1, f"{len(matches)} pucks found for '{puck}': {matches}"
                URIs.append("gs://"+BUCKET+"/"+matches[0])
            elif len(matches) == 0:
                assert False, f"0 pucks found for '{puck}'"
            elif len(matches) == 1:
                URIs.append("gs://"+BUCKET+"/"+matches[0])
            else:
                print(f"\nMultiple pucks found for '{puck}':")
                for i, m in enumerate(matches):
                    print(f"  [{i}] {m}")
                choice = input(f"Select puck(s) (comma-separated, or 'all'): ").strip()
                if choice.lower() == "all":
                    URIs.extend("gs://"+BUCKET+"/"+m for m in matches)
                else:
                    for idx in choice.split(","):
                        idx = int(idx.strip())
                        assert 0 <= idx < len(matches), f"Invalid choice: {idx}"
                        URIs.append("gs://"+BUCKET+"/"+matches[idx])
        return URIs

    pucks = df["Puck"].apply(pucks_to_URIs)


# Compute memory requirements
fastq_cache = {}
def getfastqsizes(inds, bcls=None):
    # bcls gives the FASTQ folder per index (e.g. SBBCL for slide-tags); defaults to the run's bcl
    bcls = [bcl] * len(inds) if bcls is None else bcls
    sizes = []
    for i, b in zip(inds, bcls):
        if b not in fastq_cache:
            fastq_cache[b] = [(blob.name, blob.size) for blob in bucket.list_blobs(prefix=f"fastqs/{b}/") if blob.name.endswith(".fastq.gz")]
        sizes.append(math.ceil(sum(s for n,s in fastq_cache[b] if "/"+i+profile["fastq_match"] in n) / 1e9))
    return sizes

if workflow == "cellranger-count":
    # Compute the FASTQ sizes
    mem_GBs = getfastqsizes(df["RNAIndex"])
    mem_GBs = [math.ceil(5*mem+20) for mem in mem_GBs]

elif workflow == "slide-tags":
    # Compute the FASTQ sizes - from the SBBCL folder when set, matching fastq_dir in slide-tags.wdl
    if profile["use_sbbcl"]:
        sb_bcls = [b if pd.notna(b) and str(b).strip() else bcl for b in df["SBBCL"]]
    else:
        sb_bcls = [bcl] * len(df.index)
    fastq_GBs = getfastqsizes(df["SBIndex"], sb_bcls)

    # Compute the puck sizes. spatial-count.jl builds its whitelist Dict (create_SBtoindex) from
    # every bead plus all its HD1 neighbors (4*sb_len+1 entries/bead), held for the whole run
    # regardless of FASTQ size. Each slot costs 41 B (32 B String15 pair key + 8 B padded value +
    # 1 B slot flag), and Julia grows the table to the next power of 2 >= 2*count once it is 2/3
    # full, so the final size S is the smallest power of 2 >= 1.5*entries - memory is a step
    # function of the bead count, not linear in Puck.csv size. While rehashing the old (S/2) and
    # new (S) tables coexist: peak 61.5*S B before any reads are loaded, 41*S B steady after.
    # With 17-bp barcodes that's ~132 GB up to ~20.7M beads (S=2^31), ~264 GB up to ~41M (S=2^32).
    # Observed: 23Y3JMLT4 (11.3M beads) OOM'd at 110 GB and 23KCMLLT4 (32.4M beads) at 248 GB,
    # both in create_SBtoindex; 23KTGFLT4 SI-TT-F5 (~20.4M beads, just under the 2^31 step) fit
    # in 150 GB. The 3% margin covers the sampled bead estimate landing just under a step.
    # The reads then add up to ~2x the FASTQ size: per-read cost varies by library (unique
    # (cb,umi,sb) fraction, CB diversity) and jumps when the counts Dict rehashes. Observed:
    # 23KTGFLT4 SI-TT-F5 (61 GB FASTQs, 944M reads) fit in 150 GB; 23FNH5LT4 SI-TT-F8 (0.34 GB
    # puck, 55 GB FASTQs) OOM'd at 97 GB after 780M reads. 2x covers the latter.
    def puck_dict_slots(ps):
        stats = [puck_stats(p[len("gs://"+BUCKET+"/"):]) for p in ps]
        entries = 1.03 * sum(beads * (4*sb_len + 1) for beads, sb_len in stats)
        return sum(beads for beads, _ in stats), 2 ** math.ceil(math.log2(1.5 * entries))
    puck_beads, puck_slots = zip(*[puck_dict_slots(ps) for ps in pucks]) if len(pucks) else ((), ())
    mem_GBs_fastq = [math.ceil(max(61.5*S/1e9, 41*S/1e9 + 2*f)) for f, S in zip(fastq_GBs, puck_slots)]

    # Compute the SBcounts.h5 size
    tags_blobs = bucket.list_blobs(prefix=f"slide-tags/{bcl}/")
    tags = [(blob.name, blob.size) for blob in tags_blobs if blob.name.endswith("/SBcounts.h5")]
    if profile["subfolder_aware_cache"]:
        tags_suffix = f"/{sub}/SBcounts.h5" if sub else "/SBcounts.h5"
        mem_GBs_mat = [max((s for n,s in tags if n == f"slide-tags/{bcl}/{i}{tags_suffix}"), default=0) / 1e9 for i in df["RNAIndex"]]
    else:
        mem_GBs_mat = [max((s for n,s in tags if "/"+i+"/" in n), default=0) / 1e9 for i in df["RNAIndex"]]
    # run-positioning.R on 23KTGFLT4 SI-TT-F5's 11.1 GB SBcounts.h5 fit in 150 GB (<= 13.5x)
    mem_GBs_mat = [math.ceil(14*mem) for mem in mem_GBs_mat]

    # The WDL skips spatial-count.jl when SBcounts.h5 exists at its exact tags_dir, so only size
    # that step for uncached runs (sub only reaches the WDL if the method takes those inputs)
    wdl_sub = sub if supported_extra & {"branch", "pr", "subfolder"} else None
    cache_suffix = f"/{wdl_sub}/SBcounts.h5" if wdl_sub else "/SBcounts.h5"
    cached = [any(n == f"slide-tags/{bcl}/{i}{cache_suffix}" for n,s in tags) for i in df["RNAIndex"]]
    mem_GBs_fastq = [0 if c else x for x, c in zip(mem_GBs_fastq, cached)]
    # The puck term alone is nonzero, so check explicitly that an uncached run has its FASTQs
    missing = [(i, b) for i, b, f, c in zip(df["SBIndex"], sb_bcls, fastq_GBs, cached) if f == 0 and not c]
    assert not missing, f"No SB FASTQs (and no cached SBcounts.h5) found for {missing}"

    # Compute the GEX size: run-positioning.R loads the largest of the top-level .h5/.h5ad files
    # the WDL downloads (gex_dir or gex_dir/outs). Sized even when SBcounts.h5 is not cached yet,
    # since the R step then runs on the same VM right after spatial-count.jl (TODO: calibrate 10x)
    gex_blobs = [(blob.name, blob.size) for blob in bucket.list_blobs(prefix=f"gene-expression/{bcl}/")]
    def gex_size(i):
        base = f"gene-expression/{bcl}/{i}/"
        return max((s for n,s in gex_blobs
                    if n.endswith((".h5", ".h5ad")) and n.startswith(base)
                    and n[len(base):].removeprefix("outs/").count("/") == 0), default=0) / 1e9
    mem_GBs_gex = [math.ceil(10*gex_size(i)) for i in df["RNAIndex"]]

    # Take the max (TODO), plus 15% headroom (Cromwell's GB is decimal; Julia/R peaks are spiky)
    mem_GBs = [math.ceil(1.15*max(x,y,z)) for x,y,z in zip(mem_GBs_fastq, mem_GBs_mat, mem_GBs_gex)]
    for i, f, b, S, c, x, y, z in zip(df["RNAIndex"], fastq_GBs, puck_beads, puck_slots, cached, mem_GBs_fastq, mem_GBs_mat, mem_GBs_gex):
        sc = "cached" if c else f"fastq {f} GB + puck {b/1e6:.1f}M beads (2^{int(math.log2(S))}) -> {x} GB"
        print(f"  {i}: spatial-count {sc}, SBcounts {y} GB, GEX {z} GB")

elif workflow in ["recon", "reconstruction"]:
    # Compte the FASTQ sizes
    mem_GBs_fastq = getfastqsizes(df["Index"])
    mem_GBs_fastq = [math.ceil(2*mem) for mem in mem_GBs_fastq]
    # Disk holds the full FASTQs regardless of downsampling (the WDL downloads them
    # undownsampled and only deletes them after recon-count.jl finishes), so it must be sized
    # off the fastq estimate before the downsample scaling below shrinks it for memory only.
    disk_GBs_fastq = mem_GBs_fastq
    # Downsampling drops reads before they're stored (reconstruction/read-fastqs.jl), so the
    # dominant memory cost scales with it too - but only if it will actually reach the WDL.
    if downsample_prop is not None and "downsample_prop" in supported_extra:
        mem_GBs_fastq = [math.ceil(mem * downsample_prop) for mem in mem_GBs_fastq]

    # Compute the intermediate file sizes. Resolve the exact paths the WDL will stat rather
    # than substring matching, since a selection's knn2.npz also contains "/<Index>/" and
    # would otherwise be maxed in against the base run's.
    sizes = {blob.name: blob.size for blob in bucket.list_blobs(prefix=f"recon/{bcl}/")}
    mem_GBs_mat = []
    for i, s in zip(df["Index"], df["selection"]):
        base = recon_base(i)
        work = f"{base}/{s}" if pd.notna(s) else base
        if sizes.get(f"{work}/knn2.npz", 0):
            mem_GBs_mat.append(math.ceil(25 * sizes[f"{work}/knn2.npz"] / 1e9))
        else:
            # No knn2.npz yet (first run, or knn.py died). Size off the matrix instead: an
            # observed knn2.npz is ~1.8x its matrix.csv.gz, so 25x knn ~= 45x matrix. A
            # selection's own matrix may not exist yet either, and is strictly smaller than
            # the base one it is cut from, so falling back to the base over-provisions safely.
            # The last fallback mirrors root_dir in reconstruction.wdl: a branch/PR run reads
            # the un-namespaced base run, so its own subfolder holds no matrix to size off.
            mat = (sizes.get(f"{work}/matrix.csv.gz", 0)
                   or sizes.get(f"{base}/matrix.csv.gz", 0)
                   or sizes.get(f"{recon_base(i, subfolder=False)}/matrix.csv.gz", 0))
            mem_GBs_mat.append(math.ceil(45 * mat / 1e9))

    # Take the max (TODO) - except a selection never reads the FASTQs
    mem_GBs = [y if pd.notna(s) else max(x, y)
               for x, y, s in zip(mem_GBs_fastq, mem_GBs_mat, df["selection"])]
    disk_GBs = [y if pd.notna(s) else max(x, y)
                for x, y, s in zip(disk_GBs_fastq, mem_GBs_mat, df["selection"])]

assert all(m > 0 for m in mem_GBs), f"Incomplete memory estimation: {mem_GBs} (missing input files)"
mem_GBs = [math.ceil(max(mem, 64)) for mem in mem_GBs]
if mem_override is not None:
    mem_GBs = [mem_override] * len(mem_GBs)
print(f"Memory (GB): {mem_GBs}")

if workflow in ["recon", "reconstruction"]:
    assert all(d > 0 for d in disk_GBs), f"Incomplete disk estimation: {disk_GBs} (missing input files)"
    disk_GBs = [math.ceil(max(disk, 64)) for disk in disk_GBs]
    print(f"Disk (GB): {disk_GBs}")


# Warn about CLI flags not supported by the active profile's method
for flag_name, flag_val in [("branch", branch), ("pr", pr), ("subfolder", subfolder),
                            ("selection", selection), ("downsample_prop", downsample_prop),
                            ("bucket", args.bucket), ("tag", tag)]:
    if flag_val is not None and flag_name not in supported_extra:
        print(f"WARNING: --{flag_name} is not supported by profile method '{_wf}' - ignoring")


# Compute the names, assert the jobs are not already running
wnamespace = profile["wnamespace"]
workspace = profile["workspace"]
# The selection belongs in the name: --selection all submits several jobs for one index at
# once, and they would otherwise share a userComment and collide in the in-flight guard below.
# So does the output subfolder: runs writing to different folders (e.g. a serial and a scatter
# test) can run side by side, while two runs aimed at the same folder are still blocked
if workflow in ["recon", "reconstruction"]:
    job_names = ["_".join([workflow, idx] + ([sub] if sub else []) + ([sel] if pd.notna(sel) else []) + [bcl])
                 for idx, sel in zip(df[idx_col], df["selection"])]
else:
    job_names = ["_".join([workflow, idx, bcl]) for idx in df[idx_col]]
resp = fapi.list_submissions(wnamespace, workspace)
if resp.status_code != 200:
    print(f"Terra API error {resp.status_code}: {resp.text[:500]}")
    sys.exit(1)
subs = resp.json()
subs = [sub for sub in subs if sub["status"] not in ["Done","Aborted"]]
running_job_names = [sub["userComment"] for sub in subs if "userComment" in sub]
assert not set(job_names) & set(running_job_names), "Jobs already running!"

# write_extra_inputs silently skips inputs the registered method doesn't declare, which for
# sb_bcl would make the WDL read SB FASTQs from the run's own bcl folder - fail loudly instead
if workflow == "slide-tags" and profile["use_sbbcl"] and "sb_bcl" in profile["methods"]["slide-tags"]["extra_inputs"]:
    method = profile["methods"]["slide-tags"]
    resp = fapi.get_workspace_config(wnamespace, workspace, method["namespace"], method["config"])
    assert resp.status_code == 200, f"get_workspace_config({method['config']}) failed ({resp.status_code}): {resp.text[:500]}"
    assert "slide_tags.sb_bcl" in resp.json()["inputs"], \
        f"Terra config {method['namespace']}/{method['config']} has no slide_tags.sb_bcl input - update its WDL snapshot to use SBBCL"

# The recon WDLs take the bucket as an input, always sent from the profile (see run_reconstruction);
# report what the registered config will get so --dryrun shows it
if workflow in ["recon", "reconstruction"]:
    method = profile["methods"]["reconstruction"]
    resp = fapi.get_workspace_config(wnamespace, workspace, method["namespace"], method["config"])
    assert resp.status_code == 200, f"get_workspace_config({method['config']}) failed ({resp.status_code}): {resp.text[:500]}"
    has_bucket = "reconstruction.bucket" in resp.json()["inputs"]
    print(f"recon config: {method['namespace']}/{method['config']} "
          f"(bucket: {BUCKET if has_bucket else 'not an input of this WDL snapshot, uses its own'})")


# Print + exit if testing
if dryrun:
    print(df)
    print("Dry run complete, no errors found - exiting...")
    sys.exit(0)
# TODO: recon won't error if missing fastqs when reselecting barcodes
# TODO: cached bc1/bc2 will likely differ from the sheet
# TODO: check data types

### Terra Submission ###########################################################

def submit(config, ns, user_comment=""):
    # Validate the configuration
    res = fapi.validate_config(wnamespace, workspace, ns, config).json()
    assert res["extraInputs"] == [], f"ERROR: extra input: \n{res['extraInputs']}"
    assert res["invalidInputs"] == {}, f"ERROR: invalid input: \n{res['invalidInputs']}"
    assert res["invalidOutputs"] == {}, f"ERROR: invalid output: \n{res['invalidOutputs']}"
    assert res["missingInputs"] == [], f"ERROR: missing input: \n{res['missingInputs']}"

    # Submit the job
    res = fapi.create_submission(wnamespace, workspace, ns, config, user_comment=user_comment, use_callcache=args.callcache)
    assert res.status_code == 201, f"{res.status_code}: {res.json()['message']}"
    print(f"Submitted {config} {user_comment}")

def write_extra_inputs(prefix, body, extra_inputs, values):
    # Write every optional input this call site knows how to set: the profile's value if the
    # active method declares it supported, otherwise an explicit reset. Terra's method config
    # is shared state, so leaving an unsupported field untouched lets a stale value written by
    # a different profile (or a manual edit) leak into unrelated future submissions.
    # Skip fields the registered method doesn't declare at all (absent from body["inputs"]
    # even before we touch it) - writing them would add a key validate_config rejects as an
    # "extra input", since this profile's config may point to an older WDL snapshot that
    # predates that input entirely.
    for name, val in values.items():
        if f"{prefix}.{name}" not in body["inputs"]:
            continue
        if name not in extra_inputs:
            val = None
        # numeric inputs (pr, downsample_prop) are written bare, strings are quoted
        if name in ("pr", "downsample_prop"):
            body["inputs"][f"{prefix}.{name}"] = f'{val}' if pd.notna(val) else f''
        else:
            body["inputs"][f"{prefix}.{name}"] = f'"{val}"' if pd.notna(val) else f''

def run_cellranger_count(method, bcl, index, reference, mem_GB, disk_GB, params=None, user_comment=""):
    ns, config = method["namespace"], method["config"]
    resp = fapi.get_workspace_config(wnamespace, workspace, ns, config)
    assert resp.status_code == 200, f"get_workspace_config({config}) failed ({resp.status_code}): {resp.text[:500]}"
    body = resp.json()
    body["inputs"]["cellranger_count.bcl"] = f'"{bcl}"'
    body["inputs"]["cellranger_count.index"] = f'"{index}"'
    body["inputs"]["cellranger_count.reference"] = f'"{reference}"'
    body["inputs"]["cellranger_count.mem_GB"] = f'{mem_GB}'
    body["inputs"]["cellranger_count.disk_GB"] = f'{disk_GB}'
    body["inputs"]["cellranger_count.params"] = f'"{params}"' if pd.notna(params) else f''
    body["inputs"]["cellranger_count.docker"] = f''
    res = fapi.update_workspace_config(wnamespace, workspace, ns, config, body)
    assert res.status_code == 200, res.json()['message']

    submit(config, ns, user_comment)
    return True

def run_reconstruction(method, bcl, index, mem_GB, disk_GB, bc1=None, bc2=None, lanes=None, params=None,
                       branch=None, pr=None, subfolder=None, selection=None, downsample_prop=None, user_comment=""):
    ns, config = method["namespace"], method["config"]
    resp = fapi.get_workspace_config(wnamespace, workspace, ns, config)
    assert resp.status_code == 200, f"get_workspace_config({config}) failed ({resp.status_code}): {resp.text[:500]}"
    body = resp.json()
    body["inputs"]["reconstruction.bcl"] = f'"{bcl}"'
    body["inputs"]["reconstruction.index"] = f'"{index}"'
    body["inputs"]["reconstruction.mem_GB"] = f'{mem_GB}'
    body["inputs"]["reconstruction.disk_GB"] = f'{disk_GB}'
    body["inputs"]["reconstruction.bc1"] = f'{bc1}' if pd.notna(bc1) else f''
    body["inputs"]["reconstruction.bc2"] = f'{bc2}' if pd.notna(bc2) else f''
    body["inputs"]["reconstruction.lanes"] = f'{lanes}' if pd.notna(lanes) else f''
    body["inputs"]["reconstruction.params"] = f'"{params}"' if pd.notna(params) else f''
    write_extra_inputs("reconstruction", body, method["extra_inputs"],
                       {"branch": branch, "pr": pr, "subfolder": subfolder,
                        "selection": selection, "downsample_prop": downsample_prop})
    # Always the profile's bucket - the one this script sized FASTQs and found caches in - whatever
    # the profile's extra_inputs list, so an older profile cannot blank it and leave the WDL without
    # one. Skipped only for an older snapshot that predates the input (it hardcodes its own bucket)
    if "reconstruction.bucket" in body["inputs"]:
        body["inputs"]["reconstruction.bucket"] = f'"{BUCKET}"'
    body["inputs"]["reconstruction.docker"] = f''
    res = fapi.update_workspace_config(wnamespace, workspace, ns, config, body)
    assert res.status_code == 200, res.json()['message']

    submit(config, ns, user_comment)
    return True

def run_slidetags(method, bcl, rna_index, sb_index, puck_paths, mem_GB, disk_GB, sb_bcl=None, params=None,
                  branch=None, pr=None, subfolder=None, bucket=None, tag=None, user_comment=""):
    ns, config = method["namespace"], method["config"]
    resp = fapi.get_workspace_config(wnamespace, workspace, ns, config)
    assert resp.status_code == 200, f"get_workspace_config({config}) failed ({resp.status_code}): {resp.text[:500]}"
    body = resp.json()
    body["inputs"]["slide_tags.bcl"] = f'"{bcl}"'
    body["inputs"]["slide_tags.rna_index"] = f'"{rna_index}"'
    body["inputs"]["slide_tags.sb_index"] = f'"{sb_index}"'
    body["inputs"]["slide_tags.puck_paths"] = "[" + ", ".join(f'"{gs}"' for gs in puck_paths) + "]"
    body["inputs"]["slide_tags.mem_GB"] = f'{mem_GB}'
    body["inputs"]["slide_tags.disk_GB"] = f'{disk_GB}'
    body["inputs"]["slide_tags.params"] = f'"{params}"' if pd.notna(params) else f''
    write_extra_inputs("slide_tags", body, method["extra_inputs"],
                       {"sb_bcl": sb_bcl, "branch": branch, "pr": pr,
                        "subfolder": subfolder, "bucket": bucket, "tag": tag})
    body["inputs"]["slide_tags.docker"] = f''
    res = fapi.update_workspace_config(wnamespace, workspace, ns, config, body)
    assert res.status_code == 200, res.json()['message']

    submit(config, ns, user_comment)
    return True

if workflow == "cellranger-count":
    method = profile["methods"]["cellranger-count"]
    for r, m, j in zip(df.itertuples(index=False), mem_GBs, job_names):
        run_cellranger_count(method, r.BCL, r.RNAIndex, r.Reference, 100, m, None, j)

elif workflow == "slide-tags":
    method = profile["methods"]["slide-tags"]
    for r, p, m, j in zip(df.itertuples(index=False), pucks, mem_GBs, job_names):
        sb_bcl = getattr(r, "SBBCL", None) if profile["use_sbbcl"] else None
        run_slidetags(method, r.BCL, r.RNAIndex, r.SBIndex, p, m, m, sb_bcl, r.params,
                      branch, pr, subfolder, bucket_override, tag, j)

elif workflow in ["recon", "reconstruction"]:
    method = profile["methods"]["reconstruction"]
    for r, m, d, j in zip(df.itertuples(index=False), mem_GBs, disk_GBs, job_names):
        assert r.Index.count("-") <= 1
        idx, _, lanes = r.Index.partition("-") ;
        run_reconstruction(method, r.BCL, idx, m, d, r.bc1, r.bc2, lanes or None, r.params,
                           branch, pr, subfolder, r.selection, downsample_prop, j)

### Terra Commands #############################################################

# List all submissions
subs = fapi.list_submissions(wnamespace, workspace).json()
subs = [sub for sub in subs if sub["status"] not in ["Done","Aborted","Aborting"]]
print(f"Currently running submissions: {len(subs)}")

# Abort all submissions
# ids = [sub["submissionId"] for sub in subs]
# [fapi.abort_submission(wnamespace, workspace, submission_id) for submission_id in ids]
