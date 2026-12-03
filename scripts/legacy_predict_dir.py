#!/usr/bin/env python
"""Build a stage 1 predict dir from a finished run of the old single pipeline, so ../score can be tested or rerun on it.

Run: $CONDA_ENVS/scanpyenv/bin/python scripts/legacy_predict_dir.py --run <old cutoff dir> --dest <new predict dir>
Each CLASSIFY_ALL task of the old run (listed in <run>/trace.txt) still has its inputs in the work dir: the
query obs.relabel.tsv, the probabilities, ref_counts and ref_region.yaml. They are copied to
<dest>/predictions/<method>/<study>/<ref>/<query>/{<query>.obs.relabel.tsv,probs.tsv.gz}, <dest>/ref_counts/<ref>.ref_counts.tsv
and <dest>/ref_region.yaml.
The raw query h5ads (MAP_QUERY outputs) are symlinked to <dest>/queries/. Writes <dest>/legacy_manifest.json with the
source run, the work dirs read and sha256 of every probabilities file.
"""
import os as _os, sys as _sys
_sys.path.append(_os.path.join(_os.path.dirname(_os.path.realpath(__file__)), "..", "lib"))
import repo_paths
import argparse, glob, hashlib, json, os, re, shutil, datetime

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--run", required=True, help="old run output dir (holds trace.txt)")
ap.add_argument("--work", default=_os.path.join(repo_paths.get("NF_WORK"), "census-map-fixes"))
ap.add_argument("--dest", required=True)
args = ap.parse_args()


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


def taskdir(h):
    d = glob.glob(f"{args.work}/{h}*")
    assert len(d) == 1, (h, d)
    return d[0]


import csv
rows = list(csv.DictReader(open(f"{args.run}/trace.txt"), delimiter="\t"))
manifest = {"created": datetime.datetime.now().isoformat(timespec="seconds"), "source_run": args.run,
            "trace_sha256": sha(f"{args.run}/trace.txt"), "probs_sha256": {}}
n = 0
for r in rows:
    if r["name"].startswith("MAP_QUERY"):
        d = taskdir(r["hash"])
        for f in glob.glob(f"{d}/*_raw.h5ad"):
            os.makedirs(f"{args.dest}/queries", exist_ok=True)
            link = f"{args.dest}/queries/{os.path.basename(f)}"
            if not os.path.lexists(link): os.symlink(os.path.realpath(f), link)
    elif "CLASSIFY_ALL" in r["name"]:
        d = taskdir(r["hash"])
        cmd = open(f"{d}/.command.sh").read()
        arg = lambda k: re.search(rf"--{k} (\S+)", cmd).group(1)
        method, ref = arg("method"), arg("ref_name")
        query = os.path.basename(arg("query_path")).replace(".obs.relabel.tsv", "")
        study = query.split("_")[0]
        out = f"{args.dest}/predictions/{method}/{study}/{ref}/{query}"
        os.makedirs(out, exist_ok=True)
        for src, name in ((arg("query_path"), f"{query}.obs.relabel.tsv"), (arg("probs"), "probs.tsv.gz")):
            shutil.copy(os.path.realpath(os.path.join(d, src)), f"{out}/{name}")
        os.makedirs(f"{args.dest}/ref_counts", exist_ok=True)
        shutil.copy(os.path.realpath(os.path.join(d, arg("ref_counts"))), f"{args.dest}/ref_counts/{ref}.ref_counts.tsv")
        shutil.copy(os.path.realpath(os.path.join(d, arg("ref_region_mapping"))), f"{args.dest}/ref_region.yaml")
        manifest["probs_sha256"][f"{method}/{study}/{ref}/{query}"] = sha(f"{out}/probs.tsv.gz")
        n += 1
manifest["n_prediction_sets"] = n
json.dump(manifest, open(f"{args.dest}/legacy_manifest.json", "w"), indent=1)
print(n, "prediction sets ->", args.dest)
