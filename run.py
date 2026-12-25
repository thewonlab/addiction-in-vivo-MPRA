"""Verify the panel inputs and render in a new directory."""

import argparse
import csv
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

root = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument(
    "--list", action="store_true", help="List job names and entry points"
)
parser.add_argument(
    "--check", action="store_true", help="Check scripts and, if supplied, input hashes"
)
parser.add_argument(
    "--inputs", type=Path, help="Directory containing Fig1/tables, Fig2/tables, etc."
)
parser.add_argument("--out", type=Path, default=Path("build"))
parser.add_argument("jobs", nargs="*", help="Job names (default: all)")
args = parser.parse_args()
jobs = [
    line.split()
    for line in (root / "jobs.txt").read_text().splitlines()
    if line.strip()
]
names = {j[0] for j in jobs}
if len(names) != len(jobs) or any(not (root / "source" / j[1]).is_file() for j in jobs):
    sys.exit("Duplicate job name or missing entry point")
if set(args.jobs) - names:
    parser.error("Unknown job. See --list.")
jobs = [j for j in jobs if not args.jobs or j[0] in args.jobs]
if args.list:
    for job in jobs:
        print(*job)
    sys.exit()
manifest = {}
for line in (root / "inputs.sha256").read_text().splitlines():
    digest, name = line.split("  ", 1)
    if name in manifest or Path(name).is_absolute() or ".." in Path(name).parts:
        sys.exit("Invalid input path: " + name)
    manifest[name] = digest
print(f"{len(jobs)} jobs selected. {len(manifest)} files in the full input manifest.")
if not args.inputs:
    if args.check:
        print("Entry points checked. No data supplied.")
        sys.exit()
    parser.error("Supply --inputs or run --list.")
inputs = args.inputs.resolve()
out = args.out.resolve()
if out in (inputs, root) or inputs in out.parents or (root / "source") in out.parents:
    parser.error("Choose an output outside the input and code trees.")
errors = []
for name, digest in manifest.items():
    path = inputs / name
    if not path.is_file():
        errors.append("Missing: " + name)
        continue
    with path.open("rb") as stream:
        h = hashlib.sha256()
        for chunk in iter(lambda: stream.read(1048576), b""):
            h.update(chunk)
    if h.hexdigest() != digest:
        errors.append("Checksum mismatch: " + name)
if errors:
    sys.exit("\n".join(errors))
print("All input checksums match.")
if args.check:
    sys.exit()
out.mkdir(parents=True, exist_ok=False)
for folder in (root / "source").iterdir():
    if folder.is_dir():
        shutil.copytree(folder / "code", out / folder.name / "code")
        (out / folder.name / "plots/regenerated").mkdir(parents=True)
for name in manifest:
    (out / name).parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(inputs / name, out / name)
logs = out / "logs"
logs.mkdir()
os.environ.update(
    MPLBACKEND="Agg",
    OPENBLAS_NUM_THREADS="1",
    OMP_NUM_THREADS="1",
    MKL_NUM_THREADS="1",
    PYTHONDONTWRITEBYTECODE="1",
)
bad = 0
with (out / "report.tsv").open("w") as fp:
    w = csv.writer(fp, delimiter="\t")
    w.writerow(["job", "status", "seconds", "script", "outputs"])
    for job, path, *args in jobs:
        t = time.time()
        print(job, flush=True)
        script = out / path
        cmd = ["Rscript", "--vanilla"] if path.endswith(".R") else [sys.executable]
        cwd = script.parents[1] if job == "sex" else out
        with (logs / (job + ".log")).open("w") as f:
            try:
                rc = subprocess.run(
                    cmd + [str(script)] + args,
                    cwd=cwd,
                    stdout=f,
                    stderr=subprocess.STDOUT,
                ).returncode
            except OSError as e:
                print(e, file=f)
                rc = 1
        files = sorted(
            str(p.relative_to(out))
            for p in out.glob("*/plots/**/*")
            if p.is_file() and p.stat().st_mtime >= t - 0.05 and p.stat().st_size
        )
        status = (
            "FAIL"
            if rc
            else (
                "RENDERED"
                if files
                else "TABLE_ONLY" if job.startswith("SuppFig2b_") else "CHECK"
            )
        )
        w.writerow([job, status, round(time.time() - t, 1), path, ";".join(files)])
        fp.flush()
        bad += rc != 0
sys.exit(int(bad > 0))
