#!/usr/bin/env python3
"""Collect the v1.1.0 tables (logit vs quantile-implied tail probability) of a run.

Usage: python3 code/collect_v11.py <run_dir> <out_dir>

Copies <run_dir>/cascade/V11/V11_* to <out_dir> byte for byte and writes <out_dir>/MANIFEST_V11.csv
(file, sha256, rows, source_in_run, run). MANIFEST.csv (the v1.0.0 tables) is never read or written.
"""
import csv
import hashlib
import shutil
import sys
from pathlib import Path


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    run, out = Path(sys.argv[1]), Path(sys.argv[2])
    src_dir = run / "cascade" / "V11"
    files = sorted(p for p in src_dir.glob("V11_*") if p.is_file())
    if not files:
        sys.exit(f"no V11_* files in {src_dir}")
    out.mkdir(parents=True, exist_ok=True)
    manifest = []
    for src in files:
        dst = out / src.name
        shutil.copyfile(src, dst)
        if sha256(dst) != sha256(src):
            sys.exit(f"copy of {src} differs")
        if src.suffix == ".csv":
            with open(src, newline="") as fi:
                rows = sum(1 for _ in csv.reader(fi)) - 1
        else:
            rows = ""
        manifest.append((src.name, sha256(dst), rows, src.relative_to(run).as_posix()))
    with open(out / "MANIFEST_V11.csv", "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["file", "sha256", "rows", "source_in_run", "run"])
        for name, digest, rows, src in manifest:
            w.writerow([name, digest, rows, src, run.name])
    print(f"wrote {len(manifest)} V11 tables to {out}")


if __name__ == "__main__":
    main()
