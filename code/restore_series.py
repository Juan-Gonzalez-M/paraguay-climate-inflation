#!/usr/bin/env python3
"""Rebuild data/derived/series_mensual.csv (the file every script reads) from the public part plus the FRED copies.

data/derived/series_mensual_sin_fred.csv is the tracked file: series_mensual.csv without the two FRED series
(alimentos_indice_mundial, commodities_indice), which are the first 830 data rows of the full file. This script
reads the two copies in data/fred/ (verified by code/download_fred.py against config/fred_sources.csv), writes those
rows in the layout of the full file and puts them after the header. The result must have the SHA-256 recorded for
`series_mensual_full` in config/fred_sources.csv (the file the published results were computed from); otherwise
nothing is written.

Exit status: 0 = data/derived/series_mensual.csv written (or already identical) and verified; 3 = a FRED copy is
missing or different; 1 = any other failure.
"""
import calendar
import csv
import hashlib
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
rows = list(csv.DictReader((ROOT / "config" / "fred_sources.csv").open(newline="", encoding="utf-8")))
FRED = [r for r in rows if r["series"]]
FULL = {r["source_id"]: r for r in rows}["series_mensual_full"]
PUBLIC = ROOT / "data" / "derived" / "series_mensual_sin_fred.csv"
OUT = ROOT / FULL["file"]


def sha(b):
    return hashlib.sha256(b).hexdigest()


def block(r):
    src = ROOT / r["file"]
    if not src.is_file() or sha(src.read_bytes()) != r["sha256"]:
        print("restore_series: %s missing or different from the recorded copy" % r["file"], file=sys.stderr)
        sys.exit(3)
    out = []
    for d in csv.DictReader(src.open(newline="", encoding="utf-8")):
        date, v = d["observation_date"], d[r["series"]]
        y, m = int(date[:4]), int(date[5:7])
        last = "%04d-%02d-%02d" % (y, m, calendar.monthrange(y, m)[1])
        out.append('"%s","%s","%s",%s,"INDEX",,"mensual","Externa (FRED), no verificada en la base","FRED","%s","fred:%s"\n'
                   % (date, last, r["serie_in_series_mensual"], v, r["series"], r["series"]))
    return out


def main():
    head, _, rest = PUBLIC.read_text(encoding="utf-8").partition("\n")
    body = "".join(x for r in FRED for x in block(r))
    full = (head + "\n" + body + rest).encode("utf-8")
    if sha(full) != FULL["sha256"]:
        print("restore_series: the rebuilt series_mensual.csv has SHA-256 %s, expected %s; not written"
              % (sha(full), FULL["sha256"]), file=sys.stderr)
        sys.exit(1)
    if not (OUT.is_file() and OUT.read_bytes() == full):
        OUT.write_bytes(full)
    print("ok", FULL["file"], sha(full))


if __name__ == "__main__":
    main()
