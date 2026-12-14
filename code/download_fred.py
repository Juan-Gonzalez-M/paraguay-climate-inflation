#!/usr/bin/env python3
"""Fetch or verify the two FRED series used by this repository (not redistributed).

  PFOODINDEXM    International Monetary Fund, Global price of Food index, monthly index, retrieved from FRED,
                 Federal Reserve Bank of St. Louis (the external-price control of every model).
  PALLFNFINDEXM  International Monetary Fund, Global Price Index of All Commodities, retrieved from FRED
                 (transformed in code/preparar.R, but it enters no model run reported here).

Each file goes to data/fred/<SERIES>.csv (gitignored, FRED CSV layout `observation_date,<SERIES>`) and must match the
SHA-256 recorded in config/fred_sources.csv, which is that of the copy used for the published results. A copy you
already have is accepted if its SHA-256 is the same: place it at that path and run with --verify. FRED revises its
series and appends observations in place, so a later download normally has a different SHA-256: the script then
says so and stores nothing (it never substitutes a different vintage).

  python3 code/download_fred.py --verify   only check the files already present (no network access)
  python3 code/download_fred.py            download what is missing or different, then verify

Exit status: 0 = both recorded copies are present (or were downloaded) and verified; 3 = at least one is missing or
different, or a download failed; anything else is an error of the script. Only status 3 makes run_all.sh fall back
to its partial verification (exit 2).
"""
import csv
import hashlib
import http.client
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCES = ROOT / "config" / "fred_sources.csv"
URL = "https://fred.stlouisfed.org/graph/fredgraph.csv?id="
NO_SERIES = 3

WITHOUT_FRED = """\
What depends on FRED: the world food price index (PFOODINDEXM) is a predictor in every forecasting model, so the
forecast panel, and with it every forecast, score, table and figure, cannot be re-estimated without the recorded copy.
Without it, run_all.sh checks every other input by SHA-256 and checks the shipped results against the SHA-256
recorded in their manifests, but it does not regenerate them, and it ends with exit status 2 (partial verification)."""

VINTAGE = """The recorded copies run from 1992-01 to 2026-07 (415 observations each); the retrieval date was not recorded
(DATA_SOURCES.md section 6). ALFRED (archival FRED) keeps every vintage of both series:
  https://alfred.stlouisfed.org/series?seid=PFOODINDEXM
  https://alfred.stlouisfed.org/series?seid=PALLFNFINDEXM
The rebuild needs files with the recorded SHA-256, in the FRED CSV layout (header `observation_date,<SERIES>`,
one row per month from 1992-01-01 to 2026-07-01, values with up to 15 significant digits)."""


def sha(b):
    return hashlib.sha256(b).hexdigest()


def recorded():
    with SOURCES.open(newline="", encoding="utf-8") as f:
        return [r for r in csv.DictReader(f) if r["series"]]


def main():
    args = sys.argv[1:]
    if args not in ([], ["--verify"]):
        sys.exit("usage: download_fred.py [--verify]")
    verify_only = args == ["--verify"]
    bad = False
    rows = recorded()
    if sorted(r["series"] for r in rows) != ["PALLFNFINDEXM", "PFOODINDEXM"]:
        sys.exit("config/fred_sources.csv must list exactly PALLFNFINDEXM and PFOODINDEXM")
    for r in rows:
        path, want, series = ROOT / r["file"], r["sha256"], r["series"]
        if path.is_file() and sha(path.read_bytes()) == want:
            print("ok", r["file"])
            continue
        if not verify_only:
            req = urllib.request.Request(URL + series, headers={"User-Agent": "research-replication-downloader"})
            try:
                body = urllib.request.urlopen(req, timeout=60).read()
            except (OSError, http.client.HTTPException) as e:
                print("FRED series %s: download failed (%s)" % (series, e), file=sys.stderr)
                bad = True
                continue
            if sha(body) == want:
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(body)
                print("ok (downloaded)", r["file"])
                continue
            print("FRED series %s: the download has SHA-256 %s, not %s (the vintage used for the published "
                  "results). FRED revises and extends its series in place. Not stored." % (series, sha(body), want),
                  file=sys.stderr)
            print(VINTAGE, file=sys.stderr)
            bad = True
            continue
        state = "different SHA-256" if path.is_file() else "missing"
        print("FRED series %s: %s (%s); expected SHA-256 %s" % (series, r["file"], state, want), file=sys.stderr)
        bad = True
    if bad:
        print(WITHOUT_FRED, file=sys.stderr)
        sys.exit(NO_SERIES)


if __name__ == "__main__":
    main()
