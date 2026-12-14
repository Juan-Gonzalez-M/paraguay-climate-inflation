#!/usr/bin/env python3
"""Copy the robustness tables used by the note and slides into results/tables/.

Usage: python3 code/collect_robustness.py --run results/_runs/<stamp> [out_dir]

Sources are the robustness blocks results/robustness/A (R1-R3) and
results/robustness/B (R4-R5), plus one row/column extract of the parity run
given with --run (per-tail exceedances of the headline forecasts, read from
<run>/ta/calibration12/ or, if absent, <run>/cascade/calibration12/). A maintainer
tool: paper/build.sh no longer calls it and builds from results/tables/ alone. Before copying, the SHA-256 of every robustness source is checked
against the block's own MANIFEST*.csv files; a mismatch stops the script. Files are
copied byte for byte (the run extract only filters rows and keeps a subset of
columns, values copied as text). The rows for these files in
results/tables/MANIFEST.csv are replaced; rows written by collect_tables.py are
kept unchanged.
"""
import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from collect_tables import extract, sha256  # noqa: E402

repo = Path(__file__).resolve().parent.parent
_ap = argparse.ArgumentParser()
_ap.add_argument("--run", required=True, help="run folder results/_runs/<stamp> for the exceedance extract")
_ap.add_argument("out_dir", nargs="?")
_args = _ap.parse_args()
out = Path(_args.out_dir) if _args.out_dir else repo / "results" / "tables"
rob = repo / "results" / "robustness"

# (output name, block, path inside block)
JOBS = [
    ("ROB_R1_CONTEOS.csv", "A", "R1_CONTEOS.csv"),
    ("ROB_R1_GRILLA.csv", "A", "R1_GRILLA.csv"),
    ("ROB_ESPECIFICACIONES.csv", "A", "ESPECIFICACIONES.csv"),
    ("ROB_R2_INFERENCIA_ALTERNATIVA.csv", "A", "R2_INFERENCIA_ALTERNATIVA.csv"),
    ("ROB_R3_COMPARACIONES.csv", "A", "R3_COMPARACIONES.csv"),
    ("ROB_R3_CAL60_COMPARACIONES.csv", "A", "R3_CAL60_COMPARACIONES.csv"),
    ("ROB_R3_METRICAS.csv", "A", "R3_METRICAS.csv"),
    ("ROB_R3_PARIDAD.csv", "A", "R3_PARIDAD.csv"),
    ("ROB_R3_SPEI6_NORMAL_PREVIA.csv", "A", "spei_prior/ROB_R3_SPEI6_NORMAL_PREVIA.csv"),
    ("ROB_R3_SPEI6_PARIDAD.csv", "A", "spei_prior/R3_SPEI6_PARIDAD.csv"),
    ("ROB_R3_SPEI6_CAL60_PARIDAD.csv", "A", "spei_prior/R3_SPEI6_CAL60_PARIDAD.csv"),
    ("ROB_SPEI6_RECONSTRUCCION_PARIDAD.csv", "A", "spei_prior/SPEI6_PARIDAD.csv"),
    ("ROB_SPEI6_NORMAL_PREVIA_SERIE.csv", "A", "spei_prior/SPEI6_NORMAL_PREVIA_SERIE.csv"),
    ("ROB_R4_E01_REGLA_COMUN.csv", "B", "R4/E01_REGLA_COMUN.csv"),
    ("ROB_R4_PARIDAD.csv", "B", "R4/PARIDAD_R4.csv"),
    ("ROB_R5_CURVAS_B.csv", "B", "R5/CURVAS_B.csv"),
    ("ROB_R5_TABLA_h4.csv", "B", "R5/TABLA_R5_h4.csv"),
    ("ROB_R5_PARIDAD.csv", "B", "R5/PARIDAD_R5.csv"),
]


def block_manifest(block):
    """Map repo-relative path -> sha256 from the block MANIFEST*.csv files (A: ruta, B: archivo)."""
    out = {}
    for man in sorted((rob / block).glob("MANIFEST*.csv")):
        with open(man, newline="") as f:
            rows = list(csv.DictReader(f))
        key = "ruta" if "ruta" in rows[0] else "archivo"
        out.update({r[key]: r["sha256"] for r in rows})
    return out


def main():
    man_path = out / "MANIFEST.csv"
    with open(man_path, newline="") as f:
        reader = csv.reader(f)
        header = next(reader)
        base_rows = [r for r in reader if not r[0].startswith("ROB_")]
    runs = {r[4] for r in base_rows}
    if len(runs) != 1:
        raise SystemExit(f"results/tables/MANIFEST.csv names {len(runs)} runs; expected one")
    run_name = runs.pop()

    manifests = {b: block_manifest(b) for b in ("A", "B")}
    new_rows = []
    for name, block, rel in JOBS:
        src = rob / block / rel
        key = src.relative_to(repo).as_posix()
        expected = manifests[block].get(key)
        if expected is None:
            raise SystemExit(f"{key} is not listed in results/robustness/{block}/MANIFEST.csv")
        if sha256(src) != expected:
            raise SystemExit(f"SHA-256 of {key} does not match its block MANIFEST")
        n = extract(src, out / name)
        new_rows.append([name, sha256(out / name), n, key, f"robustness/{block}"])

    # Per-tail exceedances of headline forecasts (original and cal60), from the run given with --run.
    run_dir = Path(_args.run).resolve()
    stage = "ta" if (run_dir / "ta" / "calibration12").exists() else "cascade"
    src = run_dir / stage / "calibration12" / "CUANTILES_RECALIBRADOS.csv"
    if not src.exists():
        raise SystemExit(f"{src} not found: --run must name a run folder produced by run_all.sh or run_parity.sh")
    name = "ROB_EXCEDENCIAS_headline_expansiva_cal60.csv"
    keep = lambda r: (r["resultado"] == "headline" and r["ventana"] == "expansiva"
                      and r["metodo"] == "cal60")
    cols = ["h", "modelo", "t", "observado", "q10", "q90", "q10_sin_cal", "q90_sin_cal"]
    n = extract(src, out / name, keep, cols)
    new_rows.append([name, sha256(out / name), n,
                     f"{stage}/calibration12/CUANTILES_RECALIBRADOS.csv", run_name])

    with open(man_path, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header)
        w.writerows(base_rows + new_rows)
    print(f"wrote {len(new_rows)} robustness tables to {out}")


if __name__ == "__main__":
    main()
