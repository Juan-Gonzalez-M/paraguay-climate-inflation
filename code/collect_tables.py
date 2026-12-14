#!/usr/bin/env python3
"""Collect the small tables behind the note and slides.

Usage: python3 code/collect_tables.py <run_dir> [out_dir]

<run_dir> is a parity run (results/_runs/<stamp>) with the stages `ta` and `r`.
Writes extracts to <out_dir> (default: results/tables). Extracts only filter
rows (and, where stated, keep a subset of columns); cell values are copied as
text, byte for byte, never re-parsed or re-formatted. Every output is listed
with its SHA-256, row count and source in MANIFEST.csv.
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


def extract(src, dst, keep=None, columns=None):
    """Copy rows of a CSV as text; `keep(row_dict)` filters, `columns` subsets.

    Without a filter or a column subset the file is copied byte for byte.
    """
    if keep is None and columns is None:
        shutil.copyfile(src, dst)
        with open(src, newline="") as fi:
            return sum(1 for _ in csv.reader(fi)) - 1
    with open(src, newline="") as fi:
        reader = csv.reader(fi)
        header = next(reader)
        idx = list(range(len(header))) if columns is None else [header.index(c) for c in columns]
        quoting = csv.QUOTE_MINIMAL
        rows = []
        for row in reader:
            if keep is None or keep(dict(zip(header, row))):
                rows.append([row[i] for i in idx])
    with open(dst, "w", newline="") as fo:
        w = csv.writer(fo, quoting=quoting, lineterminator="\n")
        w.writerow([header[i] for i in idx])
        w.writerows(rows)
    return len(rows)


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    run = Path(sys.argv[1])
    repo = Path(__file__).resolve().parent.parent
    out = Path(sys.argv[2]) if len(sys.argv) > 2 else repo / "results" / "tables"
    out.mkdir(parents=True, exist_ok=True)
    ta, rr = run / "ta", run / "r" / "resultados"

    headline_exp = lambda r: r["resultado"] == "headline" and r["ventana"] == "expansiva"
    jobs = [
        # (output, source, filter, columns)
        ("LP_CURVAS.csv", ta / "curves12" / "CURVAS.csv", None, None),
        ("LP_RETIRAR_EPISODIOS.csv", ta / "curves12" / "RETIRAR_EPISODIOS.csv", None, None),
        ("LP_EPISODIOS.csv", ta / "curves12" / "EPISODIOS.csv", None, None),
        # Estimation-sample dates of the baseline curves (h = 0, 4, 12).
        ("LP_MUESTRAS_base.csv", ta / "curves12" / "MUESTRAS.csv",
         lambda r: r["variante"] == "base" and r["escala_spei"] == "6" and r["segundo"] == ""
         and r["h"] in ("0", "4", "12"), None),
        ("CAL_CONTRASTES_WIS_headline_expansiva_cal60.csv", ta / "calibration12" / "CONTRASTES_WIS.csv",
         lambda r: headline_exp(r) and r["metodo"] == "cal60", None),
        ("CAL_METRICAS_CUANTILES_headline_expansiva_cal60.csv", ta / "calibration12" / "METRICAS_CUANTILES.csv",
         lambda r: headline_exp(r) and r["metodo"] == "cal60", None),
        ("R_COMPARACIONES_PAREADAS_DISTRIBUCIONES.csv", rr / "comparaciones_pareadas_distribuciones.csv", None, None),
        ("E01_COMPARACIONES.csv", ta / "E01" / "COMPARACIONES.csv", None, None),
        ("E01_METRICAS.csv", ta / "E01" / "METRICAS.csv", None, None),
        # Realized tail event per origin (base model rows), for the event-run count.
        ("E01_EVENTOS_BASE.csv", ta / "E01" / "COTAS_POR_MES.csv",
         lambda r: r["modelo"] == "base", ["h", "tipo", "modelo", "t", "fin_resultado", "evento"]),
        ("E02_DESCOMPOSICION_MEDIA.csv", ta / "E02" / "DESCOMPOSICION_MEDIA.csv", None, None),
    ]
    manifest = []
    for name, src, keep, cols in jobs:
        n = extract(src, out / name, keep, cols)
        manifest.append((name, n, src.relative_to(run).as_posix()))
    for name, src in [("E01_RESUMEN.json", ta / "E01" / "RESUMEN.json"),
                      ("E02_RESUMEN.json", ta / "E02" / "RESUMEN.json")]:
        shutil.copyfile(src, out / name)
        manifest.append((name, "", src.relative_to(run).as_posix()))

    with open(out / "MANIFEST.csv", "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["file", "sha256", "rows", "source_in_run", "run"])
        for name, n, src in manifest:
            w.writerow([name, sha256(out / name), n, src, run.name])
    print(f"wrote {len(manifest)} tables to {out}")


if __name__ == "__main__":
    main()
