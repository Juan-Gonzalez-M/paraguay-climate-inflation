#!/usr/bin/env python3
"""Check a run of run_all.sh against the versioned results, by SHA-256.

Usage (repo root): python3 code/check_outputs.py --run results/_runs/<stamp>
       python3 code/check_outputs.py --inputs-only
       python3 code/check_outputs.py --shipped-only     (no run: the versioned files against their manifests)

What is compared (every row is reported; nothing is skipped silently):
  0. data/derived/*            SHA-256 against data/derived/MANIFEST.csv (inputs).
  1. results/*.csv             against the file regenerated in <run>/cascade (or an extract of it, rebuilt
                               here with the same textual row filter used for the versioned file).
                               A results/*.csv without a mapping below is a FAIL.
  2. results/tables/MANIFEST.csv
                               rows from collect_tables.py: <run>/tables/<file> (rebuilt by run_all.sh with
                               code/collect_tables.py over the new run); ROB_* rows: the regenerated block
                               file in <run>/rob/results/robustness/..., which collect_robustness.py copies
                               byte for byte; ROB_EXCEDENCIAS: extract rebuilt here with the filter of
                               collect_robustness.py.
  2b. results/tables/MANIFEST_V11.csv (v1.1.0; mandatory)
                               every row against <run>/tables/<file>, which run_all.sh writes with
                               code/collect_v11.py (byte copy of <run>/cascade/V11/V11_*); reported as
                               results_tables_v11. A missing MANIFEST_V11.csv, a results/tables/V11_*
                               file without a row, or a manifest whose rows are not exactly the ten
                               files in V11_FILES, one row each (no duplicates), is a FAIL.
  3. results/robustness/*/MANIFEST*.csv
                               'salida' rows: the file regenerated in <run>/rob/; 'insumo' rows: the
                               regenerated input (new run, as laid out in <run>/rob/); 'codigo' rows: the
                               script in code/ (must be unchanged).
Byte identity is required for every CSV. JSON run records cannot be byte identical because they carry the
run time; for JSON files only, a differing SHA is followed by a comparison after a fixed normalisation,
reported as PASS_NORMALISED with the rule used:
  * keys dropped anywhere: fecha_utc, segundos, rss_max_bytes, maxrss_bytes;
  * in run seals (ejecucion.json) the key 'codigo' (SHA of every code/*.py, a set that changes whenever a
    script is added to code/, e.g. this one) is dropped as well;
  * the value of the key 'python' (sys.version, which carries the build date and compiler of the
    interpreter) is reduced to the version number, e.g. '3.9.6'; numpy, pandas and other version keys
    are compared as written;
  * run folder names in path strings and keys are replaced: results/_runs/<any>/ -> results/_runs/<run>/
    and /ta/ or /cascade/ -> /<phase>/ (run_all.sh runs the Python chain once, in cascade).
Writes <run>/CHECK_OUTPUTS.json. Exit code 1 if any row is FAIL.
"""
import argparse, collections, csv, hashlib, io, json, re, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
V11_FILES = {'V11_CONFIABILIDAD.csv', 'V11_CONTRASTES.csv', 'V11_ENVOLVENTE.csv', 'V11_EPISODIO.csv', 'V11_LAMBDA.csv',
             'V11_METRICAS.csv', 'V11_MUESTRA.csv', 'V11_PARIDAD.csv', 'V11_RECALIBRACION.csv', 'V11_RESUMEN.json'}
VOLATILE = {'fecha_utc', 'segundos', 'rss_max_bytes', 'maxrss_bytes'}

# results/*.csv -> (source in <run>, row filter or None). Filters are the ones used to build the versioned
# extract (notas_p12/port.md: textual filter, values not re-formatted).
TOP = {
    'CURVAS_LP.csv': ('cascade/curves12/CURVAS.csv', None),
    'E01_COMPARACIONES.csv': ('cascade/E01/COMPARACIONES.csv', None),
    'E01_METRICAS.csv': ('cascade/E01/METRICAS.csv', None),
    'E02_DESCOMPOSICION_MEDIA.csv': ('cascade/E02/DESCOMPOSICION_MEDIA.csv', None),
    'METRICAS_CUANTILES_cal60_h12.csv': ('cascade/calibration12/METRICAS_CUANTILES.csv',
                                         lambda r: r['h'] == '12' and r['metodo'] == 'cal60'),
}


def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def extract_sha(src, keep, columns=None):
    """SHA-256 of a textual row/column extract written as collect_tables.extract writes it."""
    with open(src, newline='') as fi:
        reader = csv.reader(fi); header = next(reader)
        idx = list(range(len(header))) if columns is None else [header.index(c) for c in columns]
        rows = [[r[i] for i in idx] for r in reader if keep(dict(zip(header, r)))]
    buf = io.StringIO(); w = csv.writer(buf, quoting=csv.QUOTE_MINIMAL, lineterminator='\n')
    w.writerow([header[i] for i in idx]); w.writerows(rows)
    return hashlib.sha256(buf.getvalue().encode()).hexdigest()


def norm_str(s):
    s = re.sub(r'results/_runs/[^/]+/', 'results/_runs/<run>/', s)
    return re.sub(r'/(ta|cascade)/', '/<phase>/', s)


def normalise(x, seal):
    if isinstance(x, dict):
        return {norm_str(k): (v.split()[0] if k == 'python' and isinstance(v, str) and v.split()
                              else normalise(v, False))
                for k, v in x.items() if k not in VOLATILE and not (seal and k == 'codigo')}
    if isinstance(x, list):
        return [normalise(v, False) for v in x]
    return norm_str(x) if isinstance(x, str) else x


# Versioned outputs that would carry the two FRED series: not distributed (the manifest keeps the hash of the regenerated file).
NOT_DISTRIBUTED = {'results/robustness/A/spei_prior/panel/panel_mensual.csv',
                   'results/robustness/A/spei_prior/panel_acotado/panel_mensual.csv'}
# Manifests that must exist; a missing one would silently drop its checks.
# Pinned row count of every manifest: an emptied or truncated manifest would otherwise drop its checks without a trace.
MANIFEST_ROWS = {'data/derived/MANIFEST.csv': 9, 'results/tables/MANIFEST.csv': 32, 'results/tables/MANIFEST_V11.csv': 10,
                 'results/robustness/A/MANIFEST.csv': 40, 'results/robustness/A/MANIFEST_SPEI_PRIOR.csv': 39,
                 'results/robustness/B/MANIFEST.csv': 20}


def check_manifests():
    rows = []
    for m, n in sorted(MANIFEST_ROWS.items()):
        p = ROOT / m
        if not p.is_file():
            rows.append(dict(item=m, status='FAIL', reason='manifest missing')); continue
        with open(p, newline='') as f:
            got = list(csv.DictReader(f))
        keys = [tuple(sorted((k, v) for k, v in r.items() if k in ('ruta', 'archivo', 'file', 'rol'))) for r in got]
        ok = len(got) == n and len(set(keys)) == len(keys)
        rows.append(dict(item=m, status='PASS' if ok else 'FAIL',
                         **({} if ok else dict(reason='%d rows (expected %d) or duplicated entries' % (len(got), n)))))
    extra = {str(p.relative_to(ROOT)) for p in (ROOT / 'results/robustness').glob('*/MANIFEST*.csv')} - set(MANIFEST_ROWS)
    for m in sorted(extra):
        rows.append(dict(item=m, status='FAIL', reason='manifest not in MANIFEST_ROWS'))
    return rows


def compare(new, expected_sha, label, versioned=None):
    """Row of the report. `versioned` (optional) is the tracked file, checked against the manifest too."""
    row = dict(item=label, regenerated=str(new.relative_to(ROOT)) if new.is_relative_to(ROOT) else str(new),
               sha_expected=expected_sha)
    if versioned is not None:
        row['versioned_matches_manifest'] = versioned.exists() and sha(versioned) == expected_sha
    if not new.exists():
        return row | dict(status='FAIL', reason='regenerated file missing')
    got = sha(new); row['sha_regenerated'] = got
    if got == expected_sha:
        return row | dict(status='PASS')
    if new.suffix == '.json' and versioned is not None and versioned.exists():
        seal = new.name == 'ejecucion.json'
        a = normalise(json.loads(new.read_text()), seal); b = normalise(json.loads(versioned.read_text()), seal)
        if a == b:
            return row | dict(status='PASS_NORMALISED', rule='volatile keys, python version string and run folder names (see docstring)'
                              + ('; seal codigo dropped' if seal else ''))
        return row | dict(status='FAIL', reason='JSON differs after normalisation')
    return row | dict(status='FAIL', reason='SHA-256 differs')


def check_inputs():
    rows = []
    with open(ROOT / 'data/derived/MANIFEST.csv', newline='') as f:
        for r in csv.DictReader(f):
            p = ROOT / 'data/derived' / r['archivo']
            ok = p.exists() and sha(p) == r['sha256']
            rows.append(dict(item=f"data/derived/{r['archivo']}", sha_expected=r['sha256'],
                             status='PASS' if ok else 'FAIL', **({} if ok else dict(reason='SHA-256 differs or missing'))))
    return rows


def check_shipped():
    """Without a run (no FRED copy, so nothing can be regenerated): every versioned file against the SHA-256
    in its manifest. Rows that have no recorded hash of a versioned file (results/*.csv extracts, run inputs under
    results/_runs/) are listed as NOT_CHECKED, never as PASS."""
    rows = []

    def row(item, p, want):
        ok = p.exists() and sha(p) == want
        rows.append(dict(item=item, sha_expected=want, status='PASS' if ok else 'FAIL',
                         **({} if ok else dict(reason='SHA-256 differs or missing'))))

    for p in sorted((ROOT / 'results').glob('*.csv')):
        rows.append(dict(item=f'results/{p.name}', status='NOT_CHECKED', reason='no recorded SHA-256 of the versioned file'))
    rows.extend(check_manifests())
    v11 = collections.Counter()
    with open(ROOT / 'results/tables/MANIFEST_V11.csv', newline='') as f:
        for r in csv.DictReader(f):
            v11[r['file']] += 1
    for name in sorted(V11_FILES - set(v11)):
        rows.append(dict(item=f'results/tables/{name}', status='FAIL', reason='expected v1.1.0 output not listed in MANIFEST_V11.csv'))
    for name in sorted(set(v11) - V11_FILES):
        rows.append(dict(item=f'results/tables/{name}', status='FAIL', reason='unexpected row in MANIFEST_V11.csv'))
    for name in sorted(n for n, c in v11.items() if c != 1):
        rows.append(dict(item=f'results/tables/{name}', status='FAIL', reason='%d rows in MANIFEST_V11.csv (exactly one required)' % v11[name]))
    for name in ('MANIFEST.csv', 'MANIFEST_V11.csv'):
        with open(ROOT / 'results/tables' / name, newline='') as f:
            for r in csv.DictReader(f):
                row(f"results/tables/{r['file']}", ROOT / 'results/tables' / r['file'], r['sha256'])
    for man in sorted((ROOT / 'results/robustness').glob('*/MANIFEST*.csv')):
        with open(man, newline='') as f:
            for r in csv.DictReader(f):
                path = r.get('ruta') or r.get('archivo'); lab = f"{man.parent.name}:{r['rol']}:{path}"
                if path.startswith('results/_runs/'):
                    rows.append(dict(item=lab, status='NOT_CHECKED', reason='run file, not versioned'))
                elif path in NOT_DISTRIBUTED:
                    rows.append(dict(item=lab, sha_expected=r['sha256'], status='NOT_CHECKED', reason='carries the FRED series: not distributed'))
                elif r['rol'] == 'insumo' and path == 'data/derived/series_mensual.csv':
                    rows.append(dict(item=lab, status='NOT_CHECKED', reason='needs the FRED copies (see code/restore_series.py)'))
                else:
                    row(lab, ROOT / path, r['sha256'])
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--run'); ap.add_argument('--inputs-only', action='store_true')
    ap.add_argument('--shipped-only', action='store_true')
    a = ap.parse_args()
    if a.shipped_only and (a.run or a.inputs_only):
        ap.error('--shipped-only excludes --run and --inputs-only')
    if a.shipped_only:
        report = {'inputs': check_inputs(), 'shipped': check_shipped()}
        allrows = [r for v in report.values() for r in v]
        fails = [r for r in allrows if r['status'] == 'FAIL']
        for r in fails:
            print('FAIL', r['item'], r.get('reason', ''))
        nc = [r for r in allrows if r['status'] == 'NOT_CHECKED']
        for r in nc:
            print('NOT_CHECKED', r['item'], '-', r.get('reason', ''))
        summary = dict(rows=len(allrows), PASS=sum(r['status'] == 'PASS' for r in allrows), NOT_CHECKED=len(nc),
                       FAIL=len(fails), verdict='FAIL' if fails else 'PASS_SHIPPED_ONLY')
        print('check_outputs (shipped only, nothing regenerated):', json.dumps(summary))
        sys.exit(1 if fails else 0)
    report = {'inputs': check_inputs(), 'manifests': check_manifests()}
    if not a.inputs_only:
        if not a.run:
            sys.exit('--run is required unless --inputs-only')
        run = Path(a.run).resolve(); rob = run / 'rob'
        top = []
        for p in sorted((ROOT / 'results').glob('*.csv')):
            if p.name not in TOP:
                top.append(dict(item=f'results/{p.name}', status='FAIL', reason='no mapping to a regenerated output'))
                continue
            src, keep = TOP[p.name]; want = sha(p)
            if keep is None:
                top.append(compare(run / src, want, f'results/{p.name}'))
            else:
                got = extract_sha(run / src, keep) if (run / src).exists() else None
                top.append(dict(item=f'results/{p.name}', regenerated=f'extract of {src}', sha_expected=want,
                                sha_regenerated=got, status='PASS' if got == want else 'FAIL'))
        report['results_top'] = top

        tabs = []
        with open(ROOT / 'results/tables/MANIFEST.csv', newline='') as f:
            for r in csv.DictReader(f):
                v = ROOT / 'results/tables' / r['file']; lab = f"results/tables/{r['file']}"
                if r['file'] == 'ROB_EXCEDENCIAS_headline_expansiva_cal60.csv':
                    src = run / 'cascade/calibration12/CUANTILES_RECALIBRADOS.csv'
                    keep = lambda z: z['resultado'] == 'headline' and z['ventana'] == 'expansiva' and z['metodo'] == 'cal60'
                    cols = ['h', 'modelo', 't', 'observado', 'q10', 'q90', 'q10_sin_cal', 'q90_sin_cal']
                    got = extract_sha(src, keep, cols) if src.exists() else None
                    tabs.append(dict(item=lab, regenerated='extract of cascade/calibration12/CUANTILES_RECALIBRADOS.csv',
                                     sha_expected=r['sha256'], sha_regenerated=got,
                                     versioned_matches_manifest=v.exists() and sha(v) == r['sha256'],
                                     status='PASS' if got == r['sha256'] else 'FAIL'))
                elif r['run'].startswith('robustness/'):
                    tabs.append(compare(rob / r['source_in_run'], r['sha256'], lab, v))
                else:
                    tabs.append(compare(run / 'tables' / r['file'], r['sha256'], lab, v))
        report['results_tables'] = tabs

        # v1.1.0: MANIFEST_V11.csv is mandatory and must list exactly the ten V11 outputs, one row each.
        man11 = ROOT / 'results/tables/MANIFEST_V11.csv'
        v11 = []; listed = set(); nrows = collections.Counter()
        if man11.exists():
            with open(man11, newline='') as f:
                for r in csv.DictReader(f):
                    listed.add(r['file']); nrows[r['file']] += 1
                    v11.append(compare(run / 'tables' / r['file'], r['sha256'], f"results/tables/{r['file']}",
                                       ROOT / 'results/tables' / r['file']))
        else:
            v11.append(dict(item='results/tables/MANIFEST_V11.csv', status='FAIL', reason='missing (v1.1.0 outputs required)'))
        for p in sorted((ROOT / 'results/tables').glob('V11_*')):
            if p.name not in listed:
                v11.append(dict(item=f'results/tables/{p.name}', status='FAIL', reason='no row in MANIFEST_V11.csv'))
        for name in sorted(V11_FILES - listed):
            v11.append(dict(item=f'results/tables/{name}', status='FAIL', reason='expected v1.1.0 output not listed in MANIFEST_V11.csv'))
        for name in sorted(listed - V11_FILES):
            v11.append(dict(item=f'results/tables/{name}', status='FAIL', reason='unexpected row in MANIFEST_V11.csv'))
        for name in sorted(n for n, c in nrows.items() if c != 1):
            v11.append(dict(item=f'results/tables/{name}', status='FAIL', reason=f'{nrows[name]} rows in MANIFEST_V11.csv (exactly one required)'))
        report['results_tables_v11'] = v11

        robr = []
        for man in sorted((ROOT / 'results/robustness').glob('*/MANIFEST*.csv')):
            with open(man, newline='') as f:
                for r in csv.DictReader(f):
                    path = r.get('ruta') or r.get('archivo'); lab = f"{man.parent.name}:{r['rol']}:{path}"
                    if r['rol'] == 'salida':
                        robr.append(compare(rob / path, r['sha256'], lab, None if path in NOT_DISTRIBUTED else ROOT / path))
                    elif r['rol'] == 'codigo' or path.startswith('code/'):
                        robr.append(compare(ROOT / path, r['sha256'], lab))
                    elif path.startswith('results/tables/'):
                        robr.append(compare(run / 'tables' / Path(path).name, r['sha256'], lab))
                    else:  # input from the run, laid out in the mirror root
                        robr.append(compare(rob / path, r['sha256'], lab))
        report['results_robustness'] = robr

        # Run seals that list inputs outside the repository would mean that something outside the
        # distributed files (e.g. the archived expediente) was read. data/derived is allowed: the mirror
        # root links to it.
        derived = {p.name for p in (ROOT / 'data/derived').iterdir()}
        ext = []
        for s in sorted(run.rglob('ejecucion.json')):
            for k in json.loads(s.read_text()).get('inputs', {}):
                if k.startswith('external/') and k[len('external/'):] not in derived:
                    ext.append(dict(seal=str(s.relative_to(run)), input=k))
        report['external_inputs'] = ext
        report['run'] = run.name

    allrows = [r for k, v in report.items() if isinstance(v, list) and k != 'external_inputs' for r in v]
    fails = [r for r in allrows if r['status'] == 'FAIL'] + [dict(item=e['input'], status='FAIL') for e in report.get('external_inputs', [])]
    for r in allrows:
        if 'versioned_matches_manifest' in r and not r['versioned_matches_manifest']:
            fails.append(dict(item=r['item'], status='FAIL', reason='versioned file differs from its manifest'))
    report['summary'] = dict(rows=len(allrows), PASS=sum(r['status'] == 'PASS' for r in allrows),
                             PASS_NORMALISED=sum(r['status'] == 'PASS_NORMALISED' for r in allrows),
                             FAIL=len(fails), verdict='FAIL' if fails else 'PASS')
    if not a.inputs_only:
        (run / 'CHECK_OUTPUTS.json').write_text(json.dumps(report, indent=2, ensure_ascii=False) + '\n')
    for r in fails:
        print('FAIL', r['item'], r.get('reason', ''))
    for r in allrows:
        if r['status'] == 'PASS_NORMALISED':
            print('PASS_NORMALISED', r['item'])
    print('check_outputs:', json.dumps(report['summary']))
    sys.exit(1 if fails else 0)


if __name__ == '__main__':
    main()
