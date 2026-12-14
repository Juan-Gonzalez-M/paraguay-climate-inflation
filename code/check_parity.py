#!/usr/bin/env python3
"""Parity of the port against the archived expediente of project 12.

Tolerances are fixed in the project's parity plan (ESTADO_P12, "Tolerancias de paridad") and are not
changed here:
  T-0  panel_mensual.csv: identical SHA-256; else exact keys and |d| <= 1e-12 per cell.
  T-A  Python stages on the same pronosticos_cuantiles.csv: keys/rows/strings/ints/bools exact;
       numerics |d| <= 1e-12 absolute OR relative; dictamen numbers equal in all published decimals.
  T-B  re-run of distribuciones.R + evaluacion.R: same keys/rows; q10/q50/q90/wis |d| <= 1e-8 absolute
       (applied to every float column); cruce/cobertura80/bajo10/sobre90 exact except rows with a
       quantile within 1e-8 of the threshold (listed). pronosticos_colas: probabilidad/brier <= 1e-8.
  T-C  LP curves: beta, se, CI and sup-t band <= 1e-8 (numpy 2.0.2, as in the original run).
Usage:
  python3 code/check_parity.py --run results/_runs/<stamp> --exp <expediente root> [--negative-controls]
Writes <run>/PARITY.json and results/PARITY.json (no absolute paths). Exit code 1 if any check fails.
"""
import argparse, hashlib, json, os, shutil, sys, tempfile
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RI = 'archivo/revision_integral_20261010/final_02'
RC = 'archivo/revision_cientifica_20261011'
RUN = 'resultados/portafolio_implementacion/20260927T192032509875Z/resultados'

CAL = ['CUANTILES_RECALIBRADOS.csv', 'METRICAS_CUANTILES.csv', 'CONTRASTES_WIS.csv', 'CALIBRACION_CUANTILES.csv',
       'BLOQUES_CUANTILES.csv', 'PROBABILIDADES_RECALIBRADAS.csv', 'INTENTOS_CALIBRACION_COLAS.csv',
       'METRICAS_COLAS.csv', 'CONTRASTES_BRIER.csv']
TAILS = ['PROBABILIDADES_ALTERNATIVAS.csv', 'METRICAS_COLAS_ALTERNATIVAS.csv', 'CONTRASTES_COLAS_ALTERNATIVAS.csv',
         'CALIBRACION_COLAS_ALTERNATIVAS.csv', 'CUANTILES_EXCLUSION_ANUAL.csv']
E01 = ['CASOS_SINTETICOS.csv', 'COTAS_POR_PRONOSTICO.csv.gz', 'COTAS_POR_MES.csv', 'EXCLUSIONES_SOPORTE.csv',
       'METRICAS.csv', 'COMPARACIONES.csv']
E02 = ['DESCOMPOSICION_POR_PRONOSTICO.csv.gz', 'DESCOMPOSICION_POR_MES.csv', 'EXCLUSIONES_SOPORTE.csv',
       'DESCOMPOSICION_MEDIA.csv']
CURVES = ['EPISODIOS.csv', 'CURVAS.csv', 'RETIRAR_EPISODIOS.csv', 'MUESTRAS.csv', 'COVARIANZAS_CURVA.csv',
          'DIAGNOSTICOS.csv']


def ta_pairs(phase):
    """(label, new path relative to phase, reference path relative to EXP) for the Python chain."""
    out = [(f'calibration12/{f}', f'calibration12/{f}', f'{RI}/desarrollo/calibration12/{f}') for f in CAL]
    out += [(f'colas_estabilidad/{f}', f'colas_estabilidad/{f}', f'{RI}/colas_estabilidad/{f}') for f in TAILS]
    out += [(f'E01/{f}', f'E01/{f}', f'{RC}/E01_02/resultados/{f}') for f in E01]
    out += [(f'E02/{f}', f'E02/{f}', f'{RC}/E02_01/resultados/{f}') for f in E02]
    return out


def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def read(p):
    return pd.read_csv(p, float_precision='round_trip', low_memory=False)


def compare(new, ref, tol, mode='abs_or_rel', float_cols_tol=None, exact_cols=(), coef_cols=(), coef_tol=1e-6):
    """Cell-wise comparison. Returns dict with status PASS/FAIL and diagnostics."""
    r = dict(sha_identico=sha(new) == sha(ref))
    a, b = read(new), read(ref)
    r.update(filas_nuevo=len(a), filas_ref=len(b))
    if list(a.columns) != list(b.columns):
        r.update(status='FAIL', motivo='columnas distintas',
                 solo_nuevo=[c for c in a.columns if c not in b.columns], solo_ref=[c for c in b.columns if c not in a.columns])
        return r
    if len(a) != len(b):
        r.update(status='FAIL', motivo='numero de filas distinto')
        return r
    maxabs = 0.0; bad = {}; cells = 0
    for c in a.columns:
        x, y = a[c], b[c]
        if c in coef_cols:
            same = (x.fillna('') == y.fillna(''))
            if not same.all():
                worst = 0.0
                for u, v in zip(x[~same].fillna(''), y[~same].fillna('')):
                    u = np.array([float(z) for z in str(u).split(';') if z != ''])
                    v = np.array([float(z) for z in str(v).split(';') if z != ''])
                    if u.shape != v.shape:
                        worst = np.inf; break
                    worst = max(worst, float(np.max(np.abs(u - v) / np.maximum(np.abs(v), 1e-300))) if len(u) else 0.0)
                if worst > coef_tol:
                    bad[c] = dict(filas=int((~same).sum()), max_rel=worst)
            continue
        numeric = pd.api.types.is_numeric_dtype(x) and pd.api.types.is_numeric_dtype(y) and not pd.api.types.is_bool_dtype(x) and not pd.api.types.is_bool_dtype(y)
        isfloat = numeric and (pd.api.types.is_float_dtype(x) or pd.api.types.is_float_dtype(y))
        if isfloat and c not in exact_cols:
            xv, yv = x.to_numpy(float), y.to_numpy(float)
            nan_mismatch = np.isnan(xv) != np.isnan(yv)
            ok = ~np.isnan(xv) & ~np.isnan(yv)
            d = np.abs(xv[ok] - yv[ok]); cells += int(ok.sum())
            t = (float_cols_tol or {}).get(c, tol)
            if mode == 'abs_or_rel':
                fail = (d > t) & (d > t * np.abs(yv[ok]))
            else:
                fail = d > t
            if len(d):
                maxabs = max(maxabs, float(d.max()))
            if fail.any() or nan_mismatch.any():
                bad[c] = dict(filas=int(fail.sum()) + int(nan_mismatch.sum()), max_abs=float(d.max()) if len(d) else None,
                              nan_distintos=int(nan_mismatch.sum()))
        else:
            same = (x.astype(str) == y.astype(str)) | (x.isna() & y.isna())
            if not same.all():
                bad[c] = dict(filas=int((~same).sum()), tipo='exacto')
    r.update(max_abs=maxabs, celdas_numericas=cells, columnas_fuera=bad, status='PASS' if not bad else 'FAIL')
    return r


def section(pairs, newroot, exp, tol, **kw):
    res = {}
    for label, newrel, refrel in pairs:
        n, f = newroot / newrel, exp / refrel
        if not n.exists():
            res[label] = dict(status='FAIL', motivo='salida nueva ausente'); continue
        if not f.exists():
            res[label] = dict(status='FAIL', motivo='referencia ausente'); continue
        res[label] = compare(n, f, tol, **kw)
    return res


def get(df, **kv):
    m = np.ones(len(df), bool)
    for k, v in kv.items():
        m &= (df[k].fillna('').astype(str) == str(v)).to_numpy()
    z = df[m]
    assert len(z) == 1, (kv, len(z))
    return z.iloc[0]


def dictamen(phase):
    """Dictamen numbers as produced by the port, plus check against the published decimals."""
    out = {}; checks = []
    m = read(phase / 'calibration12/METRICAS_CUANTILES.csv')
    for model in ['base', 'enso_clima', 'climatologia']:
        z = get(m, resultado='headline', h=12, ventana='expansiva', modelo=model, metodo='cal60', muestra='toda')
        out[f'WIS_h12_{model}'] = dict(sin_cal=z.wis_sin_cal, cal60=z.wis, cobertura_sin_cal=z.cobertura_sin_cal,
                                       cobertura_cal60=z.cobertura80, n=int(z.n))
    pub = [('WIS_h12_base', 'sin_cal', 1.620, 3), ('WIS_h12_base', 'cal60', 1.486, 3),
           ('WIS_h12_enso_clima', 'sin_cal', 2.085, 3), ('WIS_h12_enso_clima', 'cal60', 1.896, 3),
           ('WIS_h12_climatologia', 'cal60', 1.373, 3)]
    for k, f, v, d in pub:
        checks.append(dict(numero=f'{k}.{f}', publicado=v, port=out[k][f], ok=bool(round(out[k][f], d) == v)))
    for k, f, v in [('WIS_h12_base', 'cobertura_sin_cal', 73.9), ('WIS_h12_base', 'cobertura_cal60', 75.4),
                    ('WIS_h12_enso_clima', 'cobertura_sin_cal', 56.5), ('WIS_h12_enso_clima', 'cobertura_cal60', 71.0)]:
        checks.append(dict(numero=f'{k}.{f}_pct', publicado=v, port=100 * out[k][f], ok=bool(round(100 * out[k][f], 1) == v)))
    if (phase / 'E01/COMPARACIONES.csv').exists():
        c = read(phase / 'E01/COMPARACIONES.csv')
        for h in [1, 6, 12]:
            z = get(c, h=h, modelo='enso_clima', muestra='toda')
            out[f'E01_h{h}_clima_menos_base'] = {k: float(z[k]) for k in ['n', 'delta_min', 'delta_max', 'delta_cola0', 'delta_cola1', 'delta_cola2']} | dict(signo=z.signo_identificado)
        mt = read(phase / 'E01/METRICAS.csv')
        for model in ['base', 'enso_clima']:
            z = get(mt, h=12, modelo=model)
            out[f'E01_Brier_h12_{model}'] = {k: float(z[k]) for k in ['n', 'brier_min', 'brier_max', 'brier_cola0', 'brier_cola1', 'brier_cola2']}
    if (phase / 'E02/DESCOMPOSICION_MEDIA.csv').exists():
        e = read(phase / 'E02/DESCOMPOSICION_MEDIA.csv')
        for model in ['base', 'enso_clima']:
            z = get(e, h=12, modelo=model)
            out[f'E02_h12_{model}'] = {k: float(z[k]) for k in ['n', 'delta_wis', 'delta_mediana', 'delta_anchura', 'delta_inferior', 'delta_superior']}
    if (phase / 'curves12/CURVAS.csv').exists():
        cv = read(phase / 'curves12/CURVAS.csv')
        z = get(cv, resultado='ipc15_cuadro_15_frutas_y_verduras_indice', segundo='', escala_spei=6, variante='base', episodio_excluido='', h=4)
        out['LP_FyV_h4'] = {k: float(z[k]) for k in ['n', 'beta_sequia', 'se', 'inferior', 'superior', 'supt_inferior', 'supt_superior', 'supt_crit']}
        for k, v in [('beta_sequia', 4.207), ('inferior', 1.265), ('superior', 7.148), ('supt_inferior', 0.407), ('supt_superior', 8.006)]:
            checks.append(dict(numero=f'LP_FyV_h4.{k}', publicado=v, port=out['LP_FyV_h4'][k], ok=bool(round(out['LP_FyV_h4'][k], 3) == v)))
    return out, checks


def near_threshold_rows(new, ref):
    """T-B: rows whose flags differ only because a quantile sits within 1e-8 of the observed value."""
    a, b = read(new), read(ref)
    if len(a) != len(b):
        return None
    lst = []
    for c in ['cruce', 'cobertura80', 'bajo10', 'sobre90']:
        diff = (a[c].astype(str) != b[c].astype(str)) & ~(a[c].isna() & b[c].isna())
        for i in np.flatnonzero(diff.to_numpy()):
            dist = min(abs(a.observado[i] - a[q][i]) for q in ['q10', 'q90'])
            lst.append(dict(fila=int(i), columna=c, distancia=float(dist), admitida=bool(dist < 1e-8)))
    return lst


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--run', required=True); ap.add_argument('--exp', required=True)
    ap.add_argument('--negative-controls', action='store_true')
    ap.add_argument('--no-results-copy', action='store_true', help='do not overwrite results/PARITY.json (used by end-to-end negative controls)')
    args = ap.parse_args()
    run = Path(args.run).resolve(); exp = Path(args.exp).expanduser().resolve()
    report = dict(run=str(run.relative_to(ROOT)) if run.is_relative_to(ROOT) else run.name,
                  expediente='EXP (12_d4_inflacion_climatica, solo lectura)', python=sys.version.split()[0],
                  numpy=np.__version__, pandas=pd.__version__)
    status = []
    # T-A: Python chain over the archived forecasts.
    if (run / 'ta').exists():
        ta = section(ta_pairs(run / 'ta'), run / 'ta', exp, 1e-12)
        dn, dc = dictamen(run / 'ta')
        report['T-A'] = dict(tolerancia='exact keys/strings/ints; floats |d|<=1e-12 abs or rel', archivos=ta, dictamen=dn, dictamen_publicado=dc)
        status += [v['status'] == 'PASS' for v in ta.values()] + [c['ok'] for c in dc if not c['numero'].startswith('LP_')]
    # T-C: LP curves (run inside ta/curves12).
    if (run / 'ta/curves12').exists():
        tc = section([(f, f'curves12/{f}', f'{RI}/desarrollo/curves12/{f}') for f in CURVES], run / 'ta', exp, 1e-8, mode='abs')
        report['T-C'] = dict(tolerancia='|d|<=1e-8 abs (numpy 2.0.2)', archivos=tc)
        status += [v['status'] == 'PASS' for v in tc.values()]
        status += [c['ok'] for c in report.get('T-A', {}).get('dictamen_publicado', []) if c['numero'].startswith('LP_')]
    # T-0: panel.
    rr = run / 'r/resultados'
    if (rr / 'panel_mensual.csv').exists():
        ref = exp / RUN / 'panel_mensual.csv'
        s = sha(rr / 'panel_mensual.csv') == sha(ref)
        t0 = dict(sha_identico=s, sha256=sha(rr / 'panel_mensual.csv'))
        if not s:
            t0['detalle'] = compare(rr / 'panel_mensual.csv', ref, 1e-12, mode='abs')
        t0['status'] = 'PASS' if s or t0['detalle']['status'] == 'PASS' else 'FAIL'
        report['T-0'] = t0; status.append(t0['status'] == 'PASS')
    # T-B: R forecasts and R evaluation.
    if (rr / 'pronosticos_cuantiles.csv').exists():
        flags = ('cruce', 'cobertura80', 'bajo10', 'sobre90')
        tb = {}
        tb['pronosticos_cuantiles.csv'] = compare(rr / 'pronosticos_cuantiles.csv', exp / RUN / 'pronosticos_cuantiles.csv', 1e-8, mode='abs',
                                                  exact_cols=flags, coef_cols=('coef_q10', 'coef_q50', 'coef_q90'))
        fl = tb['pronosticos_cuantiles.csv'].get('columnas_fuera', {})
        if any(c in fl for c in flags):
            rows = near_threshold_rows(rr / 'pronosticos_cuantiles.csv', exp / RUN / 'pronosticos_cuantiles.csv')
            tb['pronosticos_cuantiles.csv']['flags_cerca_umbral'] = rows
            if rows is not None and all(x['admitida'] for x in rows):
                for c in flags: fl.pop(c, None)
                if not fl: tb['pronosticos_cuantiles.csv']['status'] = 'PASS'
        if (rr / 'pronosticos_colas.csv').exists():
            tb['pronosticos_colas.csv'] = compare(rr / 'pronosticos_colas.csv', exp / RUN / 'pronosticos_colas.csv', 1e-8, mode='abs',
                                                  exact_cols=('observado', 'eventos', 'no_eventos', 'iteraciones', 'umbral'), coef_cols=('coeficientes',))
        for f in ['metricas_cuantiles.csv', 'metricas_colas.csv']:
            if (rr / f).exists():
                tb[f] = compare(rr / f, exp / RUN / f, 1e-8, mode='abs')
        report['T-B'] = dict(tolerancia='floats |d|<=1e-8 abs; flags exact unless quantile within 1e-8 of threshold; colas/metricas per notas', archivos=tb)
        status += [v['status'] == 'PASS' for v in tb.values()]
    # T-A in cascade over the new R forecasts.
    if (run / 'cascade').exists():
        cs = section(ta_pairs(run / 'cascade'), run / 'cascade', exp, 1e-12)
        dn, dc = dictamen(run / 'cascade')
        report['T-A_cascada'] = dict(tolerancia='T-A', archivos=cs, dictamen=dn, dictamen_publicado=dc)
        status += [v['status'] == 'PASS' for v in cs.values()] + [c['ok'] for c in dc]
    # Negative controls: the comparator must reject a perturbed or truncated copy.
    if args.negative_controls:
        nc = {}
        src = run / 'ta/calibration12/METRICAS_CUANTILES.csv'
        ref = exp / f'{RI}/desarrollo/calibration12/METRICAS_CUANTILES.csv'
        if src.exists():
            with tempfile.TemporaryDirectory() as d:
                df = read(src); col = 'wis'
                p1 = Path(d) / 'perturbado.csv'; df2 = df.copy(); df2.loc[2300, col] = df2.loc[2300, col] + 1e-6; df2.to_csv(p1, index=False)
                p2 = Path(d) / 'sin_fila.csv'; df.drop(index=5).to_csv(p2, index=False)
                p3 = Path(d) / 'cadena.csv'; df3 = df.copy(); df3.loc[0, 'modelo'] = 'otro'; df3.to_csv(p3, index=False)
                for name, p in [('perturbar_wis_1e-6', p1), ('borrar_fila', p2), ('cambiar_cadena', p3)]:
                    r = compare(p, ref, 1e-12)
                    nc[name] = dict(status_comparador=r['status'], control_ok=r['status'] == 'FAIL')
                # Dictamen check must also reject a shifted published number.
                pp = Path(d) / 'ph'; (pp / 'calibration12').mkdir(parents=True)
                df4 = df.copy(); ix = df4[(df4.resultado == 'headline') & (df4.h == 12) & (df4.ventana == 'expansiva') & (df4.modelo == 'base') & (df4.metodo == 'cal60') & (df4.muestra == 'toda')].index
                df4.loc[ix, 'wis'] += 0.001; df4.to_csv(pp / 'calibration12/METRICAS_CUANTILES.csv', index=False)
                _, chk = dictamen(pp)
                nc['dictamen_wis_mas_0.001'] = dict(control_ok=not all(c['ok'] for c in chk))
        report['controles_negativos'] = nc
        status += [v['control_ok'] for v in nc.values()]
    report['veredicto'] = 'PASS' if status and all(status) else 'FAIL'
    txt = json.dumps(report, indent=2, ensure_ascii=False, default=lambda o: o.item() if hasattr(o, 'item') else str(o)) + '\n'
    (run / 'PARITY.json').write_text(txt)
    if not args.no_results_copy:
        (ROOT / 'results').mkdir(exist_ok=True); (ROOT / 'results/PARITY.json').write_text(txt)
    print('PARITY', report['veredicto'], flush=True)
    sys.exit(0 if report['veredicto'] == 'PASS' else 1)


if __name__ == '__main__':
    main()
