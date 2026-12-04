"""R4 (P2 referee M3): E01 with a common completion rule and a decomposition of the envelope width.

Usage: python3 code/robustness/e01_common.py results/robustness/B/R4
Inputs (read only): ta/calibration12/CUANTILES_RECALIBRADOS.csv and r/resultados/panel_mensual.csv of run
p1verif_20261128T2231 (the panel SHA equals the one used by ta/E01). `bound` and `interp` are copied verbatim
from code/cotas_cuantiles.py (which runs on import); the original is not modified.
"""
import os
for k in ['OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'NUMEXPR_NUM_THREADS']: os.environ[k] = '1'
import sys, json, hashlib, datetime
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / 'results/_runs/p1verif_20261128T2231'
CUANT = RUN / 'ta/calibration12/CUANTILES_RECALIBRADOS.csv'; PANEL = RUN / 'r/resultados/panel_mensual.csv'
REF = RUN / 'ta/E01/COMPARACIONES.csv'; TAB = ROOT / 'results/tables/E01_COMPARACIONES.csv'
O = Path(sys.argv[1]); O.mkdir(parents=True, exist_ok=True)
TAU = np.array([.1, .5, .9])


def bound(q, z, y):  # COPY of cotas_cuantiles.bound
    tau = np.array([.1, .5, .9]); lo = np.where(q <= z[:, None], tau, 0).max(1)
    hi = np.where(q > z[:, None], tau, 1).min(1)
    pl, pu = 1 - hi, 1 - lo; event = y > z
    return pl, pu, np.where(event, (1 - pu) ** 2, pl ** 2), np.where(event, (1 - pl) ** 2, pu ** 2)


def interp(q, z, factor):  # COPY of cotas_cuantiles.interp
    v = np.c_[q[:, 0] - factor * (q[:, 1] - q[:, 0]) / 4, q, q[:, 2] + factor * (q[:, 2] - q[:, 1]) / 4]
    p = np.zeros(len(q))
    for i, w in enumerate([.1, .4, .4, .1]):
        a, b = v[:, i], v[:, i + 1]; delta = b - a
        frac = np.divide(b - z, delta, out=np.zeros(len(q)), where=delta != 0)
        p += w * np.where(delta == 0, z < a, np.clip(frac, 0, 1))
    return p


# ---- forecasts exactly as cotas_cuantiles.py selects them
zt = pd.read_csv(PANEL, usecols=['t', 'umbral_origen_pp']).set_index('t').umbral_origen_pp
a = pd.read_csv(CUANT)
a = a[(a.resultado == 'headline') & (a.ventana == 'expansiva') & (a.metodo == 'cal60') & a.modelo.isin(['base', 'enso', 'enso_clima', 'climatologia']) & a.observado.notna()].copy()
a['umbral'] = a.t.map(zt); a = a[a.umbral.notna()]
assert not a.duplicated(['h', 't', 'modelo']).any()
q = a[['q10', 'q50', 'q90']].to_numpy(); y = a.observado.to_numpy(); z = a.umbral.to_numpy()
assert (np.diff(q, axis=1) >= 0).all()
e = (y > z).astype(float); a['evento'] = e
pl, pu, bmin, bmax = bound(q, z, y); a['p_min'] = pl; a['p_max'] = pu; a['brier_min'] = bmin; a['brier_max'] = bmax
lo = np.where(q <= z[:, None], TAU, 0).max(1); hi = np.where(q > z[:, None], TAU, 1).min(1)
a['lo'] = lo; a['hi'] = hi; a['cola'] = np.isin(lo, [0., .9]).astype(int)  # threshold in a tail segment
for f in range(3): a['brier_cola' + str(f)] = (interp(q, z, f) - e) ** 2
GF = np.round(np.arange(0, 3.0001, .25), 2); GT = np.round(np.arange(0, 1.0001, .1), 1)
for g in GF: a[f'bF{g}'] = (interp(q, z, g) - e) ** 2                      # common tail factor, linear interior
for g in GT: a[f'bT{g}'] = (1 - (lo + g * (hi - lo)) - e) ** 2              # common position inside the segment holding z
# restricted envelopes for the decomposition (independent adversarial per model, as the original)
a['bmin_colas'] = np.where(a.cola == 1, a.brier_min, a.brier_cola1); a['bmax_colas'] = np.where(a.cola == 1, a.brier_max, a.brier_cola1)
a['bmin_int'] = np.where(a.cola == 0, a.brier_min, a.brier_cola1); a['bmax_int'] = np.where(a.cola == 0, a.brier_max, a.brier_cola1)
for c in ['brier_min', 'brier_max', 'bmin_colas', 'bmax_colas', 'bmin_int', 'bmax_int']:
    assert ((a[c] >= a.brier_min - 1e-12) & (a[c] <= a.brier_max + 1e-12)).all()

vals = [c for c in a.columns if c.startswith('b') and c not in ['brier_min', 'brier_max']] + ['brier_min', 'brier_max', 'cola']
base = a[a.modelo == 'base'][['h', 't'] + vals]
Z = a.merge(base, on=['h', 't'], suffixes=('', '_base'), validate='m:1'); assert len(Z) == len(a)


def samples(x):
    return {'toda': x, 'desde2023': x[x.t >= 2023 * 12], 'sin_ventanas2020_22': x[~((x.fin_resultado >= 2020 * 12) & (x.t - 14 <= 2022 * 12 + 11))]}


# ---- parity with the original envelope
par_rows = []
for s, x in samples(Z).items():
    x = x.copy(); x['delta_min'] = x.brier_min - x.brier_max_base; x['delta_max'] = x.brier_max - x.brier_min_base
    x.loc[x.modelo == 'base', ['delta_min', 'delta_max']] = 0
    for f in range(3): x['delta_cola' + str(f)] = x['brier_cola' + str(f)] - x['brier_cola' + str(f) + '_base']
    for (h, m), g in x.groupby(['h', 'modelo']):
        r = dict(h=h, modelo=m, muestra=s, n=len(g), eventos_mensuales_media=float(g.evento.mean()), delta_min=float(g.delta_min.mean()), delta_max=float(g.delta_max.mean()),
                 **{'delta_cola' + str(f): float(g['delta_cola' + str(f)].mean()) for f in range(3)})
        r['signo_identificado'] = 'igual_objeto' if m == 'base' else 'mejora' if r['delta_max'] < 0 else 'deterioro' if r['delta_min'] > 0 else 'no_identificado'
        par_rows.append(r)
MINE = pd.DataFrame(par_rows); MINE.to_csv(O / 'REPRODUCCION_COMPARACIONES.csv', index=False)
num = ['eventos_mensuales_media', 'delta_min', 'delta_max', 'delta_cola0', 'delta_cola1', 'delta_cola2']
par = []
for ref in [REF, TAB]:
    R = pd.read_csv(ref); M = R.merge(MINE, on=['h', 'modelo', 'muestra'], suffixes=('_ref', ''), validate='1:1')
    assert len(M) == len(R) == len(MINE) and (M.n == M.n_ref).all() and (M.signo_identificado == M.signo_identificado_ref).all()
    for c in num:
        d = float(np.max(np.abs(M[c] - M[c + '_ref'])))
        par.append(dict(referencia=str(ref.relative_to(ROOT)), columna=c, filas=len(M), max_abs=d, tolerancia=1e-12, estado='PASS' if d <= 1e-12 else 'FAIL'))
P = pd.DataFrame(par); P.to_csv(O / 'PARIDAD_R4.csv', index=False)
ok = bool((P.estado == 'PASS').all())
if not ok:
    print(P.to_string()); sys.exit('R4 PARITY FAIL: no se reportan resultados nuevos')

# ---- (a) sign stability, (b) common envelopes, (c) decomposition
rows = []
for s, x in samples(Z[Z.modelo.isin(['enso_clima', 'enso'])]).items():
    for (h, m), g in x.groupby(['h', 'modelo']):
        r = dict(comparacion=('clima' if m == 'enso_clima' else 'enso') + '-base', modelo=m, h=h, muestra=s, n=len(g))
        for f in range(3): r['dBrier_f' + str(f)] = float((g['brier_cola' + str(f)] - g['brier_cola' + str(f) + '_base']).mean())
        r['signo_estable_f012'] = 'positivo' if all(r['dBrier_f' + str(f)] > 0 for f in range(3)) else 'negativo' if all(r['dBrier_f' + str(f)] < 0 for f in range(3)) else 'mixto'
        r['orig_min'] = float((g.brier_min - g.brier_max_base).mean()); r['orig_max'] = float((g.brier_max - g.brier_min_base).mean())
        for fam, grid in [('F', GF), ('T', GT)]:
            D = np.column_stack([(g[f'b{fam}{v}'] - g[f'b{fam}{v}_base']).to_numpy() for v in grid])
            mean_by = D.mean(0)
            r[f'{fam}_global_min'] = float(mean_by.min()); r[f'{fam}_global_max'] = float(mean_by.max())
            r[f'{fam}_global_argmin'] = float(grid[mean_by.argmin()]); r[f'{fam}_global_argmax'] = float(grid[mean_by.argmax()])
            r[f'{fam}_origen_min'] = float(D.min(1).mean()); r[f'{fam}_origen_max'] = float(D.max(1).mean())
            assert r['orig_min'] - 1e-12 <= r[f'{fam}_origen_min'] <= r[f'{fam}_global_min'] + 1e-12
            assert r[f'{fam}_global_max'] - 1e-12 <= r[f'{fam}_origen_max'] <= r['orig_max'] + 1e-12
        amp = r['orig_max'] - r['orig_min']
        r['amp_original'] = amp
        r['amp_colas_libres_interior_lineal'] = float((g.bmax_colas - g.bmin_colas + g.bmax_colas_base - g.bmin_colas_base).mean())
        r['amp_interior_libre_colas_f1'] = float((g.bmax_int - g.bmin_int + g.bmax_int_base - g.bmin_int_base).mean())
        r['frac_colas'] = r['amp_colas_libres_interior_lineal'] / amp if amp > 0 else np.nan
        r['frac_interior'] = r['amp_interior_libre_colas_f1'] / amp if amp > 0 else np.nan
        r['env_colas_min'] = float((g.bmin_colas - g.bmax_colas_base).mean()); r['env_colas_max'] = float((g.bmax_colas - g.bmin_colas_base).mean())
        r['env_int_min'] = float((g.bmin_int - g.bmax_int_base).mean()); r['env_int_max'] = float((g.bmax_int - g.bmin_int_base).mean())
        r['share_umbral_en_cola_modelo'] = float(g.cola.mean()); r['share_umbral_en_cola_base'] = float(g.cola_base.mean())
        rows.append(r)
E = pd.DataFrame(rows); E.to_csv(O / 'E01_REGLA_COMUN.csv', index=False)
assert np.allclose(E.frac_colas + E.frac_interior, 1, atol=1e-10, equal_nan=True)
h12 = E[(E.muestra == 'toda') & (E.h == 12)].set_index('comparacion')
regla = {}
for cmpn, r in h12.iterrows():
    regla[cmpn] = {fam: ('excluye_cero_base_gana' if r[f'{fam}_origen_min'] > 0 else 'no_excluye_cero') for fam in ['F', 'T']}
    regla[cmpn].update({fam + '_global': ('excluye_cero_base_gana' if r[f'{fam}_global_min'] > 0 else 'no_excluye_cero') for fam in ['F', 'T']})


def sha(p):
    hh = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''): hh.update(b)
    return hh.hexdigest()


json.dump(dict(paridad='PASS', fecha_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(), regla_lectura_h12_toda=regla,
               familias={'F': 'factor de cola comun en {0,0.25,...,3} (familia interp de cotas_cuantiles), interior lineal',
                         'T': 'posicion comun theta en {0,0.1,...,1}: fraccion de la masa del tramo que contiene el umbral situada debajo de el (cualquier tramo, incl. colas)'},
               envolventes={'global': 'un parametro comun para toda la muestra; min/max sobre la grilla de la media',
                            'origen': 'parametro comun a ambos modelos pero elegido adversamente en cada origen (h,t); media de min/max'},
               descomposicion='amplitud original = media(W_modelo+W_base); se reparte exactamente segun el tramo (cola o interior) donde cae el umbral en cada pronostico',
               insumos={str(p.relative_to(ROOT)): sha(p) for p in [CUANT, PANEL, REF, TAB]}), open(O / 'RESUMEN.json', 'w'), indent=2, ensure_ascii=False)
print('R4 PARITY PASS', json.dumps(regla), flush=True)
