"""Bloque A (p2_robustez_spec.md): R1 grid tabulation, R2 alternative inference, R3 parity + comparisons.
Usage (repo root): python3 code/robustness/grid_inference.py <stage> ;  stage: r1 | r2 | r3
Reads only results/_runs/p1verif_20261128T2231 and results/robustness/A; writes results/robustness/A.
Tests on paired loss differentials d_t (model minus base), ordered by origin month t:
 * HAC: exact replica of evaluacion.R::hac12 on an intercept (calendar-distance Bartlett, bw lags,
   n/(n-1) scaling, t(n-1)) = also common12.paired (bw differs: R uses max(12,h+1), cal60 max(12,h+2)).
 * HLN: Harvey-Leybourne-Newbold (1997): DM with rectangular kernel up to k-1 calendar lags, k = h+2
   (target t+h, last predictor t-2), times sqrt((n+1-2k+k(k-1)/n)/n), t(n-1). NA if variance <= 0.
 * EWC: Lazarus-Lewis-Stock-Watson (2018), B = ceil(0.4 n^(2/3)) cosine projections over the ordered
   sample, t(B).
"""
import sys, hashlib, math
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import t as student

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / 'results/_runs/p1verif_20261128T2231'
RES = RUN / 'r/resultados'
OUT = ROOT / 'results/robustness/A'

def hac(d, t, bw, min_n=24):
    d = np.asarray(d, float); t = np.asarray(t, int); n = len(d)
    if n < max(min_n, 3): return dict(n=n, delta=float(d.mean()) if n else np.nan, se=np.nan, p_hac=np.nan, estado_hac='muestra_insuficiente')
    assert len(np.unique(t)) == n
    m = d.mean(); u = d - m; meat = float(u @ u); pos = {tt: k for k, tt in enumerate(t)}
    for l in range(1, bw + 1):
        idx = [(k, pos[tt - l]) for k, tt in enumerate(t) if tt - l in pos]
        if idx:
            a = sum(u[i] * u[j] for i, j in idx); meat += (1 - l / (bw + 1)) * 2 * a
    v = meat / n**2 * n / (n - 1); se = math.sqrt(max(0.0, v))
    return dict(n=n, delta=float(m), se=se, p_hac=float(2 * student.sf(abs(m / se), n - 1)), estado_hac='estimado')

def hln(d, t, k):
    d = np.asarray(d, float); t = np.asarray(t, int); n = len(d); m = d.mean(); u = d - m; pos = {tt: j for j, tt in enumerate(t)}
    g = float(u @ u) / n
    for l in range(1, k):
        g += 2 * sum(u[j] * u[pos[tt - l]] for j, tt in enumerate(t) if tt - l in pos) / n
    if g <= 0: return dict(p_hln=np.nan, estado_hln='varianza_rectangular_no_positiva')
    dm = m / math.sqrt(g / n); c = math.sqrt((n + 1 - 2 * k + k * (k - 1) / n) / n)
    return dict(p_hln=float(2 * student.sf(abs(c * dm), n - 1)), estado_hln='estimado')

def ewc(d):
    d = np.asarray(d, float); n = len(d); B = math.ceil(0.4 * n ** (2 / 3)); m = d.mean(); u = d - m; s = np.arange(1, n + 1)
    lam = np.array([math.sqrt(2 / n) * np.sum(np.cos(math.pi * j * (s - 0.5) / n) * u) for j in range(1, B + 1)])
    om = float(np.mean(lam ** 2)); ts = math.sqrt(n) * m / math.sqrt(om)
    return dict(B_ewc=B, p_ewc=float(2 * student.sf(abs(ts), B)))

def tests(d, t, h, bw):
    o = np.argsort(t); d = np.asarray(d, float)[o]; t = np.asarray(t, int)[o]
    r = hac(d, t, bw)
    if r['estado_hac'] != 'estimado': return r
    r.update(hln(d, t, h + 2)); r.update(ewc(d)); r['huecos_calendario'] = int(t[-1] - t[0] + 1 - len(t))
    return r

def holm(p):
    p = np.asarray(p, float); out = np.full(len(p), np.nan); ok = np.flatnonzero(np.isfinite(p)); m = len(ok)
    if m == 0: return out, 0
    o = ok[np.argsort(p[ok], kind='stable')]; adj = np.minimum(1, (m - np.arange(m)) * p[o]); adj = np.maximum.accumulate(adj)
    out[o] = adj; return out, m

def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''): h.update(b)
    return h.hexdigest()

def r1():
    g = pd.read_csv(RES / 'comparaciones_pareadas_distribuciones.csv')
    g['familia_holm'] = g.modelo + '|' + g.perdida
    g['tamano_familia_holm'] = 0; g['p_holm_recalculado'] = np.nan
    for fam, ix in g.groupby('familia_holm').groups.items():
        adj, m = holm(g.loc[ix, 'p']); g.loc[ix, 'p_holm_recalculado'] = adj; g.loc[ix, 'tamano_familia_holm'] = m
    dev = float(np.nanmax(np.abs(g.p_holm - g.p_holm_recalculado)))
    g.to_csv(OUT / 'R1_GRILLA.csv', index=False)
    rows = []
    for keys, z in list(g.groupby(['ventana'])) + list(g.groupby(['ventana', 'modelo', 'perdida'])):
        keys = keys if isinstance(keys, tuple) else (keys,)
        rows.append(dict(ventana=keys[0], modelo=keys[1] if len(keys) > 1 else 'todos', perdida=keys[2] if len(keys) > 2 else 'todas',
                         celdas=len(z), con_p=int(z.p.notna().sum()), delta_neg=int((z.delta < 0).sum()),
                         p05_mejora=int(((z.p < .05) & (z.delta < 0)).sum()), p05_empeora=int(((z.p < .05) & (z.delta > 0)).sum()),
                         holm05_mejora=int(((z.p_holm < .05) & (z.delta < 0)).sum()), holm05_empeora=int(((z.p_holm < .05) & (z.delta > 0)).sum())))
    pd.DataFrame(rows).to_csv(OUT / 'R1_CONTEOS.csv', index=False)
    fams = g.groupby('familia_holm').tamano_familia_holm.first()
    spec = [
        ('pronostico_cuantiles', 'resultados', 'headline;alimentos;subyacente;subyacente_x1;sae', 'distribuciones.R'),
        ('pronostico_cuantiles', 'horizontes', '1..12', 'distribuciones.R'),
        ('pronostico_cuantiles', 'ventanas', 'expansiva;ultimos120 (orígenes desde 2010-01; entrenamiento desde 1995; mínimo max(120,5k) sobre enso_clima)', 'distribuciones.R'),
        ('pronostico_cuantiles', 'modelos', 'base;enso;enso_clima;random_walk;climatologia (QR tau 0.1/0.5/0.9, rq.fit.fnb)', 'distribuciones.R'),
        ('evaluacion_cuantiles', 'perdidas_comparadas', 'wis;crps_cola1', 'evaluacion.R'),
        ('evaluacion_cuantiles', 'perdidas_reportadas', 'wis;crps_cola0;crps_cola1;crps_cola2;mae_mediana;cobertura80;bajo10;sobre90;ancho80', 'evaluacion.R'),
        ('evaluacion_cuantiles', 'benchmark', 'base (pareado por resultado,h,ventana,t)', 'evaluacion.R'),
        ('evaluacion_cuantiles', 'submuestras_metricas', 'toda;sin_2020_2022', 'evaluacion.R'),
        ('evaluacion_cuantiles', 'inferencia', 'HAC calendario Bartlett bw=max(12,h+1), t(n-1), min_n 24', 'evaluacion.R'),
        ('evaluacion_cuantiles', 'familias_holm', '; '.join(f'{k}: {v}' for k, v in fams.items()) + ' (modelo×pérdida sobre resultado×h×ventana)', 'evaluacion.R'),
        ('colas_logit', 'modelos_lambda', 'base,enso,enso_clima con lambda 0.1;1;10 (ridge logit); frecuencia, persistencia (lambda 0); solo headline, umbral meta+2', 'distribuciones.R'),
        ('colas_logit', 'comparacion', 'Brier vs base lambda=1; modelos lambda 1 (o 0)', 'evaluacion.R'),
        ('benchmark_EVE', 'objetivos', 'proximos12_meses (h12); anio_calendario_t', 'evaluacion.R'),
        ('recalibracion', 'metodos', 'cal60;cal_expansiva (mínimo 36, objetivo<=origen-2)', 'calibration12.py'),
        ('recalibracion', 'submuestras', 'toda;2010_2019;2020_2022;2023_2026;sin_2020_2022_ventana_anual', 'calibration12.py'),
        ('recalibracion', 'inferencia', 'HAC calendario bw=max(12,h+2); bloques móviles L12/L24 (headline expansiva cal60 h1/6/12)', 'calibration12.py'),
        ('recalibracion_colas', 'metodos', 'mezcla50;frecuencia_reciente;intercepto_ridge1 (ventana 60)', 'calibration12.py'),
        ('colas_estabilidad', 'variantes', 'frecuencia_60;frecuencia_120; CDF de cuantiles con factor de cola 0;1;2; submuestras toda;desde2023;sin2020_22_ventana_anual', 'tails_stability12.py'),
        ('E01', 'completaciones', 'interpolación por tramos con factor de cola 0;1;2 y envolvente', 'cotas_cuantiles.py'),
        ('LP', 'variantes', 'base;HAC24;exclude_full_COVID;from2008;no_globals;globals_lag1;dynamic; escala SPEI 3/12 (base); exclude_origin_COVID;from2018; pares base/common2008/exclude_full_COVID; retirar episodios', 'curves12.py'),
        ('LP', 'inferencia', 'HAC13 (HAC24 en variante); banda sup-t por Cholesky', 'curves12.py'),
    ]
    pd.DataFrame(spec, columns=['bloque', 'dimension', 'valores', 'fuente_codigo']).to_csv(OUT / 'ESPECIFICACIONES.csv', index=False)
    print('R1 max|p_holm - recalculado| =', dev); print(pd.DataFrame(rows).head(2).to_string()); print(fams.to_string())

def r2():
    q = pd.read_csv(RES / 'pronosticos_cuantiles.csv', usecols=lambda c: not c.startswith('coef'))
    q = q[(q.resultado == 'headline') & np.isfinite(q.observado)]
    ref = pd.read_csv(RES / 'comparaciones_pareadas_distribuciones.csv')
    cal = pd.read_csv(RUN / 'cascade/calibration12/CUANTILES_RECALIBRADOS.csv')
    cal = cal[(cal.resultado == 'headline') & (cal.metodo == 'cal60') & cal.observado.notna()]
    cref = pd.read_csv(RUN / 'cascade/calibration12/CONTRASTES_WIS.csv')
    cref = cref[(cref.comparacion == 'modelo_menos_base_calibrados') & (cref.metodo == 'cal60') & (cref.resultado == 'headline')]
    rows = []; key = ['resultado', 'h', 'ventana', 't']
    for model in ['enso_clima', 'enso']:
        d = q[q.modelo == model].merge(q[q.modelo == 'base'][key + ['wis']], on=key, suffixes=('', '_base'), validate='1:1')
        for (h, w), z in d.groupby(['h', 'ventana']):
            r = tests(z.wis - z.wis_base, z.t, h, max(12, h + 1))
            o = ref[(ref.resultado == 'headline') & (ref.h == h) & (ref.ventana == w) & (ref.modelo == model) & (ref.perdida == 'wis')]
            rows.append(dict(modelo=model, calibracion='sin_calibrar', h=h, ventana=w, **r, p_origen=float(o.p.iloc[0]), p_holm_origen=float(o.p_holm.iloc[0])))
        c = cal[cal.modelo == model].merge(cal[cal.modelo == 'base'][key + ['wis']], on=key, suffixes=('', '_base'), validate='1:1')
        for (h, w), z in c.groupby(['h', 'ventana']):
            if len(z) < 24: continue
            r = tests(z.wis - z.wis_base, z.t, h, max(12, h + 2))
            o = cref[(cref.h == h) & (cref.ventana == w) & (cref.modelo == model)]
            rows.append(dict(modelo=model, calibracion='cal60', h=h, ventana=w, **r, p_origen=float(o.p.iloc[0]) if len(o) else np.nan, p_holm_origen=np.nan))
    f = pd.DataFrame(rows); f['dif_p_paridad'] = (f.p_hac - f.p_origen).abs(); f.to_csv(OUT / 'R2_INFERENCIA_ALTERNATIVA.csv', index=False)
    for cl, z in f.groupby('calibracion'): print('R2 paridad', cl, 'max|dp| =', z.dif_p_paridad.max(), 'n =', len(z), 'ventanas', sorted(z.ventana.unique()))

def r3():
    new = pd.read_csv(OUT / 'R3_PRONOSTICOS.csv')
    old = pd.read_csv(RES / 'pronosticos_cuantiles.csv', usecols=lambda c: not c.startswith('coef'))
    key = ['resultado', 'h', 'ventana', 't', 'modelo']
    o = old[old.resultado.isin(['headline', 'alimentos']) & old.modelo.isin(['base', 'enso_clima'])]
    nb = new[new.modelo.isin(['base', 'enso_clima'])]
    ko = set(map(tuple, o[key].values)); kn = set(map(tuple, nb[key].values))
    m = o.merge(nb, on=key, suffixes=('_o', '_n'), validate='1:1')
    par = {c: float(np.nanmax(np.abs(m[c + '_o'] - m[c + '_n']))) for c in ['q10', 'q50', 'q90', 'wis']}
    nan_mismatch = int((m.wis_o.isna() != m.wis_n.isna()).sum())
    ok = ko == kn and max(par.values()) <= 1e-8 and nan_mismatch == 0
    pd.DataFrame([dict(filas_origen=len(ko), filas_nuevas=len(kn), claves_solo_origen=len(ko - kn), claves_solo_nuevas=len(kn - ko), wis_nan_discrepantes=nan_mismatch,
                       **{'max_abs_' + c: v for c, v in par.items()}, tolerancia=1e-8, paridad='PASA' if ok else 'FALLA')]).to_csv(OUT / 'R3_PARIDAD.csv', index=False)
    print('R3 paridad', 'PASA' if ok else 'FALLA', par, len(ko), len(kn), len(ko - kn), len(kn - ko))
    if not ok: print('R3: paridad falla; no se reportan modelos nuevos'); return
    e = new[np.isfinite(new.observado)]
    met = e.groupby(['resultado', 'ventana', 'h', 'modelo']).agg(n=('t', 'size'), wis=('wis', 'mean'), cobertura80=('cobertura80', 'mean'), ancho80=('q90', 'mean')).reset_index()
    met['ancho80'] = e.assign(a=e.q90 - e.q10).groupby(['resultado', 'ventana', 'h', 'modelo']).a.mean().values
    met.to_csv(OUT / 'R3_METRICAS.csv', index=False)
    k2 = ['resultado', 'h', 'ventana', 't']; base = e[e.modelo == 'base'][k2 + ['wis']]; rows = []
    for model in ['enso1', 'enso_ma12', 'clima_pc1', 'spei6', 'enso_clima']:
        d = e[e.modelo == model].merge(base, on=k2, suffixes=('', '_base'), validate='1:1')
        nbase = e[e.modelo == 'base'].groupby(['resultado', 'h', 'ventana']).size()
        for (r, h, w), z in d.groupby(['resultado', 'h', 'ventana']):
            rows.append(dict(resultado=r, h=h, ventana=w, modelo=model, n_base=int(nbase[(r, h, w)]), skill=1 - z.wis.mean() / z.wis_base.mean(),
                             **tests(z.wis - z.wis_base, z.t, h, max(12, h + 1))))
    c = pd.DataFrame(rows); c['familia_holm'] = np.where(c.modelo == 'enso_clima', 'referencia_enso_clima', 'R3_nuevos'); c['p_holm'] = np.nan; c['tamano_familia_holm'] = 0
    for fam, ix in c.groupby('familia_holm').groups.items():
        adj, mm = holm(c.loc[ix, 'p_hac']); c.loc[ix, 'p_holm'] = adj; c.loc[ix, 'tamano_familia_holm'] = mm
    c.to_csv(OUT / 'R3_COMPARACIONES.csv', index=False)
    imp = c[(c.familia_holm == 'R3_nuevos') & (c.delta < 0)]
    print('R3 familia', int(c[c.familia_holm == 'R3_nuevos'].tamano_familia_holm.iloc[0]), 'mejoras', len(imp), 'p_holm min mejoras', imp.p_holm.min() if len(imp) else None,
          'n<n_base', int((c.n < c.n_base).sum()))

if __name__ == '__main__':
    {'r1': r1, 'r2': r2, 'r3': r3}[sys.argv[1]]()
