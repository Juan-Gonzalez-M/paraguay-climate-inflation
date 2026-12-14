"""R3 SPEI6 with a pre-evaluation normal (prepublication review, F1): parity and paired WIS contrasts.
Usage (repo root): python3 code/robustness/spei_prior_eval.py
Inputs: results/robustness/A/R3_PRONOSTICOS.csv (original R3), results/robustness/A/spei_prior/R3_PRONOSTICOS.csv
(SPEI6 refitted on 1991-2008, out-of-support month -> NA) and results/robustness/A/spei_prior_acotado/R3_PRONOSTICOS.csv
(same, out-of-support month set to the most extreme finite value). Both produced by forecast_robustness.R, unmodified.
Parity: the five models other than spei6 must equal the original R3 (same keys, |d| <= 1e-8 in q10, q50, q90, wis).
Contrasts (spei6 minus base, WIS, tests() of grid_inference.py with bw = max(12, h+1), Holm within each 48-cell family):
  original_comunes : original SPEI6 on the origins where the prior-normal SPEI6 is estimated   (variant a, reference)
  previa_comunes   : prior-normal SPEI6, same origins                                          (variant a, principal)
  original_todos   : original SPEI6, all origins (as in R3_COMPARACIONES)
  previa_acotada   : prior-normal SPEI6 with the out-of-support month bounded, all origins     (variant b)
cal60 (calibration12, via spei_prior_cal60.py): only for variant b. Variant a cannot be recalibrated with the
unmodified calibration12, which asserts contiguous origins per group (the prior-normal SPEI6 stops at 2020-09).
Parity of recalibrated base/enso_clima vs results/robustness/A/cal60_R3 (|d| <= 1e-8); families cal60_original
(spei6 of cal60_R3) and cal60_previa_acotada, HAC bw = max(12, h+2) as calibration12, cells with n >= 24.
Writes results/robustness/A/spei_prior/R3_SPEI6_PARIDAD.csv and ROB_R3_SPEI6_NORMAL_PREVIA.csv.
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent)); from grid_inference import tests, holm
A = Path(__file__).resolve().parents[2] / 'results/robustness/A'
key = ['resultado', 'h', 'ventana', 't', 'modelo']; k2 = key[:-1]
old = pd.read_csv(A / 'R3_PRONOSTICOS.csv')
runs = {'previa': pd.read_csv(A / 'spei_prior/R3_PRONOSTICOS.csv'), 'acotada': pd.read_csv(A / 'spei_prior_acotado/R3_PRONOSTICOS.csv')}
rows, ok_all = [], True
for name, new in runs.items():
    o = old[old.modelo != 'spei6']; n = new[new.modelo != 'spei6']
    ko, kn = set(map(tuple, o[key].values)), set(map(tuple, n[key].values))
    m = o.merge(n, on=key, suffixes=('_o', '_n'), validate='1:1')
    par = {c: float(np.nanmax(np.abs(m[c + '_o'] - m[c + '_n']))) for c in ['q10', 'q50', 'q90', 'wis']}
    nanm = int((m.wis_o.isna() != m.wis_n.isna()).sum()); ok = ko == kn and max(par.values()) <= 1e-8 and nanm == 0; ok_all &= ok
    rows.append(dict(variante=name, filas_origen=len(ko), filas_nuevas=len(kn), wis_nan_discrepantes=nanm, **{'max_abs_' + c: v for c, v in par.items()},
                     filas_spei6=int((new.modelo == 'spei6').sum()), filas_spei6_origen=int((old.modelo == 'spei6').sum()), tolerancia=1e-8, paridad='PASA' if ok else 'FALLA'))
pd.DataFrame(rows).to_csv(A / 'spei_prior/R3_SPEI6_PARIDAD.csv', index=False); print(pd.DataFrame(rows).to_string())
if not ok_all: sys.exit('paridad falla: no se reporta la variante')

def obs(x): return x[np.isfinite(x.observado)]
eo, ep, ea = obs(old), obs(runs['previa']), obs(runs['acotada'])
base = eo[eo.modelo == 'base'][k2 + ['wis']]
common = ep[ep.modelo == 'spei6'][k2]
sets = {'original_comunes': eo[eo.modelo == 'spei6'].merge(common, on=k2, validate='1:1'),
        'previa_comunes': ep[ep.modelo == 'spei6'],
        'original_todos': eo[eo.modelo == 'spei6'],
        'previa_acotada': ea[ea.modelo == 'spei6']}
out = []
for fam, s in sets.items():
    d = s.merge(base, on=k2, suffixes=('', '_base'), validate='1:1')
    for (r, h, w), z in d.groupby(['resultado', 'h', 'ventana']):
        out.append(dict(familia=fam, resultado=r, h=h, ventana=w, origen_min=z.fecha.min(), origen_max=z.fecha.max(), wis_spei6=z.wis.mean(), wis_base=z.wis_base.mean(),
                        **tests(z.wis - z.wis_base, z.t, h, max(12, h + 1))))
co = pd.read_csv(A / 'cal60_R3/CUANTILES_RECALIBRADOS.csv'); co = co[co.metodo == 'cal60']
cn = pd.read_csv(A / 'spei_prior_acotado/cal60/CUANTILES_RECALIBRADOS.csv'); cn = cn[cn.metodo == 'cal60']
kc = ['resultado', 'h', 'ventana', 'modelo', 't']; o = co[co.modelo != 'spei6']; n = cn[cn.modelo != 'spei6']
m = o.merge(n, on=kc, suffixes=('_o', '_n'), validate='1:1'); par = {c: float(np.nanmax(np.abs(m[c + '_o'] - m[c + '_n']))) for c in ['q10', 'q50', 'q90', 'wis']}
okc = len(m) == len(o) == len(n) and max(par.values()) <= 1e-8
pd.DataFrame([dict(variante='acotada_cal60', filas_origen=len(o), filas_nuevas=len(n), filas_comunes=len(m), **{'max_abs_' + c: v for c, v in par.items()}, tolerancia=1e-8,
                   paridad='PASA' if okc else 'FALLA')]).to_csv(A / 'spei_prior/R3_SPEI6_CAL60_PARIDAD.csv', index=False); print('cal60 paridad', 'PASA' if okc else 'FALLA', par)
if not okc: sys.exit('paridad cal60 falla')
for fam, x in {'cal60_original': co, 'cal60_previa_acotada': cn}.items():
    e = x[x.observado.notna()]; d = e[e.modelo == 'spei6'].merge(e[e.modelo == 'base'][k2 + ['wis']], on=k2, suffixes=('', '_base'), validate='1:1')
    for (r, h, w), z in d.groupby(['resultado', 'h', 'ventana']):
        if len(z) < 24: continue
        out.append(dict(familia=fam, resultado=r, h=h, ventana=w, origen_min=int(z.t.min()), origen_max=int(z.t.max()), wis_spei6=z.wis.mean(), wis_base=z.wis_base.mean(),
                        **tests(z.wis - z.wis_base, z.t, h, max(12, h + 2))))
c = pd.DataFrame(out); c['p_holm'] = np.nan; c['tamano_familia_holm'] = 0
for fam, ix in c.groupby('familia').groups.items():
    adj, mm = holm(c.loc[ix, 'p_hac']); c.loc[ix, 'p_holm'] = adj; c.loc[ix, 'tamano_familia_holm'] = mm
c.to_csv(A / 'spei_prior/ROB_R3_SPEI6_NORMAL_PREVIA.csv', index=False)
s = c.groupby('familia').apply(lambda x: pd.Series(dict(celdas=len(x), n_min=int(x.n.min()), n_max=int(x.n.max()), neg=int((x.delta < 0).sum()),
                                                       neg_alim=int(((x.delta < 0) & (x.resultado == 'alimentos')).sum()),
                                                       mejora_p05=int(((x.delta < 0) & (x.p_hac < 0.05)).sum()), peor_p05=int(((x.delta > 0) & (x.p_hac < 0.05)).sum()),
                                                       holm_min_mejoras=x.loc[x.delta < 0, 'p_holm'].min())), include_groups=False)
print(s.to_string())
