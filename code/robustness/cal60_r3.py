"""R3 cal60: applies code/calibration12.py, imported unmodified, to the R3 forecasts.
Usage (repo root): python3 code/robustness/cal60_r3.py <stage>   stage: run | eval
run : builds results/robustness/A/_cal_input/resultados/ (R3 forecasts + the run's pronosticos_colas.csv,
      which calibration12 also reads; its tail outputs are by-products, not used) and imports calibration12
      with P12_OLD pointing there; output in results/robustness/A/cal60_R3/.
eval: parity of recalibrated base/enso_clima vs the run's CUANTILES_RECALIBRADOS (|d| <= 1e-8) and
      paired cal60 WIS contrasts (new model minus base), HAC bw=max(12,h+2) as calibration12, HLN, EWC.
"""
import os, sys, shutil
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]; A = ROOT / 'results/robustness/A'
RUN = ROOT / 'results/_runs/p1verif_20261128T2231'
stage = sys.argv[1]
if stage == 'run':
    src = A / '_cal_input/resultados'; src.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(A / 'R3_PRONOSTICOS.csv', src / 'pronosticos_cuantiles.csv')
    shutil.copyfile(RUN / 'r/resultados/pronosticos_colas.csv', src / 'pronosticos_colas.csv')
    os.environ['P12_OLD'] = str(src.parent); sys.argv = ['calibration12.py', str(A / 'cal60_R3')]
    sys.path.insert(0, str(ROOT / 'code'))
    import calibration12  # noqa: F401  (runs the unmodified script)
else:
    import numpy as np, pandas as pd
    sys.path.insert(0, str(Path(__file__).parent)); from grid_inference import tests, holm
    new = pd.read_csv(A / 'cal60_R3/CUANTILES_RECALIBRADOS.csv'); new = new[new.metodo == 'cal60']
    old = pd.read_csv(RUN / 'cascade/calibration12/CUANTILES_RECALIBRADOS.csv')
    old = old[(old.metodo == 'cal60') & old.resultado.isin(['headline', 'alimentos']) & old.modelo.isin(['base', 'enso_clima'])]
    key = ['resultado', 'h', 'ventana', 'modelo', 't']; nb = new[new.modelo.isin(['base', 'enso_clima'])]
    m = old.merge(nb, on=key, suffixes=('_o', '_n'), validate='1:1')
    par = {c: float(np.nanmax(np.abs(m[c + '_o'] - m[c + '_n']))) for c in ['q10', 'q50', 'q90', 'wis']}
    ok = len(m) == len(old) == len(nb) and max(par.values()) <= 1e-8
    pd.DataFrame([dict(filas_origen=len(old), filas_nuevas=len(nb), filas_comunes=len(m), **{'max_abs_' + c: v for c, v in par.items()}, tolerancia=1e-8, paridad='PASA' if ok else 'FALLA')]).to_csv(A / 'R3_CAL60_PARIDAD.csv', index=False)
    print('cal60 paridad', 'PASA' if ok else 'FALLA', par, len(old), len(nb), len(m))
    if not ok: sys.exit(0)
    e = new[new.observado.notna()]; k2 = ['resultado', 'h', 'ventana', 't']; base = e[e.modelo == 'base'][k2 + ['wis']]; rows = []
    for model in ['enso1', 'enso_ma12', 'clima_pc1', 'spei6', 'enso_clima']:
        d = e[e.modelo == model].merge(base, on=k2, suffixes=('', '_base'), validate='1:1')
        for (r, h, w), z in d.groupby(['resultado', 'h', 'ventana']):
            if len(z) < 24: continue
            rows.append(dict(resultado=r, h=h, ventana=w, modelo=model, metodo='cal60', wis_modelo=z.wis.mean(), wis_base=z.wis_base.mean(),
                             cobertura80=float(((z.observado >= z.q10) & (z.observado <= z.q90)).mean()), **tests(z.wis - z.wis_base, z.t, h, max(12, h + 2))))
    c = pd.DataFrame(rows); c['familia_holm'] = np.where(c.modelo == 'enso_clima', 'referencia_enso_clima', 'R3_nuevos_cal60'); c['p_holm'] = np.nan; c['tamano_familia_holm'] = 0
    for fam, ix in c.groupby('familia_holm').groups.items():
        adj, mm = holm(c.loc[ix, 'p_hac']); c.loc[ix, 'p_holm'] = adj; c.loc[ix, 'tamano_familia_holm'] = mm
    c.to_csv(A / 'R3_CAL60_COMPARACIONES.csv', index=False)
    imp = c[(c.familia_holm == 'R3_nuevos_cal60') & (c.delta < 0)]
    print('cal60 familia', int(c[c.familia_holm == 'R3_nuevos_cal60'].tamano_familia_holm.iloc[0]), 'mejoras', len(imp), 'p_holm min', imp.p_holm.min() if len(imp) else None)
