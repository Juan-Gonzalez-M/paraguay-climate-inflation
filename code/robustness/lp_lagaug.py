"""R5 (P2 referee M4, m10): LP with separate lag augmentation and EHW errors.

Usage: P12_OLD=results/_runs/p1verif_20261128T2231/r python3 code/robustness/lp_lagaug.py results/robustness/B/R5
`design` and `curve` are copied from code/curves12.py (which runs on import) without changing the original;
the only additions are the variant `lagaug_shock` and an explicit bandwidth argument (bw=0 -> EHW/HC1 scores,
the same finite-sample factor sqrt(n/(n-k)) as the original). Seed and sup-t procedure are unchanged.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common12 import *  # noqa: F401,F403  (no side effects: env threads, paths, helpers)

start = time.monotonic(); out = Path(sys.argv[1]); out.mkdir(exist_ok=True, parents=True)
RUN = ROOT / 'results/_runs/p1verif_20261128T2231'
PANEL = OLD / 'resultados/panel_mensual.csv'
p = pd.read_csv(PANEL); t = p.t.to_numpy(dtype=int)
names = ['ipc_bienes_alimenticios', 'ipc_alimenticios_sin_fyv', 'ipc15_cuadro_15_frutas_y_verduras_indice', 'ipc_indice', 'ipcsae']
Y = {s: p['y_' + s].to_numpy() for s in names}; globalx = p[['c_alimentos_indice_mundial', 'c_pyg_usd_prom_venta']].to_numpy()
season = np.eye(12)[t % 12][:, 1:]


def design(s, h, scale=6, variant='base', other=None, delete=None):
    # COPY of curves12.design + variant 'lagaug_shock' (shock lags 1-2, contemporaneous globals as in base).
    y = Y[s]; dy = y - lag(y, 1); sp = p[f'PY_spei_{scale}'].to_numpy(); dry = -np.minimum(sp, 0); wet = np.maximum(sp, 0)
    cols = [np.ones(len(t)), dry, wet, lag(dy, 1), lag(dy, 2)]; terms = ['intercept', 'dry', 'wet', 'own_lag1', 'own_lag2']
    if variant != 'no_globals':
        gx = globalx if variant not in ['globals_lag1', 'dynamic'] else np.column_stack([lag(globalx[:, i], 1) for i in range(2)])
        cols.extend(gx.T); terms += ['global_food', 'fx']
    if variant in ['dynamic', 'lagaug_shock']:
        cols.extend([lag(dry, 1), lag(wet, 1), lag(dry, 2), lag(wet, 2)]); terms += ['dry_lag1', 'wet_lag1', 'dry_lag2', 'wet_lag2']
    if other:
        dy2 = Y[other] - lag(Y[other], 1); cols.extend([lag(dy2, 1), lag(dy2, 2)]); terms += ['other_lag1', 'other_lag2']
    X = np.column_stack(cols + [season[:, j] for j in range(11)]); terms += ['month' + str(j) for j in range(2, 13)]
    dep = lag(y, -h) - lag(y, 1)
    if other: dep -= lag(Y[other], -h) - lag(Y[other], 1)
    keep = np.isfinite(dep) & np.isfinite(X).all(axis=1) & (t >= month('1995-02')) & (t <= month('2026-07'))
    if variant in ['from2008', 'common2008']: keep &= t >= month('2008-01')
    if variant == 'from2018': keep &= t >= month('2018-01')
    if variant == 'exclude_full_COVID': keep &= ~((t + h >= month('2020-01')) & (t - 3 <= month('2022-12')))
    if variant == 'exclude_origin_COVID': keep &= ~((t >= month('2020-01')) & (t <= month('2022-12')))
    if delete: keep &= ~((t + h >= delete['inicio']) & (t - 3 <= delete['fin']))
    return dep, X, keep, terms


def curve(s, scale, variant, bw=None, other=None):
    # COPY of curves12.curve; bw=None reproduces the original rule (24 for HAC24, else 13); bw=0 gives EHW.
    if bw is None: bw = 24 if variant == 'HAC24' else 13
    ff = []
    for h in range(13):
        y, X, keep, terms = design(s, h, scale, variant, other)
        n = keep.sum(); k = X.shape[1]
        if n < max(60, 3 * k) or np.linalg.matrix_rank(X[keep]) < k: return None
        f = fit(y[keep], X[keep], t[keep], bw); ff.append(f)
    S = np.zeros((len(t), 13))
    for h, f in enumerate(ff): S[np.searchsorted(t, f['t']), h] = f['score'][:, 1]
    V = hac_scores(S, bw)
    eigen = np.linalg.eigvalsh(V); assert eigen.min() > -1e-8
    se = np.sqrt(np.diag(V)); rng = np.random.default_rng(120610); assert eigen.min() > 0
    Z = mm(rng.normal(size=(100000, 13)), np.linalg.cholesky(V).T)
    critical = float(np.quantile(np.max(np.abs(Z) / se, axis=1), .95))
    result = []
    for h, f in enumerate(ff):
        crit = student.ppf(.975, f['n'] - f['k']); b = float(f['b'][1]); sv = float(se[h])
        result.append(dict(resultado=s, segundo=other or '', escala_spei=scale, variante=variant, errores='EHW' if bw == 0 else f'HAC{bw}',
                           h=h, n=f['n'], k=f['k'], beta_sequia=b, se=sv, inferior=b - crit * sv, superior=b + crit * sv,
                           supt_inferior=b - critical * sv, supt_superior=b + critical * sv, supt_crit=critical,
                           condicion=f['condition'], eigen_min=float(eigen.min())))
    return result


FYV, BA, SAE = names[2], names[0], names[4]
rows = []
# Parity block: the variants the spec names, for every series where curves12 estimated them.
for s in names:
    for var in ['base', 'from2008', 'globals_lag1', 'dynamic']:
        z = curve(s, 6, var)
        if z: rows += z
rows += curve(BA, 6, 'exclude_origin_COVID')
# New estimates (R5): report series only.
for s in [FYV, BA, SAE]:
    for var in ['lagaug_shock']:
        z = curve(s, 6, var)
        if z: rows += z
    for var in ['base', 'lagaug_shock', 'dynamic']:
        z = curve(s, 6, var, bw=0)
        if z: rows += z
for s in [FYV, SAE]:  # not estimated by curves12 (only for bienes alimenticios); labelled as new
    z = curve(s, 6, 'exclude_origin_COVID')
    if z: rows += z
C = pd.DataFrame(rows); save(C, out / 'CURVAS_B.csv')

# Parity against the run (and the published extract), fixed tolerance 1e-10.
REF = RUN / 'ta/curves12/CURVAS.csv'; TAB = ROOT / 'results/tables/LP_CURVAS.csv'
key = ['resultado', 'escala_spei', 'variante', 'h']; num = ['beta_sequia', 'se', 'inferior', 'superior', 'supt_inferior', 'supt_superior', 'supt_crit']
par = []
for ref_path in [REF, TAB]:
    R = pd.read_csv(ref_path, keep_default_na=False)
    R = R[(R.segundo == '') & (R.episodio_excluido == '') & (R.escala_spei.astype(int) == 6)]
    mine = C[C.errores.isin(['HAC13'])].copy()
    mine = mine[mine.variante.isin(['base', 'from2008', 'globals_lag1', 'dynamic']) | ((mine.variante == 'exclude_origin_COVID') & (mine.resultado == BA))]
    R = R.merge(mine[['resultado', 'variante']].drop_duplicates(), on=['resultado', 'variante'])
    M = R.merge(mine, on=key, suffixes=('_ref', ''), validate='1:1')
    assert len(M) == len(R) == len(mine), (len(M), len(R), len(mine))
    assert (M.n_ref.astype(int) == M.n).all() and (M.k_ref.astype(int) == M.k).all()
    for c in num:
        d = float(np.max(np.abs(M[c].to_numpy(float) - M[c + '_ref'].astype(float).to_numpy())))
        par.append(dict(referencia=rel(ref_path), columna=c, filas=len(M), max_abs=d, tolerancia=1e-10, estado='PASS' if d <= 1e-10 else 'FAIL'))
P = pd.DataFrame(par); save(P, out / 'PARIDAD_R5.csv')
ok = bool((P.estado == 'PASS').all())

# Report table: h=4 plus the h where the sup-t band (and the pointwise CI) exclude zero.
rep = []
for (s, var, err), g in C[C.segundo == ''].groupby(['resultado', 'variante', 'errores'], sort=False):
    g = g.sort_values('h'); r4 = g[g.h == 4].iloc[0]
    ex = g[(g.supt_inferior > 0) | (g.supt_superior < 0)].h.tolist(); exp_ = g[(g.inferior > 0) | (g.superior < 0)].h.tolist()
    rep.append(dict(resultado=s, variante=var, errores=err, en_run_original=bool(err == 'HAC13' and (var in ['base', 'from2008', 'globals_lag1', 'dynamic'] or (var == 'exclude_origin_COVID' and s == BA))),
                    n_h4=int(r4.n), beta_h4=r4.beta_sequia, se_h4=r4.se, ic_inf_h4=r4.inferior, ic_sup_h4=r4.superior,
                    supt_inf_h4=r4.supt_inferior, supt_sup_h4=r4.supt_superior, supt_crit=r4.supt_crit,
                    h_supt_excluye_cero=' '.join(map(str, ex)) or 'ninguno', h_ic95_excluye_cero=' '.join(map(str, exp_)) or 'ninguno'))
T = pd.DataFrame(rep); save(T, out / 'TABLA_R5_h4.csv')
fl = T[(T.resultado == FYV) & (T.variante == 'lagaug_shock') & (T.errores == 'EHW')].iloc[0]
regla = 'ACTIVADA: lagaug_shock EHW no excluye cero en h4 -> seccion LP se rebaja a evidencia sugestiva' if not (fl.supt_inf_h4 > 0 or fl.supt_sup_h4 < 0) else 'NO activada: lagaug_shock EHW excluye cero en h4'
dump(dict(paridad='PASS' if ok else 'FAIL', regla_lectura_R5=regla, filas=len(C),
          nota_EHW='bw=0 en fit/hac_scores: HC1 por horizonte; la banda sup-t usa la covarianza contemporanea entre horizontes (sin terminos de rezago)',
          unidad='100log cambio de precio acumulado t-1..t+h por +1 sequia estandarizada'), out / 'RESUMEN.json')
seal(out, [PANEL, REF, TAB], start)
print('R5', 'PARITY', 'PASS' if ok else 'FAIL', regla, flush=True)
print(P.to_string(), flush=True)
