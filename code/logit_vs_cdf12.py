#!/usr/bin/env python3
"""v1.1.0: direct tail-risk logit against the tail probability implied by the three quantiles.

Usage:  python3 code/logit_vs_cdf12.py <outdir>     (reads P12_OLD = r/ of the run, P12_PHASE = cascade/)
        python3 code/logit_vs_cdf12.py --selftest  (synthetic cases with results known by hand)

Pure post-processing of outputs that run_all.sh already produces; nothing of v1.0.0 is re-estimated.
Frozen specification: the author's notes (notas_p12/v11_spec.md, sections 1-9 plus the changes of the design
review, which prevail), kept outside this repository; the order specification -> scores is documented there, not
time-stamped here. The reading rules are stated in this script (reading rules block of main()) and in
DECISIONES. Event: headline y/y inflation at t+h above the target in force at the origin plus 2 pp
(umbral_origen_pp). Horizons 1, 3, 6, 12; windows expansiva (principal) and ultimos120.

Writes to <outdir>: V11_MUESTRA, V11_METRICAS, V11_ENVOLVENTE, V11_CONTRASTES, V11_CONFIABILIDAD,
V11_EPISODIO, V11_RECALIBRACION, V11_LAMBDA, V11_PARIDAD (.csv), V11_RESUMEN.json and MANIFEST.csv.
Outputs are deterministic (no times; floats written with Python repr). Reading verdicts are computed
here. Any parity or sample-contract failure exits with status 1. Paired HAC errors use a port of hac12
(code/modelos.R), checked against R itself on every contrast series (Rscript must be on PATH).
"""
import os
for _k in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
import csv, hashlib, io, json, math, subprocess, sys, tempfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t as student

ROOT = Path(__file__).resolve().parents[1]
H = [1, 3, 6, 12]
WINDOWS = ['expansiva', 'ultimos120']
MODELS = ['base', 'enso', 'enso_clima']
LAMBDAS = [0.1, 1.0, 10.0]
FACTORS = [0, 1, 2]
CLIPS = {'001': (0.01, 0.99), '0001': (0.001, 0.999)}   # principal, sensitivity
TOL_CDF, TOL_BRIER, TOL_COTAS, TOL_HAC = 1e-12, 1e-12, 1e-10, 1e-10
QUANT = {'cal60': ['q10', 'q50', 'q90'], 'sin_cal': ['q10_sin_cal', 'q50_sin_cal', 'q90_sin_cal']}

DECISIONES = [
    'rachas: meses calendario consecutivos (t y t+1) con evento=1 dentro de la muestra, como paper/make_numbers.py (Ev*Runs); el episodio principal y los bloques se definen con esa misma regla',
    'anticipacion: los 12 origenes de la muestra (por orden, no por calendario) inmediatamente anteriores al primero del episodio; menos si no existen',
    'etiqueta anidado/descriptivo: logit enso/enso_clima vs base, frecuencia vs logit base y CDF enso_clima vs CDF base, en ambas ventanas (lectura conservadora: los modelos estan anidados en las dos); CDF vs logit queda nominal',
    'inferencia del log score solo con el recorte principal [0.01, 0.99]; el recorte [0.001, 0.999] solo en V11_METRICAS',
    'regla de clima en la familia CDF: mejora solo si se cumple (Brier y log score menores en los cuatro horizontes) en las tres completaciones 0/1/2; se informa tambien por factor',
    'regla de frecuencia: mayoria = al menos 3 de 4 horizontes; con 2 de 4 se dice que el logit base no mejora a la frecuencia en la mayoria',
    'regla de episodio aplicada a cada diferencia pareada de V11_CONTRASTES (Brier y log score), no a la fila de envolvente CDF enso_clima - base, que no es una serie pareada unica',
    'diseno (b) de recalibracion: exclusion por modelo de los origenes de la muestra comun sin intercepto_ridge1; la regla de robustez compara heredado, (a) y (b) en los mismos origenes, los de (b) (muestra=interseccion_b, cambio 3 de la spec: origenes identicos); heredado y (a) tambien se informan sobre la muestra comun completa (muestra=comun), fuera de la regla. Correccion de implementacion tras la pasada adversarial: el borrador comparaba (b) en su submuestra con los otros dos en la muestra completa',
    'sensibilidad a lambda: Brier y log score de los nueve logits (3 modelos x 3 lambda) sobre su propia interseccion por h y ventana; no se aplica la regla de envolvente por lambda (seria una comparacion nueva)',
    'confiabilidad: se tabulan todos los h y ambas ventanas, con columna principal = (h en {1,12} y expansiva)',
    'paridad con CONTRASTES_COLAS_ALTERNATIVAS: solo diferenciales medios, muestra toda, h en {1,3,6,12} y modelos base/enso/enso_clima (los cargados aqui)',
    'posicion relativa (B_logit - B_inf)/(B_sup - B_inf) solo cuando el veredicto es indeterminado; k de 3 se informa siempre',
    'veredicto de envolvente con desigualdades estrictas; un empate con una cota es indeterminado',
    'frecuencia_60 y frecuencia_120 (solo expansiva) como referencia sobre los origenes de la muestra comun donde existen, sin inferencia',
    'persistencia: solo Brier, sin log score ni inferencia',
]


# ---------------------------------------------------------------------------------------------------
# Copied literally from code/cotas_cuantiles.py:27-41 (v1.0.0, tag v1.0.0 = 1d436b4). Do not edit.
def bound(q,z,y):
 # Quantile inclusions F(q-)<=tau<=F(q), not a continuous-density assumption.
 tau=np.array([.1,.5,.9]); lo=np.where(q<=z[:,None],tau,0).max(1)
 hi=np.where(q>z[:,None],tau,1).min(1)
 pl,pu=1-hi,1-lo; event=y>z
 return pl,pu,np.where(event,(1-pu)**2,pl**2),np.where(event,(1-pl)**2,pu**2)
def interp(q,z,factor):
 v=np.c_[q[:,0]-factor*(q[:,1]-q[:,0])/4,q,q[:,2]+factor*(q[:,2]-q[:,1])/4]
 p=np.zeros(len(q))
 for i,w in enumerate([.1,.4,.4,.1]):
  a,b=v[:,i],v[:,i+1]; delta=b-a
  frac=np.divide(b-z,delta,out=np.zeros(len(q)),where=delta!=0)
  p+=w*np.where(delta==0,z<a,np.clip(frac,0,1))
 return p
# ---------------------------------------------------------------------------------------------------


def hac12(y, t, bw, min_n=24):
    """Port of hac12 (code/modelos.R:2-11) for the regression of y on a constant (x = column of ones).

    Same Bartlett kernel, pairs matched by calendar t-l (no compression across missing months),
    v = bread meat bread n/(n-k), t critical values with n-k df, same status strings.
    """
    y = np.asarray(y, float); t = np.asarray(t, int); n = len(y); k = 1
    assert len(t) == n and len(np.unique(t)) == n
    if n < max(min_n, 3 * k):
        return dict(status='muestra_insuficiente', n=n)
    b = float(np.mean(y)); u = y - b
    meat = float(np.dot(u, u)); pos = {int(v): i for i, v in enumerate(t)}
    for l in range(1, bw + 1):
        a = 0.0
        for i in range(n):
            j = pos.get(int(t[i]) - l)
            if j is not None:
                a += u[i] * u[j]
        meat += (1 - l / (bw + 1)) * (a + a)
    v = (1.0 / n) * meat * (1.0 / n) * n / (n - k)
    se = math.sqrt(max(0.0, v)); crit = float(student.ppf(.975, n - k))
    with np.errstate(divide='ignore', invalid='ignore'):
        stat = np.float64(b) / np.float64(se)
    p = float('nan') if np.isnan(stat) else float(2 * student.cdf(-abs(stat), n - k))   # R: pt(-Inf) = 0
    return dict(status='estimado', n=n, b=b, se=se, lower=b - crit * se, upper=b + crit * se, p=p)


def logscore(p, y, clip):
    lo, hi = CLIPS[clip]; p = np.asarray(p, float); y = np.asarray(y, float)
    pc = np.clip(p, lo, hi)
    return -(y * np.log(pc) + (1 - y) * np.log(1 - pc)), int(((p < lo) | (p > hi)).sum())


def runs(t, y):
    """Maximal runs of calendar-consecutive origins with event = 1 (as paper/make_numbers.py)."""
    out = []
    for tt in sorted(int(a) for a, b in zip(t, y) if b == 1):
        if out and tt == out[-1][-1] + 1:
            out[-1].append(tt)
        else:
            out.append([tt])
    return out


def blocks(t, y):
    """racha / anticipacion / resto per origin, from the observed outcome only (spec, change 1)."""
    t = np.asarray(t, int); order = np.argsort(t); ts = t[order]; r = runs(t, y)
    lab = np.array(['resto'] * len(t), dtype=object)
    if not r:
        return lab, None
    main = max(r, key=len)            # max() keeps the first maximal run: ties -> the earliest
    lab[(t >= main[0]) & (t <= main[-1])] = 'racha'
    before = ts[ts < main[0]][-12:]
    lab[np.isin(t, before)] = 'anticipacion'
    return lab, main


def envelope_verdict(b_logit, b_inf, b_sup):
    if b_logit < b_inf:
        return 'domina'
    if b_logit > b_sup:
        return 'queda_dominado'
    return 'indeterminado'


VERDICT_TEXT = {'domina': 'el logit domina a toda probabilidad compatible con los tres cuantiles',
                'queda_dominado': 'el logit queda dominado por toda probabilidad compatible con los tres cuantiles',
                'indeterminado': 'indeterminado con tres cuantiles'}


def fmt(x):
    if x is None:
        return ''
    if isinstance(x, (bool, np.bool_)):
        return 'True' if x else 'False'
    if isinstance(x, (int, np.integer)):
        return str(int(x))
    if isinstance(x, (float, np.floating)):
        x = float(x)
        return '' if not math.isfinite(x) else repr(x)
    return str(x)


def write_csv(path, rows, cols):
    buf = io.StringIO(); w = csv.writer(buf, lineterminator='\n')
    w.writerow(cols)
    for r in rows:
        w.writerow([fmt(r.get(c)) for c in cols])
    path.write_bytes(buf.getvalue().encode())
    return len(rows)


def jclean(x):
    if isinstance(x, dict):
        return {str(k): jclean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [jclean(v) for v in x]
    if isinstance(x, (bool, np.bool_)):
        return bool(x)
    if isinstance(x, (int, np.integer)):
        return int(x)
    if isinstance(x, (float, np.floating)):
        x = float(x)
        return x if math.isfinite(x) else None
    return x


def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


R_HAC = r'''
args<-commandArgs(TRUE);e<-new.env();sys.source(args[1],envir=e)
d<-read.csv(args[2],colClasses=c(id='character'));out<-character(0)
for(id in unique(d$id)){z<-d[d$id==id,];f<-e$hac12(z$y,matrix(1,nrow(z),1,dimnames=list(NULL,'media')),z$t,bw=z$bw[1],min_n=24L)
 out<-c(out,if(f$status=='estimado')sprintf('%s,%s,%.17g,%.17g,%.17g',id,f$status,f$b[1],f$se[1],f$p[1])else sprintf('%s,%s,,,',id,f$status))}
writeLines(c('id,status,b,se,p',out),args[3])
'''


def r_hac(series):
    """hac12 of R on each series {id: (t, y, bw)}; returns {id: dict(status, b, se, p)}."""
    with tempfile.TemporaryDirectory() as d:
        d = Path(d); rows = []
        for sid, (t, y, bw) in series.items():
            rows += [dict(id=sid, t=int(a), y=float(b), bw=int(bw)) for a, b in zip(t, y)]
        write_csv(d / 'in.csv', rows, ['id', 't', 'y', 'bw']); (d / 'hac.R').write_text(R_HAC)
        subprocess.run(['Rscript', str(d / 'hac.R'), str(ROOT / 'code/modelos.R'), str(d / 'in.csv'), str(d / 'out.csv')],
                       check=True, cwd=ROOT, capture_output=True)
        res = pd.read_csv(d / 'out.csv', dtype={'id': str})
    return {r.id: dict(status=r.status, b=r.b, se=r.se, p=r.p) for r in res.itertuples()}


def hac_parity(series):
    """Max abs differences between the Python port and R's hac12; status mismatches counted."""
    rr = r_hac(series); worst = 0.0; bad = 0
    for sid, (t, y, bw) in series.items():
        py = hac12(y, t, bw); r = rr[sid]
        if py['status'] != r['status']:
            bad += 1; continue
        if py['status'] == 'estimado':
            for k in ('b', 'se', 'p'):
                a, c = py[k], r[k]
                if not (math.isfinite(a) or math.isfinite(c)):
                    continue
                if math.isfinite(a) != math.isfinite(c):
                    bad += 1; continue
                worst = max(worst, abs(a - c))
    return worst, bad, len(series)


# ---------------------------------------------------------------------------------------------------
# Pure scoring helpers used both by the run and by the self-test.
def score(p, y):
    """Brier, log score (both clips) and clipping counts of a probability vector."""
    p = np.asarray(p, float); y = np.asarray(y, float); out = dict(n=len(p), brier=float(np.mean((p - y) ** 2)),
                                                                 prob_media=float(np.mean(p)))
    for c in CLIPS:
        ls, k = logscore(p, y, c); out['log_' + c] = float(np.mean(ls)); out['recortados_' + c] = k
    return out


def cdf_block(q, z, ylevel, y):
    """Identified interval and the three piecewise-linear completions for one quantile set."""
    pl, pu, bl, bu = bound(q, z, ylevel)
    assert ((pl >= 0) & (pu <= 1) & (pl <= pu) & (bl <= bu)).all()
    assert np.array_equal((ylevel > z).astype(int), np.asarray(y, int))
    out = dict(p_min=pl, p_max=pu, brier_min=bl, brier_max=bu)
    for f in FACTORS:
        p = interp(q, z, f); b = (p - y) ** 2
        assert ((p >= pl - 1e-12) & (p <= pu + 1e-12)).all() and ((b >= bl - 1e-12) & (b <= bu + 1e-12)).all()
        out['p%d' % f] = p
    return out


def envelope_row(b_logit, b_inf, b_sup, b_cdf):
    v = envelope_verdict(b_logit, b_inf, b_sup)
    pos = (b_logit - b_inf) / (b_sup - b_inf) if (v == 'indeterminado' and b_sup > b_inf) else None
    k = int(sum(b_logit < b for b in b_cdf))
    return dict(brier_logit=b_logit, brier_inf=b_inf, brier_sup=b_sup, posicion_relativa=pos, veredicto=v,
                veredicto_texto=VERDICT_TEXT[v], domina=v == 'domina', queda_dominado=v == 'queda_dominado',
                indeterminado=v == 'indeterminado', k_de_3=k,
                **{'brier_cdf_f%d' % f: b for f, b in zip(FACTORS, b_cdf)})


def episode_rows(t, y, delta):
    """Per-block decomposition of a paired differential; returns rows and the episode verdict."""
    t = np.asarray(t, int); y = np.asarray(y, int); delta = np.asarray(delta, float)
    lab, main = blocks(t, y); total = float(delta.sum()); full = float(delta.mean())
    rows = []
    for b in ['racha', 'anticipacion', 'resto', 'total']:
        m = np.ones(len(t), bool) if b == 'total' else lab == b
        s = float(delta[m].sum()) if m.any() else 0.0
        rows.append(dict(bloque=b, n=int(m.sum()), eventos=int(y[m].sum()), diferencial_medio=float(delta[m].mean()) if m.any() else None,
                         suma=s, participacion=s / total if total != 0 else None))
    rest = lab == 'resto'; without = float(delta[rest].mean()) if rest.any() else None
    if without is None or without == 0 or np.sign(without) != np.sign(full):
        dep = True
    else:
        dep = False
    meta = dict(diferencial_medio_total=full, diferencial_medio_sin_racha_anticipacion=without,
                ranking_depende_del_episodio=dep, eventos_fuera_de_racha_anticipacion=int(y[rest].sum()),
                episodio_inicio=main[0] if main else None, episodio_fin=main[-1] if main else None)
    return rows, meta


def climate_rule(br, lg):
    """br/lg: {h: (clima, base)}. Improves only if lower Brier and lower log score at all four horizons."""
    ok = all(br[h][0] < br[h][1] and lg[h][0] < lg[h][1] for h in H)
    return ok


def frequency_rule(b_logit, b_freq):
    k = sum(b_logit[h] < b_freq[h] for h in H)
    return k, k < 3


# ---------------------------------------------------------------------------------------------------
def selftest():
    fails = []

    def check(name, cond):
        if not cond:
            fails.append(name)
    # bound: the E01 synthetic cases (threshold ties, total collapse).
    q = np.array([[0, 1, 2], [0, 1, 2], [0, 1, 2], [1, 1, 1], [0, 0, 2], [0, 2, 2]], float)
    z = np.array([-1, 1, 3, 1, 0, 2], float); y = np.array([0, 1, 4, 2, 0, 3], float)
    pl, pu, l, u = bound(q, z, y)
    check('bound_p', np.allclose(pl, [.9, .1, 0, 0, .1, 0]) and np.allclose(pu, [1, .5, .1, .1, .5, .1]))
    check('bound_brier', np.allclose(l, [(1 - 1) ** 2, .1 ** 2, (1 - .1) ** 2, (1 - .1) ** 2, .1 ** 2, (1 - .1) ** 2])
          and np.allclose(u, [(1 - .9) ** 2, .5 ** 2, 1, 1, .5 ** 2, 1]))
    # interp by hand, q = (0, 1, 2): z = 1.5 -> 0.3 for every factor; z = 2.1 -> 0, 0.06, 0.08.
    q2 = np.array([[0, 1, 2]] * 2, float); z2 = np.array([1.5, 2.1])
    check('interp_f0', np.allclose(interp(q2, z2, 0), [.3, 0]))
    check('interp_f1', np.allclose(interp(q2, z2, 1), [.3, .06]))
    check('interp_f2', np.allclose(interp(q2, z2, 2), [.3, .08]))
    # sin_cal / ultimos120 path through cdf_block: same quantiles named as uncalibrated, window ultimos120.
    d = pd.DataFrame(dict(ventana='ultimos120', q10_sin_cal=[0., 0.], q50_sin_cal=[1., 1.], q90_sin_cal=[2., 2.],
                          observado=[1.6, 1.0], umbral=[1.5, 1.5]))
    yy = (d.observado > d.umbral).astype(int).to_numpy()
    cb = cdf_block(d[QUANT['sin_cal']].to_numpy(), d.umbral.to_numpy(), d.observado.to_numpy(), yy)
    # z=1.5 lies in (q50, q90]: inclusions give P in [0.1, 0.5]; event in row 1, not in row 2.
    check('sincal_bounds', np.allclose(cb['p_min'], .1) and np.allclose(cb['p_max'], .5)
          and np.allclose(cb['brier_min'], [.5 ** 2, .1 ** 2]) and np.allclose(cb['brier_max'], [.9 ** 2, .5 ** 2]))
    s = score(cb['p1'], yy)
    check('sincal_brier_f1', abs(s['brier'] - ((0.3 - 1) ** 2 + 0.3 ** 2) / 2) < 1e-15)
    # Log score with clipping: p = 0 with y = 1 -> -log(0.01); p = 0 with y = 0 -> -log(0.99); 2 clipped.
    s = score([0., 0., .5], [1, 0, 1])
    check('log001', abs(s['log_001'] - (-math.log(.01) - math.log(.99) - math.log(.5)) / 3) < 1e-14 and s['recortados_001'] == 2)
    check('log0001', abs(s['log_0001'] - (-math.log(.001) - math.log(.999) - math.log(.5)) / 3) < 1e-14 and s['recortados_0001'] == 2)
    # Runs: calendar-consecutive only.
    check('runs_contiguous', len(runs([1, 2, 3, 4, 5], [0, 1, 1, 0, 1])) == 2)
    check('runs_gap', len(runs([1, 2, 4, 5], [1, 1, 1, 1])) == 2)
    # Blocks: 20 origins, events at positions 14-17 (main run) and 3 (isolated); anticipation = 12 before.
    t = np.arange(100, 120); yv = np.zeros(20, int); yv[[3, 14, 15, 16, 17]] = 1
    lab, main = blocks(t, yv)
    check('blocks_main', main == [114, 115, 116, 117])
    check('blocks_labels', list(lab[14:18]) == ['racha'] * 4 and list(lab[2:14]) == ['anticipacion'] * 12
          and list(lab[:2]) == ['resto'] * 2 and list(lab[18:]) == ['resto'] * 2)
    # Tie between runs of equal length: the earliest.
    lab, main = blocks(np.arange(10), [1, 1, 0, 0, 0, 1, 1, 0, 0, 0])
    check('blocks_tie', main == [0, 1])
    # Episode rule: differential negative only inside the run -> sign flips outside -> depends.
    delta = np.where(yv == 1, -1.0, 0.1)
    rows, meta = episode_rows(t, yv, delta)
    tot = rows[3]['suma']
    check('episode_sum', abs(tot - (5 * -1 + 15 * .1)) < 1e-12 and abs(sum(r['suma'] for r in rows[:3]) - tot) < 1e-12)
    check('episode_share', abs(rows[0]['participacion'] - (-4.0) / tot) < 1e-12)
    check('episode_depends', meta['ranking_depende_del_episodio'] is True)
    rows, meta = episode_rows(t, yv, np.full(20, -0.2))
    check('episode_robust', meta['ranking_depende_del_episodio'] is False)
    rows, meta = episode_rows(t, yv, np.where(np.isin(np.arange(20), [0, 1, 18, 19]), 0.0, -1.0))
    check('episode_zero', meta['ranking_depende_del_episodio'] is True)
    # Envelope verdicts and position.
    check('env_domina', envelope_row(.01, .02, .05, [.03, .03, .03])['veredicto'] == 'domina')
    check('env_dominado', envelope_row(.06, .02, .05, [.03, .03, .03])['veredicto'] == 'queda_dominado')
    e = envelope_row(.035, .02, .05, [.03, .04, .036])
    check('env_indet', e['veredicto'] == 'indeterminado' and abs(e['posicion_relativa'] - .5) < 1e-12 and e['k_de_3'] == 2)
    check('env_tie', envelope_row(.02, .02, .05, [.03] * 3)['veredicto'] == 'indeterminado')
    # Climate and frequency rules.
    br = {h: (.1, .2) for h in H}; lg = {h: (.3, .4) for h in H}
    check('clima_si', climate_rule(br, lg))
    lg[6] = (.4, .4)
    check('clima_no', not climate_rule(br, lg))
    check('freq_2de4', frequency_rule({1: .1, 3: .1, 6: .3, 12: .3}, {h: .2 for h in H}) == (2, True))
    check('freq_3de4', frequency_rule({1: .1, 3: .1, 6: .1, 12: .3}, {h: .2 for h in H}) == (3, False))
    # HAC port, closed form: alternating +-1, n = 24, contiguous, bw = 12:
    # meat = 24 + 2 sum_l (1 - l/13)(-1)^l (24 - l); v = meat / n^2 * n/(n-1).
    yv = np.array([(-1) ** i for i in range(24)], float); tt = np.arange(24)
    meat = 24 + 2 * sum((1 - l / 13) * (-1) ** l * (24 - l) for l in range(1, 13))
    f = hac12(yv, tt, 12)
    check('hac_closed_form', f['status'] == 'estimado' and abs(f['se'] - math.sqrt(meat / 24 ** 2 * 24 / 23)) < 1e-14 and f['b'] == 0)
    check('hac_min_n', hac12(yv[:23], tt[:23], 12)['status'] == 'muestra_insuficiente')
    # HAC port against R's hac12 on two synthetic series with calendar gaps (and one short series).
    rng = np.random.default_rng(20261129)
    t1 = np.r_[np.arange(0, 20), np.arange(23, 60)]; t2 = np.r_[np.arange(5, 40), np.arange(41, 52)]
    ser = {'s1': (t1, rng.normal(size=len(t1)) + .3, 13), 's2': (t2, np.cumsum(rng.normal(size=len(t2))) * .01, 12),
           's3': (np.arange(20), rng.normal(size=20), 12)}
    worst, bad, n = hac_parity(ser)
    check('hac_vs_R', worst <= TOL_HAC and bad == 0)
    print(json.dumps(dict(selftest='FAIL' if fails else 'PASS', fallas=fails, hac_vs_R_max_abs=worst)))
    sys.exit(1 if fails else 0)


# ---------------------------------------------------------------------------------------------------
def main(out):
    OLD = Path(os.environ['P12_OLD']).resolve(); PHASE = Path(os.environ['P12_PHASE']).resolve()
    out = Path(out); out.mkdir(parents=True, exist_ok=False)
    parity = []; contract_fail = []

    def par(name, value, tol, detail='', le=True):
        ok = (value <= tol) if le else (value == tol)
        parity.append(dict(chequeo=name, valor=value, tolerancia=tol, resultado='PASS' if ok else 'FAIL', detalle=detail))
        return ok

    rr = OLD / 'resultados'
    panel = pd.read_csv(rr / 'panel_mensual.csv', usecols=['t', 'umbral_origen_pp'])
    par('claves_unicas_panel_t', int(panel.t.duplicated().sum()), 0, 'panel_mensual.csv')
    zmap = panel.set_index('t').umbral_origen_pp
    L = pd.read_csv(rr / 'pronosticos_colas.csv', usecols=lambda c: c != 'coeficientes')
    I = pd.read_csv(rr / 'intentos_colas.csv')
    MC = pd.read_csv(rr / 'metricas_colas.csv')
    Q = pd.read_csv(PHASE / 'calibration12/CUANTILES_RECALIBRADOS.csv')
    RC = pd.read_csv(PHASE / 'calibration12/PROBABILIDADES_RECALIBRADAS.csv')
    IC = pd.read_csv(PHASE / 'calibration12/INTENTOS_CALIBRACION_COLAS.csv')
    PA = pd.read_csv(PHASE / 'colas_estabilidad/PROBABILIDADES_ALTERNATIVAS.csv')
    CA = pd.read_csv(PHASE / 'colas_estabilidad/CONTRASTES_COLAS_ALTERNATIVAS.csv')
    CM = pd.read_csv(PHASE / 'E01/COTAS_POR_MES.csv')
    EM = pd.read_csv(PHASE / 'E01/METRICAS.csv')

    # --- (7a) unique keys in every source --------------------------------------------------------
    for name, df, key in [('pronosticos_colas', L, ['resultado', 'h', 'ventana', 't', 'modelo', 'lambda']),
                          ('intentos_colas', I, ['resultado', 'h', 'ventana', 't', 'modelo', 'lambda']),
                          ('CUANTILES_RECALIBRADOS', Q, ['resultado', 'h', 'ventana', 't', 'modelo', 'metodo']),
                          ('PROBABILIDADES_RECALIBRADAS', RC, ['h', 'ventana', 't', 'modelo', 'metodo']),
                          ('INTENTOS_CALIBRACION_COLAS', IC, ['h', 'ventana', 't', 'modelo', 'metodo']),
                          ('PROBABILIDADES_ALTERNATIVAS', PA, ['h', 't', 'modelo', 'tail_factor']),
                          ('E01_COTAS_POR_MES', CM, ['dominio', 'ponderacion', 'h', 'ventana', 'tipo', 'modelo', 't'])]:
        if not par('claves_unicas_' + name, int(df.duplicated(key).sum()), 0, '+'.join(key)):
            contract_fail.append(name)
    assert set(L.resultado) == {'headline'}

    # --- (8) parity: logit Brier on the v1.0.0 sample vs metricas_colas --------------------------
    Lo = L[np.isfinite(L.observado)].copy(); Lo['b'] = (Lo.probabilidad - Lo.observado) ** 2
    g = Lo.groupby(['h', 'ventana', 'modelo', 'lambda']).agg(n=('b', 'size'), brier=('b', 'mean')).reset_index()
    m = MC.merge(g, on=['h', 'ventana', 'modelo', 'lambda'], suffixes=('', '_v11'), how='outer', indicator=True)
    par('brier_logit_vs_metricas_colas', float((m.brier - m.brier_v11).abs().max()), TOL_BRIER, f'{len(m)} celdas')
    par('n_logit_vs_metricas_colas', int(((m._merge != 'both') | (m.n != m.n_v11)).sum()), 0, 'celdas con n distinto o sin pareja')
    par('brier_columna_vs_recalculado', float((Lo.brier - Lo.b).abs().max()), TOL_BRIER, f'{len(Lo)} pronosticos')

    # --- sources restricted to the addendum ------------------------------------------------------
    L = L[L.h.isin(H)].copy()
    viol = int((L.fin_resultado != L.t + L.h).sum())
    if not par('fin_resultado_t_mas_h_logit', viol, 0): contract_fail.append('fin_logit')
    if not par('umbral_logit_sin_panel', int(L.t.map(zmap).isna().sum()), 0, 'origenes sin umbral_origen_pp'): contract_fail.append('umbral_logit_nan')
    du = float((L.umbral - L.t.map(zmap)).abs().max())
    if not par('umbral_logit_vs_panel', du, 0.0, 'umbral de pronosticos_colas vs umbral_origen_pp'): contract_fail.append('umbral_logit')
    Lo = L[np.isfinite(L.observado)]
    ev = Lo.groupby(['h', 'ventana', 't']).observado.nunique()
    if not par('evento_unico_entre_modelos_logit', int((ev > 1).sum()), 0): contract_fail.append('evento_logit')
    evmap = Lo.groupby(['h', 't']).observado.first()   # event identical across windows (same outcome, threshold)
    if not par('evento_igual_entre_ventanas', int((Lo.groupby(['h', 't']).observado.nunique() > 1).sum()), 0): contract_fail.append('evento_ventanas')

    Qh = Q[(Q.resultado == 'headline') & (Q.metodo == 'cal60') & Q.modelo.isin(MODELS + ['climatologia'])].copy()
    Qh['umbral'] = Qh.t.map(zmap)
    viol = int((Qh.fin_resultado != Qh.t + Qh.h).sum())
    if not par('fin_resultado_t_mas_h_cuantiles', viol, 0): contract_fail.append('fin_q')
    for c in ('cal60', 'sin_cal'):
        if not par('cuantiles_monotonos_' + c, int((np.diff(Qh[QUANT[c]].to_numpy(), axis=1) < 0).any(1).sum()), 0):
            contract_fail.append('monotonia_' + c)
    Qe = Qh[Qh.h.isin(H) & Qh.modelo.isin(MODELS) & Qh.observado.notna() & Qh.umbral.notna()].copy()
    Qe['evento'] = (Qe.observado > Qe.umbral).astype(int)
    k = pd.MultiIndex.from_frame(Qe[['h', 't']]); ref = evmap.reindex(k).to_numpy()
    mism = int((np.isfinite(ref) & (ref != Qe.evento.to_numpy())).sum())
    if not par('evento_logit_vs_cuantiles', mism, 0, f'{int(np.isfinite(ref).sum())} pares'): contract_fail.append('evento_q')

    R = RC[(RC.metodo == 'intercepto_ridge1') & RC.modelo.isin(MODELS) & RC.h.isin(H)].copy()
    if not par('fin_resultado_t_mas_h_recalibradas', int((R.fin_resultado != R.t + R.h).sum()), 0): contract_fail.append('fin_r')
    if not par('umbral_recalibradas_sin_panel', int(R.t.map(zmap).isna().sum()), 0): contract_fail.append('umbral_r_nan')
    if not par('umbral_recalibradas_vs_panel', float((R.umbral - R.t.map(zmap)).abs().max()), 0.0): contract_fail.append('umbral_r')
    Ro = R[R.observado.notna()]
    ref = evmap.reindex(pd.MultiIndex.from_frame(Ro[['h', 't']])).to_numpy()
    mism = int((np.isfinite(ref) & (ref != Ro.observado.to_numpy())).sum())
    if not par('evento_logit_vs_recalibradas', mism, 0, f'{int(np.isfinite(ref).sum())} pares'): contract_fail.append('evento_r')
    # logit read from pronosticos_colas must be the same number recalibration started from
    Lr = L[(L['lambda'] == 1) & L.modelo.isin(MODELS)][['h', 'ventana', 't', 'modelo', 'probabilidad']].rename(columns={'probabilidad': 'p_logit'})
    mr = R.merge(Lr, on=['h', 'ventana', 't', 'modelo'], how='left')
    par('recalibradas_sin_logit', int(mr.p_logit.isna().sum()), 0, 'filas intercepto_ridge1 sin logit lambda 1')
    par('recalibradas_original_vs_logit', float((mr.original - mr.p_logit).abs().max()), TOL_BRIER,
        'columna original de PROBABILIDADES_RECALIBRADAS vs probabilidad de pronosticos_colas')

    PAo = PA[PA.observado.notna() & PA.h.isin(H)]
    ref = evmap.reindex(pd.MultiIndex.from_frame(PAo[['h', 't']])).to_numpy()
    mism = int((np.isfinite(ref) & (ref != PAo.observado.to_numpy())).sum())
    if not par('evento_logit_vs_probabilidades_alternativas', mism, 0): contract_fail.append('evento_pa')

    # --- (8) parity: CDF probabilities recomputed vs PROBABILIDADES_ALTERNATIVAS (all h, all CDF rows)
    P = PA[PA.modelo.str.startswith('CDF_')].copy(); P['modelo_q'] = P.modelo.str.replace('CDF_', '', regex=False)
    j = P.merge(Qh[Qh.ventana == 'expansiva'][['h', 't', 'modelo', 'umbral'] + QUANT['cal60']], left_on=['h', 't', 'modelo_q'], right_on=['h', 't', 'modelo'],
                how='left', suffixes=('', '_q'), validate='m:1')
    worst = 0.0
    for f in FACTORS:
        s = j[j.tail_factor == f]
        p = interp(s[QUANT['cal60']].to_numpy(), s.umbral_q.to_numpy(), f)
        worst = max(worst, float(np.max(np.abs(p - s.probabilidad.to_numpy()))))
    par('cdf_recalculada_vs_probabilidades_alternativas', worst, TOL_CDF, f'{len(j)} probabilidades, h 1-12, 4 modelos, factores 0/1/2')
    par('cdf_sin_pareja_en_cuantiles', int(j.q10.isna().sum()), 0)

    # --- (8) parity: bounds vs E01 (per origin and means) -----------------------------------------
    E = Qh[(Qh.ventana == 'expansiva') & Qh.observado.notna() & Qh.umbral.notna()].copy()
    pl, pu, bl, bu = bound(E[QUANT['cal60']].to_numpy(), E.umbral.to_numpy(), E.observado.to_numpy())
    E['p_min'], E['p_max'], E['brier_min'], E['brier_max'] = pl, pu, bl, bu
    E['evento'] = (E.observado > E.umbral).astype(float)
    for f in FACTORS:
        E['brier_cola%d' % f] = (interp(E[QUANT['cal60']].to_numpy(), E.umbral.to_numpy(), f) - E.evento) ** 2
    vals = ['evento', 'p_min', 'p_max', 'brier_min', 'brier_max', 'brier_cola0', 'brier_cola1', 'brier_cola2']
    c = CM[(CM.dominio == 'todos') & (CM.ponderacion == 'igual') & (CM.ventana == 'expansiva') & (CM.tipo == 'cal60')]
    j = c.merge(E, on=['h', 't', 'modelo'], how='outer', suffixes=('_e01', ''), indicator=True)
    par('cotas_por_origen_sin_pareja_E01', int((j._merge != 'both').sum()), 0, f'{len(j)} origenes x modelo')
    jj = j[j._merge == 'both']
    par('cotas_por_origen_vs_E01_COTAS_POR_MES', float(max((jj[v] - jj[v + '_e01']).abs().max() for v in vals)), TOL_COTAS, f'{len(jj)} filas')
    gm = E.groupby(['h', 'modelo']).agg(n=('t', 'size'), **{v: (v, 'mean') for v in vals}).reset_index()
    em = EM[(EM.dominio == 'todos') & (EM.ponderacion == 'igual') & (EM.ventana == 'expansiva') & (EM.tipo == 'cal60')]
    j = em.merge(gm, on=['h', 'modelo'], how='outer', suffixes=('_e01', ''), indicator=True)
    par('cotas_medias_sin_pareja_E01', int(((j._merge != 'both') | (j.n != j.n_e01)).sum()), 0, f'{len(j)} celdas h x modelo')
    jj = j[j._merge == 'both']
    par('cotas_medias_vs_E01_METRICAS', float(max((jj[v] - jj[v + '_e01']).abs().max() for v in vals)), TOL_COTAS, f'{len(jj)} celdas, todos los h')

    # --- (8) parity: means of CONTRASTES_COLAS_ALTERNATIVAS (means only, change 7) ----------------
    lb = L[(L.modelo == 'base') & (L['lambda'] == 1) & (L.ventana == 'expansiva') & np.isfinite(L.observado)][['h', 't', 'probabilidad', 'observado']]
    worst = 0.0; ncell = 0
    for (h, mo, f), s in CA[(CA.muestra == 'toda') & CA.h.isin(H) & CA.modelo.isin(['CDF_' + x for x in MODELS])].groupby(['h', 'modelo', 'tail_factor']):
        q = Qh[(Qh.h == h) & (Qh.modelo == mo[4:]) & (Qh.ventana == 'expansiva') & Qh.umbral.notna()]
        x = q.merge(lb, on=['h', 't'], suffixes=('', '_l'))
        x = x[np.isfinite(x.observado_l)]
        p = interp(x[QUANT['cal60']].to_numpy(), x.umbral.to_numpy(), int(f))
        d = (p - x.observado_l) ** 2 - (x.probabilidad - x.observado_l) ** 2
        assert len(d) == int(s.n.iloc[0])
        worst = max(worst, abs(float(d.mean()) - float(s.delta.iloc[0]))); ncell += 1
    par('contrastes_medias_vs_CONTRASTES_COLAS_ALTERNATIVAS', worst, TOL_BRIER, f'{ncell} celdas (muestra toda; solo medias)')

    # --- assemble per (h, window) ------------------------------------------------------------------
    muestra = []; metricas = []; envolvente = []; contrastes = []; confiab = []; episodio = []; recal = []; lam = []
    hac_series = {}; hac_rows = []
    S = {}   # summary store
    PAf = PA[PA.modelo.isin(['frecuencia_60', 'frecuencia_120'])]
    for h in H:
        for w in WINDOWS:
            lw = L[(L.h == h) & (L.ventana == w)]
            low = lw[np.isfinite(lw.observado)]
            comp_t = {}
            for mo in MODELS:
                comp_t['logit_' + mo] = set(low[(low.modelo == mo) & (low['lambda'] == 1)].t)
            comp_t['frecuencia'] = set(low[low.modelo == 'frecuencia'].t)
            comp_t['persistencia'] = set(low[low.modelo == 'persistencia'].t)
            qw = Qe[(Qe.h == h) & (Qe.ventana == w)]
            for mo in MODELS:
                comp_t['cuantiles_cal60_' + mo] = set(qw[qw.modelo == mo].t)
            U = set().union(*comp_t.values()); T = sorted(set.intersection(*comp_t.values()))
            for cname, ts in comp_t.items():
                muestra.append(dict(tipo='excluidos_por_competidor', h=h, ventana=w, objeto=cname, n=len(ts), n_faltantes=len(U - ts),
                                    detalle='n = origenes con resultado; faltantes respecto de la union de competidores'))
            # logit attempts by state (all origins) and missing logits inside the quantile universe
            iw = I[(I.h == h) & (I.ventana == w)]
            for (mo, la, st), s in iw.groupby(['modelo', 'lambda', 'estado']):
                muestra.append(dict(tipo='intentos_logit', h=h, ventana=w, objeto=mo, **{'lambda': la}, estado=st, n=len(s),
                                    detalle='intentos_colas.csv, todos los origenes'))
            Uq = set.intersection(*[comp_t['cuantiles_cal60_' + mo] for mo in MODELS])
            ist = iw.set_index(['modelo', 'lambda', 't']).estado
            for mo in MODELS + ['frecuencia', 'persistencia']:
                for la in (LAMBDAS if mo in MODELS else [0.0]):
                    have = set(low[(low.modelo == mo) & (low['lambda'] == la)].t)
                    miss = sorted(Uq - have)
                    cnt = {}
                    for tt in miss:
                        key = (mo, la, tt); st = ist.get(key, 'sin_intento')
                        cnt[st] = cnt.get(st, 0) + 1
                    for st in sorted(cnt):
                        muestra.append(dict(tipo='faltantes_logit_en_universo_cuantiles', h=h, ventana=w, objeto=mo, **{'lambda': la},
                                            estado=st, n=cnt[st], detalle='origenes con los tres cuantiles cal60 y resultado, sin pronostico de cola'))
            # common sample frame
            Tn = np.array(T, int)
            y = evmap.reindex(pd.MultiIndex.from_arrays([np.full(len(Tn), h), Tn])).to_numpy().astype(int)
            rr_ = runs(Tn, y)
            gaps = int((np.diff(Tn) != 1).sum()) if len(Tn) > 1 else 0
            muestra.append(dict(tipo='muestra_comun', h=h, ventana=w, objeto='todos_los_competidores', n=len(Tn), eventos=int(y.sum()),
                                rachas=len(rr_), t_min=int(Tn.min()) if len(Tn) else None, t_max=int(Tn.max()) if len(Tn) else None,
                                huecos=gaps, detalle='logit base/enso/enso_clima lambda 1, frecuencia, persistencia, cuantiles cal60 de los tres modelos'))
            ev = dict(eventos=int(y.sum()), rachas=len(rr_))
            Pr = {}
            for mo in MODELS:
                Pr['logit_' + mo] = lw[(lw.modelo == mo) & (lw['lambda'] == 1)].set_index('t').probabilidad.reindex(Tn).to_numpy()
            for mo in ['frecuencia', 'persistencia']:
                Pr[mo] = lw[lw.modelo == mo].set_index('t').probabilidad.reindex(Tn).to_numpy()
            env = {}
            for mo in MODELS:
                qm = qw[qw.modelo == mo].set_index('t').reindex(Tn)
                assert np.array_equal(qm.evento.to_numpy(), y)
                for c in ('cal60', 'sin_cal'):
                    cb = cdf_block(qm[QUANT[c]].to_numpy(), qm.umbral.to_numpy(), qm.observado.to_numpy(), y)
                    env[(c, mo)] = cb
                    for f in FACTORS:
                        Pr['cdf_%s_%s_f%d' % (c, mo, f)] = cb['p%d' % f]
            for k_, v in Pr.items():
                assert np.isfinite(v).all(), k_
            # metrics
            def met(fam, comp, mo, la, metodo, f, p, yv=y, tv=Tn, muestra_='comun', log=True):
                sc = score(p, yv); r_ = runs(tv, yv)
                row = dict(h=h, ventana=w, muestra=muestra_, familia=fam, competidor=comp, modelo=mo, **{'lambda': la}, metodo=metodo,
                           factor=f, eventos=int(np.sum(yv)), rachas=len(r_), **sc)
                if not log:
                    for c in CLIPS:
                        row['log_' + c] = None; row['recortados_' + c] = None
                metricas.append(row); return sc
            SC = {}
            for mo in MODELS:
                SC['logit_' + mo] = met('logit', 'logit_' + mo, mo, 1.0, 'crudo', None, Pr['logit_' + mo])
            SC['frecuencia'] = met('frecuencia', 'frecuencia', 'frecuencia', 0.0, 'crudo', None, Pr['frecuencia'])
            SC['persistencia'] = met('persistencia', 'persistencia', 'persistencia', 0.0, 'crudo', None, Pr['persistencia'], log=False)
            for c in ('cal60', 'sin_cal'):
                for mo in MODELS:
                    for f in FACTORS:
                        k_ = 'cdf_%s_%s_f%d' % (c, mo, f); SC[k_] = met('cdf_cuantiles', k_, mo, None, c, f, Pr[k_])
            if w == 'expansiva':
                for fm in ['frecuencia_60', 'frecuencia_120']:
                    s = PAf[(PAf.h == h) & (PAf.modelo == fm)].set_index('t').probabilidad.reindex(Tn).to_numpy()
                    ok = np.isfinite(s)
                    met('referencia', fm, fm, None, 'crudo', None, s[ok], yv=y[ok], tv=Tn[ok], muestra_='comun_donde_existe')
            # envelope: same model, cal60 (inherited) and sin_cal
            for c in ('cal60', 'sin_cal'):
                for mo in MODELS:
                    cb = env[(c, mo)]
                    er = envelope_row(SC['logit_' + mo]['brier'], float(cb['brier_min'].mean()), float(cb['brier_max'].mean()),
                                      [SC['cdf_%s_%s_f%d' % (c, mo, f)]['brier'] for f in FACTORS])
                    envolvente.append(dict(h=h, ventana=w, cuantiles=c, modelo=mo, n=len(Tn), **ev, p_min_media=float(cb['p_min'].mean()),
                                           p_max_media=float(cb['p_max'].mean()), **er))
                    S.setdefault('env', {})[(h, w, c, mo)] = er
            # paired contrasts
            CT = [('frecuencia', 'logit_base', 'anidado/descriptivo'), ('logit_enso', 'logit_base', 'anidado/descriptivo'),
                  ('logit_enso_clima', 'logit_base', 'anidado/descriptivo')]
            CT += [('cdf_cal60_base_f%d' % f, 'logit_base', 'nominal') for f in FACTORS]
            CT += [('cdf_cal60_enso_clima_f1', 'logit_base', 'nominal')]
            CT += [('cdf_cal60_enso_clima_f%d' % f, 'cdf_cal60_base_f%d' % f, 'anidado/descriptivo') for f in FACTORS]
            bw = max(12, h + 1)
            for loss in ['brier', 'log_001']:
                for comp, refc, lab in CT:
                    if loss == 'brier':
                        d = (Pr[comp] - y) ** 2 - (Pr[refc] - y) ** 2
                    else:
                        d = logscore(Pr[comp], y, '001')[0] - logscore(Pr[refc], y, '001')[0]
                    sid = f'{h}|{w}|{loss}|{comp}|{refc}'; hac_series[sid] = (Tn, d, bw)
                    f_ = hac12(d, Tn, bw)
                    row = dict(h=h, ventana=w, perdida=loss, competidor=comp, referencia=refc, etiqueta=lab, n=len(Tn), **ev, bw=bw,
                               delta=float(d.mean()), se=f_.get('se'), lower=f_.get('lower'), upper=f_.get('upper'), p=f_.get('p'),
                               estado=f_['status'])
                    contrastes.append(row)
                    erows, meta = episode_rows(Tn, y, d)
                    for e in erows:
                        episodio.append(dict(h=h, ventana=w, perdida=loss, competidor=comp, referencia=refc, **e, **meta,
                                             principal=(h == 12 and w == 'expansiva'),
                                             nota='fuera de racha+anticipacion no hay eventos: el diferencial mide solo falsas alarmas'
                                             if meta['eventos_fuera_de_racha_anticipacion'] == 0 else ''))
                    S.setdefault('ep', {})[(h, w, loss, comp, refc)] = meta
            # identified envelope of CDF enso_clima - CDF base (as E01 COMPARACIONES)
            a_, b_ = env[('cal60', 'enso_clima')], env[('cal60', 'base')]
            dmin = float((a_['brier_min'] - b_['brier_max']).mean()); dmax = float((a_['brier_max'] - b_['brier_min']).mean())
            contrastes.append(dict(h=h, ventana=w, perdida='brier', competidor='envolvente_cal60_enso_clima', referencia='envolvente_cal60_base',
                                   etiqueta='anidado/descriptivo', n=len(Tn), **ev, bw=None, delta=None, delta_inf=dmin, delta_sup=dmax,
                                   estado='cotas_identificadas_no_IC',
                                   signo_identificado='mejora' if dmax < 0 else 'deterioro' if dmin > 0 else 'no_identificado'))
            # reliability
            for comp in ['logit_base', 'logit_enso_clima', 'frecuencia', 'cdf_cal60_base_f1']:
                p = Pr[comp]; bins = np.minimum(4, np.floor(p * 5)).astype(int)
                for b in range(5):
                    m_ = bins == b
                    confiab.append(dict(h=h, ventana=w, competidor=comp, tramo=b, desde=b / 5, hasta=(b + 1) / 5, n=int(m_.sum()),
                                        prob_media=float(p[m_].mean()) if m_.any() else None,
                                        frecuencia_observada=float(y[m_].mean()) if m_.any() else None,
                                        principal=(h in (1, 12) and w == 'expansiva')))
            # recalibration 2x2
            for mo in MODELS:
                rw = R[(R.h == h) & (R.ventana == w) & (R.modelo == mo)].set_index('t').probabilidad.reindex(Tn).to_numpy()
                ok = np.isfinite(rw)
                icw = IC[(IC.h == h) & (IC.ventana == w) & (IC.modelo == mo) & (IC.metodo == 'intercepto_ridge1')].set_index('t').estado
                cnt = {}
                for tt in Tn[~ok]:
                    st = icw.get(tt, 'sin_fila_calibracion_menos36_o_umbral_distinto'); cnt[st] = cnt.get(st, 0) + 1
                for st in sorted(cnt):
                    muestra.append(dict(tipo='excluidos_recalibracion_b', h=h, ventana=w, objeto='intercepto_ridge1_' + mo, estado=st, n=cnt[st],
                                        detalle='origenes de la muestra comun sin logit recalibrado; excluidos de los tres disenos en la regla de robustez (muestra interseccion_b), no de la muestra comun'))
                # Spec change 3: the three designs are compared on IDENTICAL origins. The robustness rule is
                # applied on the origins of design (b) (muestra = interseccion_b); the inherited design and (a)
                # are also reported on the full common sample (muestra = comun) for continuity with E01 and
                # V11_ENVOLVENTE, but those rows do not enter the rule (correction after the adversarial pass:
                # v1.1.0 drafts compared (b) on its subsample with the other two on the full sample).
                allm = np.ones(len(Tn), bool)
                designs = [('heredado_logit_crudo_vs_cdf_cal60', SC['logit_' + mo]['brier'], 'cal60', allm, 'comun'),
                           ('a_logit_crudo_vs_cdf_sin_cal', SC['logit_' + mo]['brier'], 'sin_cal', allm, 'comun'),
                           ('heredado_logit_crudo_vs_cdf_cal60', SC['logit_' + mo]['brier'], 'cal60', ok, 'interseccion_b'),
                           ('a_logit_crudo_vs_cdf_sin_cal', SC['logit_' + mo]['brier'], 'sin_cal', ok, 'interseccion_b'),
                           ('b_logit_recalibrado_vs_cdf_cal60', None, 'cal60', ok, 'interseccion_b')]
                vv = {}
                for dname, bl_, c, msk, mu in designs:
                    cb = env[(c, mo)]; yy = y[msk]
                    if not msk.any():
                        recal.append(dict(h=h, ventana=w, modelo=mo, diseno=dname, muestra=mu, n=0, n_excluidos=int((~msk).sum()),
                                          veredicto='sin_origenes'))
                        if mu == 'interseccion_b':
                            vv[dname] = 'sin_origenes'
                        continue
                    plog = Pr['logit_' + mo][msk] if bl_ is not None else rw[msk]
                    bl_ = score(plog, yy)
                    cdfb = [score(cb['p%d' % f][msk], yy) for f in FACTORS]
                    er = envelope_row(bl_['brier'], float(cb['brier_min'][msk].mean()), float(cb['brier_max'][msk].mean()), [x['brier'] for x in cdfb])
                    rr2 = runs(Tn[msk], yy)
                    recal.append(dict(h=h, ventana=w, modelo=mo, diseno=dname, muestra=mu, cuantiles=c,
                                      logit='intercepto_ridge1' if dname.startswith('b_') else 'crudo', n=int(msk.sum()),
                                      n_excluidos=int((~msk).sum()), eventos=int(yy.sum()), rachas=len(rr2), **er,
                                      log_001_logit=bl_['log_001'], **{'log_001_cdf_f%d' % f: cdfb[f]['log_001'] for f in FACTORS}))
                    if mu == 'interseccion_b':
                        vv[dname] = er['veredicto']
                robust = len(set(vv.values())) == 1 and 'sin_origenes' not in vv.values()
                for r_ in recal[-5:]:
                    r_['robusto_a_recalibracion'] = robust
                S.setdefault('rec', {})[(h, w, mo)] = dict(robusto=robust, veredictos=vv)
            # lambda sensitivity on its own intersection
            sets = [set(low[(low.modelo == mo) & (low['lambda'] == la)].t) for mo in MODELS for la in LAMBDAS]
            TL = np.array(sorted(set.intersection(*sets)), int)
            yl = evmap.reindex(pd.MultiIndex.from_arrays([np.full(len(TL), h), TL])).to_numpy().astype(int)
            rl = runs(TL, yl)
            for mo in MODELS:
                for la in LAMBDAS:
                    p = lw[(lw.modelo == mo) & (lw['lambda'] == la)].set_index('t').probabilidad.reindex(TL).to_numpy()
                    lam.append(dict(h=h, ventana=w, modelo=mo, **{'lambda': la}, eventos=int(yl.sum()), rachas=len(rl), **score(p, yl),
                                    principal=(la == 1.0)))
            S.setdefault('sc', {})[(h, w)] = dict(SC=SC, n=len(Tn), **ev)

    # --- (8) HAC port vs R on every contrast series -----------------------------------------------
    worst, bad, nser = hac_parity(hac_series)
    par('hac12_port_vs_R_b_se_p', worst, TOL_HAC, f'{nser} series (todas las de V11_CONTRASTES); estados distintos: {bad}')
    par('hac12_port_vs_R_estados_distintos', bad, 0, le=True)

    # --- reading rules -----------------------------------------------------------------------------
    rules = {'logit_vs_envolvente': {}, 'clima_en_logit': {}, 'clima_en_cdf': {}, 'frecuencia': {}, 'episodio': {},
             'robustez_recalibracion': {}}
    for w in WINDOWS:
        rules['logit_vs_envolvente'][w] = {}
        for h in H:
            d_ = {}
            for c in ('cal60', 'sin_cal'):
                for mo in MODELS:
                    e = S['env'][(h, w, c, mo)]
                    d_[f'{c}_{mo}'] = dict(veredicto=e['veredicto'], texto=e['veredicto_texto'], domina=e['domina'],
                                           queda_dominado=e['queda_dominado'], indeterminado=e['indeterminado'],
                                           k_de_3=e['k_de_3'], texto_k=f"{e['k_de_3']} de 3 dentro de la familia lineal por tramos",
                                           posicion_relativa=e['posicion_relativa'])
            d_['principal'] = 'cal60_base'
            rules['logit_vs_envolvente'][w][str(h)] = d_
        sc = {h: S['sc'][(h, w)]['SC'] for h in H}
        rules['clima_en_logit'][w] = {}
        for mo in ['enso_clima', 'enso']:
            ok = climate_rule({h: (sc[h]['logit_' + mo]['brier'], sc[h]['logit_base']['brier']) for h in H},
                              {h: (sc[h]['logit_' + mo]['log_001'], sc[h]['logit_base']['log_001']) for h in H})
            rules['clima_en_logit'][w][mo] = dict(mejora=ok, texto='mejora' if ok else 'sin evidencia de mejora',
                                                  lectura='descripcion de un mismo episodio, no cuatro confirmaciones; leer con V11_EPISODIO')
        rules['clima_en_cdf'][w] = {}
        for mo in ['enso_clima', 'enso']:
            per = {}
            for f in FACTORS:
                per['f%d' % f] = climate_rule({h: (sc[h]['cdf_cal60_%s_f%d' % (mo, f)]['brier'], sc[h]['cdf_cal60_base_f%d' % f]['brier']) for h in H},
                                              {h: (sc[h]['cdf_cal60_%s_f%d' % (mo, f)]['log_001'], sc[h]['cdf_cal60_base_f%d' % f]['log_001']) for h in H})
            ok = all(per.values())
            rules['clima_en_cdf'][w][mo] = dict(mejora=ok, texto='mejora' if ok else 'sin evidencia de mejora', por_factor=per,
                                                lectura='regla aplicada dentro de la familia CDF cal60; no se atribuye ventaja climatica entre familias')
        k_, no = frequency_rule({h: sc[h]['logit_base']['brier'] for h in H}, {h: sc[h]['frecuencia']['brier'] for h in H})
        rules['frecuencia'][w] = dict(horizontes_logit_base_mejora_frecuencia=k_, logit_base_no_mejora_en_mayoria=no,
                                      texto=('el logit base no mejora a la frecuencia historica en Brier en la mayoria de los horizontes ({} de 4)'.format(k_)
                                             if no else 'el logit base mejora a la frecuencia historica en Brier en {} de 4 horizontes'.format(k_)))
        rules['episodio'][w] = {}
        rules['robustez_recalibracion'][w] = {}
        for h in H:
            rules['episodio'][w][str(h)] = {f'{loss}:{comp}-{refc}': dict(ranking_depende_del_episodio=m_['ranking_depende_del_episodio'],
                                                                         texto='el ranking depende del episodio' if m_['ranking_depende_del_episodio'] else 'mismo signo sin racha+anticipacion',
                                                                         diferencial_total=m_['diferencial_medio_total'],
                                                                         diferencial_sin_racha_anticipacion=m_['diferencial_medio_sin_racha_anticipacion'],
                                                                         eventos_fuera=m_['eventos_fuera_de_racha_anticipacion'])
                                            for (hh, ww, loss, comp, refc), m_ in S['ep'].items() if hh == h and ww == w}
            rules['robustez_recalibracion'][w][str(h)] = {
                mo: dict(robusto=v['robusto'], veredictos=v['veredictos'],
                         texto='ranking logit/cuantiles robusto a la recalibracion' if v['robusto'] else
                         'cambia con la recalibracion: ' + ', '.join(f'{k}={x}' for k, x in v['veredictos'].items()))
                for (hh, ww, mo), v in S['rec'].items() if hh == h and ww == w}

    central = S['sc'][(12, 'expansiva')]; e12 = S['env'][(12, 'expansiva', 'cal60', 'base')]
    resumen = dict(
        version='v1.1.0', especificacion='notas del autor fuera del repositorio (notas_p12/v11_spec.md, secciones 1-9 + cambios tras la revision de diseno); reglas de lectura codificadas en code/logit_vs_cdf12.py',
        evento='inflacion interanual headline en t+h > umbral_origen_pp (meta vigente en el origen + 2 pp)',
        numeros_centrales_s7=dict(ventana='expansiva', h=12, n=central['n'], eventos=central['eventos'], rachas=central['rachas'],
                                  brier_logit_base_lambda1=central['SC']['logit_base']['brier'],
                                  brier_logit_enso_clima_lambda1=central['SC']['logit_enso_clima']['brier'],
                                  brier_cota_inferior_cuantiles_cal60_base=e12['brier_inf'],
                                  brier_cota_superior_cuantiles_cal60_base=e12['brier_sup'],
                                  tolerancia_replica='1e-6 dados los pronosticos publicados; 1e-4 si se reestiman los logits'),
        muestra_comun={w: {str(h): dict(n=S['sc'][(h, w)]['n'], eventos=S['sc'][(h, w)]['eventos'], rachas=S['sc'][(h, w)]['rachas']) for h in H} for w in WINDOWS},
        reglas_de_lectura=rules,
        advertencias=['pseudo fuera de muestra con el panel final; corte t-2 por mes, no por fecha de publicacion; sin vintages',
                      'evento con la convencion de meta de la v1.0.0, sin modificar',
                      'los contrastes CDF - logit base con completaciones ya existian en CONTRASTES_COLAS_ALTERNATIVAS (v1.0.0) sin reportarse',
                      'cotas puntuales condicionales en los cuantiles emitidos, no intervalos de confianza',
                      'p nominales sin correccion por multiplicidad; con eventos en esencialmente una racha ninguna p se lee como evidencia',
                      'ninguna afirmacion de calibracion operativa'],
        decisiones_de_implementacion=DECISIONES)

    # --- write -------------------------------------------------------------------------------------
    files = {}
    files['V11_PARIDAD.csv'] = write_csv(out / 'V11_PARIDAD.csv', parity, ['chequeo', 'valor', 'tolerancia', 'resultado', 'detalle'])
    files['V11_MUESTRA.csv'] = write_csv(out / 'V11_MUESTRA.csv', muestra, ['tipo', 'h', 'ventana', 'objeto', 'lambda', 'estado', 'n', 'n_faltantes',
                                                                         'eventos', 'rachas', 't_min', 't_max', 'huecos', 'detalle'])
    files['V11_METRICAS.csv'] = write_csv(out / 'V11_METRICAS.csv', metricas, ['h', 'ventana', 'muestra', 'familia', 'competidor', 'modelo', 'lambda',
                                                                            'metodo', 'factor', 'n', 'eventos', 'rachas', 'brier', 'log_001',
                                                                            'recortados_001', 'log_0001', 'recortados_0001', 'prob_media'])
    files['V11_ENVOLVENTE.csv'] = write_csv(out / 'V11_ENVOLVENTE.csv', envolvente, ['h', 'ventana', 'cuantiles', 'modelo', 'n', 'eventos', 'rachas',
                                                                                  'p_min_media', 'p_max_media', 'brier_logit', 'brier_inf', 'brier_sup',
                                                                                  'posicion_relativa', 'veredicto', 'veredicto_texto', 'domina',
                                                                                  'queda_dominado', 'indeterminado', 'k_de_3', 'brier_cdf_f0',
                                                                                  'brier_cdf_f1', 'brier_cdf_f2'])
    files['V11_CONTRASTES.csv'] = write_csv(out / 'V11_CONTRASTES.csv', contrastes, ['h', 'ventana', 'perdida', 'competidor', 'referencia', 'etiqueta', 'n',
                                                                                  'eventos', 'rachas', 'bw', 'delta', 'se', 'lower', 'upper', 'p', 'estado',
                                                                                  'delta_inf', 'delta_sup', 'signo_identificado'])
    files['V11_CONFIABILIDAD.csv'] = write_csv(out / 'V11_CONFIABILIDAD.csv', confiab, ['h', 'ventana', 'competidor', 'tramo', 'desde', 'hasta', 'n',
                                                                                     'prob_media', 'frecuencia_observada', 'principal'])
    files['V11_EPISODIO.csv'] = write_csv(out / 'V11_EPISODIO.csv', episodio, ['h', 'ventana', 'perdida', 'competidor', 'referencia', 'bloque', 'n',
                                                                            'eventos', 'diferencial_medio', 'suma', 'participacion',
                                                                            'diferencial_medio_total', 'diferencial_medio_sin_racha_anticipacion',
                                                                            'ranking_depende_del_episodio', 'eventos_fuera_de_racha_anticipacion',
                                                                            'episodio_inicio', 'episodio_fin', 'principal', 'nota'])
    files['V11_RECALIBRACION.csv'] = write_csv(out / 'V11_RECALIBRACION.csv', recal, ['h', 'ventana', 'modelo', 'diseno', 'muestra', 'cuantiles', 'logit', 'n',
                                                                                   'n_excluidos', 'eventos', 'rachas', 'brier_logit', 'brier_inf',
                                                                                   'brier_sup', 'posicion_relativa', 'veredicto', 'k_de_3',
                                                                                   'brier_cdf_f0', 'brier_cdf_f1', 'brier_cdf_f2', 'log_001_logit',
                                                                                   'log_001_cdf_f0', 'log_001_cdf_f1', 'log_001_cdf_f2',
                                                                                   'robusto_a_recalibracion'])
    files['V11_LAMBDA.csv'] = write_csv(out / 'V11_LAMBDA.csv', lam, ['h', 'ventana', 'modelo', 'lambda', 'n', 'eventos', 'rachas', 'brier', 'log_001',
                                                                     'recortados_001', 'log_0001', 'recortados_0001', 'prob_media', 'principal'])
    fails = [p for p in parity if p['resultado'] == 'FAIL']
    resumen['paridad'] = dict(chequeos=len(parity), FAIL=len(fails), veredicto='FAIL' if fails or contract_fail else 'PASS')
    (out / 'V11_RESUMEN.json').write_text(json.dumps(jclean(resumen), ensure_ascii=False, indent=2, allow_nan=False) + '\n')
    files['V11_RESUMEN.json'] = ''
    with open(out / 'MANIFEST.csv', 'w', newline='') as fh:
        w_ = csv.writer(fh, lineterminator='\n'); w_.writerow(['file', 'sha256', 'rows'])
        for name in sorted(files):
            w_.writerow([name, sha(out / name), files[name]])
    for p in fails:
        print('PARIDAD FAIL', p['chequeo'], p['valor'], p['tolerancia'], p['detalle'])
    if fails or contract_fail:
        print('logit_vs_cdf12: FAIL (paridad o contrato de muestra)', contract_fail); sys.exit(1)
    print('logit_vs_cdf12 PASS', json.dumps({w: {str(h): S['sc'][(h, w)]['n'] for h in H} for w in WINDOWS}), flush=True)


if __name__ == '__main__':
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    if sys.argv[1] == '--selftest':
        selftest()
    else:
        main(sys.argv[1])
