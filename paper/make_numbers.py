#!/usr/bin/env python3
"""Write paper/numbers.tex (LaTeX macros) from results/tables/.

Usage: python3 paper/make_numbers.py [tables_dir]
Every reported result in note.tex and slides.tex is a macro defined here.
The script fails if a looked-up row is missing or not unique.
"""
import json
import sys
from pathlib import Path

import pandas as pd

here = Path(__file__).resolve().parent
T = Path(sys.argv[1]) if len(sys.argv) > 1 else here.parent / "results" / "tables"
out = []


def read(name):
    return pd.read_csv(T / name, keep_default_na=False)


def one(df, **kw):
    x = df
    for k, v in kw.items():
        x = x[x[k] == v]
    if len(x) != 1:
        raise SystemExit(f"expected one row for {kw}, got {len(x)}")
    return x.iloc[0]


def num(x, d=3):
    s = f"{float(x):.{d}f}"
    if s.startswith("-"):
        s = "\\ensuremath{-}" + s[1:]
    return s


def mac(name, value):
    if not name.isalpha():
        raise SystemExit(f"bad macro name {name}")
    out.append(f"\\newcommand{{\\{name}}}{{{value}}}")


def ci(prefix, lo, hi, d=3):
    mac(prefix + "lo", num(lo, d))
    mac(prefix + "hi", num(hi, d))


H = {1: "One", 3: "Three", 6: "Six", 12: "Twelve"}
M = {"base": "BA", "enso": "EN", "enso_clima": "EC", "climatologia": "CL", "random_walk": "RW"}

# ---------------------------------------------------------------- forecast grid (R)
p = read("R_COMPARACIONES_PAREADAS_DISTRIBUCIONES.csv")
g = p[(p.ventana == "expansiva") & (p.perdida == "wis")].copy()
g["delta"] = g["delta"].astype(float)
g["p_holm"] = g["p_holm"].astype(float)
for mo in ["enso", "enso_clima"]:
    x = g[g.modelo == mo]
    better = x[x.delta < 0]
    mac(f"Grid{M[mo]}N", len(x))
    mac(f"Grid{M[mo]}Better", len(better))
    mac(f"Grid{M[mo]}Holm", int(((x.delta < 0) & (x.p_holm < 0.05)).sum()))
    mac(f"Grid{M[mo]}BetterOutcomes", len(better.resultado.unique()))
    mac(f"Grid{M[mo]}BetterHmin", int(better.h.astype(int).min()))
    mac(f"Grid{M[mo]}BetterHmax", int(better.h.astype(int).max()))
    if set(better.resultado) != {"sae"}:
        raise SystemExit("grid improvements are no longer confined to SAE; revise the text")
mac("GridOutcomes", g.resultado.nunique())
mac("GridHorizons", g.h.nunique())

# ---------------------------------------------------------------- headline h12, cal60
m = read("CAL_METRICAS_CUANTILES_headline_expansiva_cal60.csv")
mt = m[(m.h.astype(int) == 12) & (m.muestra == "toda")]
mac("HtwelveN", one(mt, modelo="base")["n"])
for mo, k in M.items():
    r = one(mt, modelo=mo)
    mac(f"Wis{k}orig", num(r.wis_sin_cal))
    mac(f"Wis{k}cal", num(r.wis))
    mac(f"Cov{k}orig", num(100 * float(r.cobertura_sin_cal), 1))
    mac(f"Cov{k}cal", num(100 * float(r.cobertura80), 1))
# Original (not recalibrated) ENSO+climate minus Base on the same common origins as the h=12 figure
# (difference of the two mean WIS over identical origins; visual review round 7, V7-01).
_b, _e = one(mt, modelo="base"), one(mt, modelo="enso_clima")
if int(_b["n"]) != int(_e["n"]):
    raise SystemExit("h=12 origin counts differ between Base and ENSO+climate; revise DECBAorig")
# Equal counts do not prove identical origins; the build never reads results/_runs/, so set identity
# (the same 138 origins for both models) was checked once against the per-origin run output in the
# independent re-audit of 2026-11-29 and is not re-checked here.
mac("DECBAorig", num(float(_e.wis_sin_cal) - float(_b.wis_sin_cal)))

c = read("CAL_CONTRASTES_WIS_headline_expansiva_cal60.csv")
c12 = c[c.h.astype(int) == 12]
for mo in ["enso", "enso_clima", "climatologia", "random_walk"]:
    r = one(c12, modelo=mo, muestra="toda", comparacion="modelo_menos_base_calibrados")
    mac(f"D{M[mo]}BA", num(r.delta))
    ci(f"D{M[mo]}BA", r.lower, r.upper)
S = {"toda": "All", "2010_2019": "Dec", "2020_2022": "Covid", "2023_2026": "Recent",
     "sin_2020_2022_ventana_anual": "NoCovid"}
for mo in ["base", "enso_clima"]:
    for s, k in S.items():
        r = one(c12, modelo=mo, muestra=s, comparacion="calibrado_menos_original")
        mac(f"Cal{M[mo]}{k}", num(r.delta))
        ci(f"Cal{M[mo]}{k}", r.lower, r.upper)
        if mo == "base":
            mac(f"CalN{k}", r.n)

# ---------------------------------------------------------------- tail events (base rows of E01)
e = read("E01_EVENTOS_BASE.csv")
e = e[e.tipo == "cal60"].copy()
for col in ["h", "t"]:
    e[col] = e[col].astype(int)
e["evento"] = e["evento"].astype(float)


def ym(t):
    return f"{t // 12}--{t % 12 + 1:02d}"


for h in [1, 3, 6, 12]:
    x = e[e.h == h].sort_values("t")
    ev = x[x.evento > 0].t.tolist()
    runs = []
    for t in ev:
        if runs and t == runs[-1][-1] + 1:
            runs[-1].append(t)
        else:
            runs.append([t])
    k = H[h]
    mac(f"Ev{k}", len(ev))
    mac(f"Ev{k}Runs", len(runs))
    mac(f"Ev{k}Longest", max(len(r) for r in runs))
    mac(f"Ev{k}Since", int(sum(t >= 2023 * 12 for t in ev)))
    mac(f"Ev{k}OriginsSince", int((x.t >= 2023 * 12).sum()))
    mac(f"Ev{k}FirstOrigin", ym(x.t.min()))
    mac(f"Ev{k}LastOrigin", ym(x.t.max()))
    # origins of runs shorter than the longest (isolated events), for the text on runs
    mac(f"Ev{k}ShortRuns", ", ".join(ym(r[0]) for r in runs if len(r) < max(len(q) for q in runs)))
    if h == 12:
        mac("EvTwelveRunStart", ym(runs[0][0]))
        mac("EvTwelveRunEnd", ym(runs[-1][-1]))

# ---------------------------------------------------------------- E01
r1 = json.load(open(T / "E01_RESUMEN.json"))["checks"]
mac("EoneEmissions", f"{r1['filas_mensuales']:,}".replace(",", "{,}"))
mac("EoneProbs", f"{r1['probabilidades_heredadas']:,}".replace(",", "{,}"))
mac("EoneRejected", r1["filas_rechazadas_soporte"])
mac("EoneContrasts", r1["contrastes"])
ec = read("E01_COMPARACIONES.csv")
nontriv = ec[ec.signo_identificado != "igual_objeto"]
mac("EoneNontrivial", len(nontriv))
both = ((nontriv.delta_min.astype(float) < 0) & (nontriv.delta_max.astype(float) > 0)).sum()
mac("EoneBothSigns", int(both))
for h, k in H.items():
    r = one(ec[ec.h.astype(int) == h], modelo="enso_clima", muestra="toda")
    mac(f"EoneN{k}", r.n)
    mac(f"EoneD{k}", num(r.delta_cola1))
    ci(f"EoneD{k}", r.delta_min, r.delta_max)
em = read("E01_METRICAS.csv")
for mo in ["base", "enso_clima"]:
    r = one(em[em.h.astype(int) == 12], modelo=mo)
    ci(f"EoneBrier{M[mo]}", r.brier_min, r.brier_max)
    mac(f"EoneBrierPt{M[mo]}", num(r.brier_cola1))
mac("EoneEventShare", num(100 * float(one(em[em.h.astype(int) == 12], modelo="base").evento), 1))

# ---------------------------------------------------------------- E02
r2 = json.load(open(T / "E02_RESUMEN.json"))
mac("EtwoPairs", f"{r2['emisiones_pareadas']:,}".replace(",", "{,}"))
mac("EtwoGroups", r2["grupos"])
d = read("E02_DESCOMPOSICION_MEDIA.csv")
for h in [1, 3, 6, 12]:
    for mo in ["base", "enso_clima"]:
        r = one(d[d.h.astype(int) == h], modelo=mo)
        k = f"Etwo{M[mo]}{H[h]}"
        mac(k + "Wis", num(r.delta_wis))
        mac(k + "Med", num(r.delta_mediana))
        mac(k + "Wid", num(r.delta_anchura))
        mac(k + "Low", num(r.delta_inferior))
        mac(k + "Upp", num(r.delta_superior))
        mac(k + "CovOrig", num(100 * float(r.cobertura_original), 1))
        mac(k + "CovCal", num(100 * float(r.cobertura_recalibrado), 1))

# ---------------------------------------------------------------- local projections
lp = read("LP_CURVAS.csv")
for col in ["h", "escala_spei"]:
    lp[col] = lp[col].astype(int)
FYV = "ipc15_cuadro_15_frutas_y_verduras_indice"
ALIM = "ipc_bienes_alimenticios"


def lpmac(name, res, h, var="base", seg="", esc=6, band=True):
    r = one(lp, resultado=res, segundo=seg, escala_spei=esc, variante=var, h=h)
    mac(name, num(r.beta_sequia))
    ci(name + "ci", r.inferior, r.superior)
    if band:
        ci(name + "st", r.supt_inferior, r.supt_superior)
    return r


r = lpmac("LPfyvFour", FYV, 4)
mac("LPfyvFourN", r.n)
lpmac("LPfyvSix", FYV, 6)
lpmac("LPfyvTwelve", FYV, 12)
lpmac("LPalimFour", ALIM, 4)
lpmac("LPalimSix", ALIM, 6)
lpmac("LPheadFour", "ipc_indice", 4)
lpmac("LPsaeTwelve", "ipcsae", 12)
lpmac("LPsaeTwelveNoCovid", "ipcsae", 12, var="exclude_full_COVID")
lpmac("LPalimSaeSix", ALIM, 6, seg="ipcsae")
lpmac("LPfyvRestSix", FYV, 6, seg="ipc_alimenticios_sin_fyv")
lpmac("LPfyvFourDyn", FYV, 4, var="dynamic")
lpmac("LPalimFourDyn", ALIM, 4, var="dynamic")
lpmac("LPfyvFourHAC", FYV, 4, var="HAC24")
lpmac("LPfyvFourNoCovid", FYV, 4, var="exclude_full_COVID")
lpmac("LPfyvFourNoGlob", FYV, 4, var="no_globals")
lpmac("LPalimFourSPEIthree", ALIM, 4, esc=3)
lpmac("LPalimFourSPEItwelve", ALIM, 4, esc=12)
mac("LPsupTcrit", num(one(lp, resultado=FYV, segundo="", escala_spei=6, variante="base", h=4).supt_crit, 2))

ms = read("LP_MUESTRAS_base.csv")
for res, k in [(FYV, "Fyv"), ("ipcsae", "Sae")]:
    x = ms[(ms.resultado == res) & (ms.h.astype(int) == 0)]
    mac(f"LPstart{k}", x.fecha.min()[:7].replace("-", "--"))
    mac(f"LPend{k}", x.fecha.max()[:7].replace("-", "--"))
# Last effective origin of the fruit and vegetable LP at h=4 (sample note; independent replication).
x4 = ms[(ms.resultado == FYV) & (ms.h.astype(int) == 4)]
mac("LPendFyvFour", x4.fecha.max()[:7].replace("-", "--"))
if len(x4) != int(one(lp, resultado=FYV, segundo="", escala_spei=6, variante="base", h=4).n):
    raise SystemExit("LP_MUESTRAS_base and LP_CURVAS disagree on the h=4 fruit and vegetable sample")

ep = read("LP_EPISODIOS.csv")
mac("LPepisodes", len(ep))
d5 = one(ep, episodio="D05")
mac("LPepFiveStart", d5.primera[:7].replace("-", "--"))
mac("LPepFiveEnd", d5.ultima[:7].replace("-", "--"))
mac("LPepFiveMonths", d5.meses_severos)
re_ = read("LP_RETIRAR_EPISODIOS.csv")
x = re_[(re_.resultado == FYV) & (re_.h.astype(int) == 4)].copy()
for col in ["beta_sequia", "supt_inferior", "supt_superior"]:
    x[col] = x[col].astype(float)
if len(x) != len(ep):
    raise SystemExit("episode rows do not match episodes")
mac("LPepBetaMin", num(x.beta_sequia.min()))
mac("LPepBetaMax", num(x.beta_sequia.max()))
excl = x[(x.supt_inferior > 0) | (x.supt_superior < 0)]
mac("LPepExclZero", len(excl))
mac("LPepNotExcl", ", ".join(sorted(set(x.episodio_excluido) - set(excl.episodio_excluido))).replace(", ", " and "))

# ================================================================ additional robustness (R1-R5)
# Tables copied by code/collect_robustness.py from results/robustness/{A,B}.
W = {"expansiva": "Exp", "ultimos120": "Roll"}


def pv(x):
    x = float(x)
    return "$<$0.001" if x < 0.001 else num(x)


def hlist(hs):
    """Format a sorted list of horizons: [] -> none, [4,5] -> 4--5, [5,10] -> 5, 10."""
    hs = sorted(int(h) for h in hs)
    if not hs:
        return "none"
    if hs == list(range(hs[0], hs[-1] + 1)) and len(hs) > 1:
        return f"{hs[0]}--{hs[-1]}"
    return ", ".join(str(h) for h in hs)


# ---------------------------------------------------------------- R1: full grid, Holm families
g1 = read("ROB_R1_GRILLA.csv")
for col in ["delta", "p", "p_holm"]:
    g1[col] = g1[col].astype(float)
fam = g1.groupby("familia_holm").size()
if set(fam) != {int(x) for x in g1.tamano_familia_holm.unique()} or len(set(fam)) != 1:
    raise SystemExit("Holm family sizes in the grid are not uniform or do not match the declared size")
mac("RoneFamSize", int(fam.iloc[0]))
mac("RoneFamN", len(fam))
mac("RoneCellsWindow", int(fam.iloc[0]) // g1.ventana.nunique())
mac("RoneCells", len(g1))
imp = g1[(g1.delta < 0) & (g1.p_holm < 0.05)]
mac("RoneHolmImpN", len(imp))
mac("RoneHolmImpNRoll", int((imp.ventana == "ultimos120").sum()))
if len(imp):
    if set(imp.modelo) != {"climatologia"} or set(imp.resultado) != {"sae"} or imp.h.nunique() != 1 \
            or set(imp.ventana) != {"expansiva"}:
        raise SystemExit("Holm-surviving improvements changed; revise the text")
    mac("RoneHolmImpH", int(imp.h.iloc[0]))
    mac("RoneHolmImpNobs", int(imp.n.iloc[0]))
    for loss, k in [("wis", "Wis"), ("crps_cola1", "Crps")]:
        r = one(imp, perdida=loss)
        mac(f"RoneHolmImp{k}", num(r.delta))
        mac(f"RoneHolmImp{k}p", pv(r.p_holm))
if ((g1.modelo.isin(["enso", "enso_clima"])) & (g1.delta < 0) & (g1.p < 0.05)).any():
    raise SystemExit("an ENSO/EC improvement now has nominal p < 0.05; revise the text")
for mo in ["enso", "enso_clima"]:
    for w, kw in W.items():
        x = g1[(g1.modelo == mo) & (g1.ventana == w) & (g1.perdida == "wis")]
        k = f"Rone{M[mo]}{kw}"
        mac(k + "Better", int((x.delta < 0).sum()))
        mac(k + "N", len(x))
        mac(k + "WorseP", int(((x.delta > 0) & (x.p < 0.05)).sum()))
        mac(k + "WorseHolm", int(((x.delta > 0) & (x.p_holm < 0.05)).sum()))
        b = x[x.delta < 0]
        if len(b):
            mac(k + "BetterNmin", int(b.n.min()))
            mac(k + "BetterNmax", int(b.n.max()))
            mac(k + "BetterOutcomes", ", ".join(sorted({
                {"sae": "SAE", "subyacente": "core", "subyacente_x1": "X1", "alimentos": "food",
                 "headline": "headline"}[o] for o in b.resultado})))
# Appendix table: counts by model x loss x window.
LBL = {"enso": "\\Enso", "enso_clima": "\\EC", "climatologia": "Climatology", "random_walk": "Random walk"}
LOSS = {"wis": "WIS", "crps_cola1": "CRPS (tail factor 1)"}
cn = read("ROB_R1_CONTEOS.csv")
rows = []
for mo in ["enso", "enso_clima", "climatologia", "random_walk"]:
    for loss in ["wis", "crps_cola1"]:
        cells = [LBL[mo], LOSS[loss]]
        for w in ["expansiva", "ultimos120"]:
            r = one(cn, ventana=w, modelo=mo, perdida=loss)
            cells += [str(r.celdas), str(r.delta_neg), str(r.p05_mejora), str(r.p05_empeora),
                      str(r.holm05_mejora), str(r.holm05_empeora)]
        rows.append(" & ".join(cells) + " \\\\")
mac("AppTabRone", "\n".join(rows))
for w, kw in W.items():
    r = one(cn, ventana=w, modelo="todos", perdida="todas")
    mac(f"RoneAll{kw}Cells", r.celdas)
    mac(f"RoneAll{kw}Better", r.delta_neg)
    mac(f"RoneAll{kw}PBetter", r.p05_mejora)
    mac(f"RoneAll{kw}PWorse", r.p05_empeora)
    mac(f"RoneAll{kw}HolmBetter", r.holm05_mejora)
    mac(f"RoneAll{kw}HolmWorse", r.holm05_empeora)

# Headline, h=12, rolling window, ENSO+climate minus Base, WIS without recalibration: the 95% HAC
# interval quoted in the text to state which improvements the data cannot rule out.
r = one(g1, resultado="headline", h=12, ventana="ultimos120", modelo="enso_clima", perdida="wis")
if not (r.inferior < 0 < r.superior):
    raise SystemExit("the rolling-window h=12 interval no longer contains zero; revise the text")
mac("RoneECRollTwD", num(r.delta))
mac("RoneECRollTwLo", num(r.inferior))
mac("RoneECRollTwHi", num(r.superior))
# Favorable end of that interval as a share of the mean WIS of Base on the same origins.
# skill = 1 - mean(WIS_EC)/mean(WIS_Base) and delta = mean(WIS_EC - WIS_Base) (code/evaluacion.R),
# so mean(WIS_Base) = -delta/skill.
wis_base = -float(r.delta) / float(r.skill)
mac("RoneECRollTwLoPctBase", f"{100 * -float(r.inferior) / wis_base:.0f}")

# ---------------------------------------------------------------- R2: alternative inference, headline
r2t = read("ROB_R2_INFERENCIA_ALTERNATIVA.csv")
for col in ["delta", "p_hac", "p_hln", "p_ewc", "dif_p_paridad"]:
    r2t[col] = r2t[col].astype(float)
r2t["h"] = r2t.h.astype(int)
mac("RtwoN", len(r2t))
mac("RtwoPos", int((r2t.delta > 0).sum()))
mac("RtwoBmin", int(r2t.B_ewc.astype(int).min()))
mac("RtwoBmax", int(r2t.B_ewc.astype(int).max()))
if r2t.dif_p_paridad.abs().max() > 1e-10:
    raise SystemExit("R2 parity with the original DM p-values failed")
C = {"sin_calibrar": "Orig", "cal60": "Cal"}
for mo in ["enso", "enso_clima"]:
    for c_, kc in C.items():
        for w, kw in W.items():
            x = r2t[(r2t.modelo == mo) & (r2t.calibracion == c_) & (r2t.ventana == w)]
            k = f"Rtwo{M[mo]}{kc}{kw}"
            for t_, kt in [("p_hac", "Hac"), ("p_hln", "Hln"), ("p_ewc", "Ewc")]:
                mac(k + kt, int((x[t_] < 0.05).sum()))
            r = one(x, h=12)
            mac(k + "Dtw", num(r.delta))
            mac(k + "Ntw", r.n)
            for t_, kt in [("p_hac", "Hac"), ("p_hln", "Hln"), ("p_ewc", "Ewc")]:
                mac(k + "Ptw" + kt, pv(r[t_]))
# Appendix tables tab:rtwoEC and tab:rtwoEN: a p-value below 0.05, judged on the unrounded value in the CSV, carries a
# superscript asterisk, so the counts quoted in the text (Rtwo...Hac, Rtwo...Ewc) can be read off the
# table; unmarked cells carry an invisible one of the same width, which keeps the digits aligned.
SIG, NOSIG = r"$^{*}$", r"$^{\phantom{*}}$"


def pv_mark(x):
    return pv(x) + (SIG if float(x) < 0.05 else NOSIG)


rows = {}
for mo in ["enso_clima", "enso"]:
    lines = []
    marks = {}
    for h in range(1, 13):
        cells = [str(h)]
        for c_ in ["sin_calibrar", "cal60"]:
            for w in ["expansiva", "ultimos120"]:
                r = one(r2t[(r2t.modelo == mo) & (r2t.calibracion == c_) & (r2t.ventana == w)], h=h)
                if w == "expansiva":
                    cells.append(str(r.n))
                cells += [num(r.delta), pv_mark(r.p_hac), pv_mark(r.p_ewc)]
                for t_ in ["p_hac", "p_ewc"]:
                    marks[(c_, w, t_)] = marks.get((c_, w, t_), 0) + int(pv_mark(r[t_]).endswith(SIG))
        lines.append(" & ".join(cells) + " \\\\")
    for (c_, w, t_), k in marks.items():  # the marks must reproduce the counts quoted in the text
        x = r2t[(r2t.modelo == mo) & (r2t.calibracion == c_) & (r2t.ventana == w)]
        if k != int((x[t_] < 0.05).sum()):
            raise SystemExit(f"R2 table marks differ from the counts for {mo} {c_} {w} {t_}")
    mac(f"AppTabRtwo{M[mo]}", "\n".join(lines))

# ---------------------------------------------------------------- R3: parsimonious climate models
par = read("ROB_R3_PARIDAD.csv").iloc[0]
if par.paridad != "PASA":
    raise SystemExit("R3 parity failed; the parsimonious models cannot be reported")
NEW = ["enso1", "enso_ma12", "clima_pc1", "spei6"]
r3 = read("ROB_R3_COMPARACIONES.csv")
for col in ["delta", "p_hac", "p_holm"]:
    r3[col] = r3[col].astype(float)
x = r3[r3.modelo.isin(NEW)]
if set(x.tamano_familia_holm.astype(int)) != {len(x)}:
    raise SystemExit("R3 Holm family size differs from the number of new-model cells")
mac("RthreeCells", len(x))
mac("RthreeNeg", int((x.delta < 0).sum()))
mac("RthreeNegSpei", int(((x.delta < 0) & (x.modelo == "spei6") & (x.resultado == "alimentos")).sum()))
mac("RthreePimp", int(((x.delta < 0) & (x.p_hac < 0.05)).sum()))
mac("RthreeHolmMin", num(x[x.delta < 0].p_holm.min(), 2))
mac("RthreePworse", int(((x.delta > 0) & (x.p_hac < 0.05)).sum()))
mac("RthreeHolmWorse", int(((x.delta > 0) & (x.p_holm < 0.05)).sum()))
rc = read("ROB_R3_CAL60_COMPARACIONES.csv")
for col in ["delta", "p_hac", "p_holm"]:
    rc[col] = rc[col].astype(float)
xc = rc[rc.modelo.isin(NEW)]
if set(xc.tamano_familia_holm.astype(int)) != {len(xc)}:
    raise SystemExit("R3 cal60 Holm family size differs from the number of new-model cells")
mac("RthreeCalCells", len(xc))
mac("RthreeCalNeg", int((xc.delta < 0).sum()))
ci_ = xc[(xc.delta < 0) & (xc.p_hac < 0.05)]
mac("RthreeCalPimp", len(ci_))
mac("RthreeCalHolmMin", num(xc[xc.delta < 0].p_holm.min(), 2))
if len(ci_) == 1:
    r = ci_.iloc[0]
    if (r.modelo, r.resultado) != ("clima_pc1", "headline"):
        raise SystemExit("the cal60 nominal improvement changed; revise the text")
    mac("RthreeCalPimpH", int(r.h))
    mac("RthreeCalPimpP", num(r.p_hac))
m3 = read("ROB_R3_METRICAS.csv")
m3["h"] = m3.h.astype(int)
NM = {"base": "BA", "enso_clima": "EC", "enso1": "Eone", "enso_ma12": "Ema", "clima_pc1": "PC", "spei6": "Spei"}
for mo, k in NM.items():
    for w, kw in W.items():
        r = one(m3, resultado="headline", ventana=w, h=12, modelo=mo)
        mac(f"Rthree{k}{kw}Wis", num(r.wis))
mac("RthreeNtw", one(m3, resultado="headline", ventana="expansiva", h=12, modelo="base").n)

# ---------------------------------------------------------------- R3: SPEI6 with a pre-evaluation normal
for fn in ["ROB_SPEI6_RECONSTRUCCION_PARIDAD.csv", "ROB_R3_SPEI6_PARIDAD.csv", "ROB_R3_SPEI6_CAL60_PARIDAD.csv"]:
    if set(read(fn).paridad) != {"PASA"}:
        raise SystemExit(f"{fn}: parity failed; the pre-evaluation SPEI6 cannot be reported")
sv = read("ROB_SPEI6_NORMAL_PREVIA_SERIE.csv")
out_sup = sv[(sv.spei6_ref_1991_2008.astype(str) == "NA") & (sv.spei6_ref_1991_2020.astype(str) != "NA")].fecha.tolist()
if len(out_sup) != 1:
    raise SystemExit("the out-of-support months of the pre-evaluation SPEI6 changed; revise the text")
mac("SpeipOutMonth", pd.Timestamp(out_sup[0]).strftime("%B %Y"))
sp6 = read("ROB_R3_SPEI6_NORMAL_PREVIA.csv")
for col in ["delta", "p_hac", "p_holm"]:
    sp6[col] = sp6[col].astype(float)
FAM = {"original_comunes": "OC", "previa_comunes": "PC", "original_todos": "OT", "previa_acotada": "PA",
       "cal60_original": "CO", "cal60_previa_acotada": "CA"}
if set(sp6.familia) != set(FAM):
    raise SystemExit("SPEI6 families changed")
for fam, k in FAM.items():
    z = sp6[sp6.familia == fam]
    if set(z.tamano_familia_holm.astype(int)) != {len(z)}:
        raise SystemExit(f"SPEI6 Holm family {fam} size differs from its cells")
    mac(f"Speip{k}Cells", len(z))
    mac(f"Speip{k}Neg", int((z.delta < 0).sum()))
    mac(f"Speip{k}Pimp", int(((z.delta < 0) & (z.p_hac < 0.05)).sum()))
    mac(f"Speip{k}Pworse", int(((z.delta > 0) & (z.p_hac < 0.05)).sum()))
    mac(f"Speip{k}Nmin", int(z.n.astype(int).min()))
    mac(f"Speip{k}Nmax", int(z.n.astype(int).max()))
    mac(f"Speip{k}HolmMin", num(z[z.delta < 0].p_holm.min(), 2) if (z.delta < 0).any() else "--")
pcm = sp6[sp6.familia == "previa_comunes"]
mac("SpeipCommonEnd", pd.Timestamp(pcm.origen_max.max()).strftime("%B %Y"))

# ---------------------------------------------------------------- per-tail exceedances (h = 1, 12)
ex = read("ROB_EXCEDENCIAS_headline_expansiva_cal60.csv")
ex = ex[(ex[["observado", "q10", "q90", "q10_sin_cal", "q90_sin_cal"]] != "").all(axis=1)].copy()
for col in ["observado", "q10", "q90", "q10_sin_cal", "q90_sin_cal"]:
    ex[col] = ex[col].astype(float)
ex["h"] = ex.h.astype(int)
for h in [1, 12]:
    for mo in ["base", "enso_clima"]:
        x = ex[(ex.h == h) & (ex.modelo == mo)]
        if h == 12 and str(len(x)) != str(one(mt, modelo=mo)["n"]):
            raise SystemExit("exceedance extract and cal60 metrics disagree on n")
        k = f"Exc{M[mo]}{H[h]}"
        mac(k + "LowOrig", num(100 * (x.observado < x.q10_sin_cal).mean(), 1))
        mac(k + "UppOrig", num(100 * (x.observado > x.q90_sin_cal).mean(), 1))
        mac(k + "LowCal", num(100 * (x.observado < x.q10).mean(), 1))
        mac(k + "UppCal", num(100 * (x.observado > x.q90).mean(), 1))
        if h == 12:
            r = one(mt, modelo=mo)
            if abs(float(r.sobre90) - (x.observado > x.q90).mean()) > 1e-12:
                raise SystemExit("recomputed upper exceedance differs from calibration12")

# ---------------------------------------------------------------- R4: E01 with a common rule
if set(read("ROB_R4_PARIDAD.csv").estado) != {"PASS"}:
    raise SystemExit("R4 parity failed")
r4 = read("ROB_R4_E01_REGLA_COMUN.csv")
r4["h"] = r4.h.astype(int)
for col in ["dBrier_f0", "dBrier_f1", "dBrier_f2", "orig_min", "orig_max", "F_origen_min", "F_origen_max",
            "T_origen_min", "T_origen_max", "frac_interior", "frac_colas"]:
    r4[col] = r4[col].astype(float)
CM = {"clima-base": "EC", "enso-base": "EN"}
tfirst = {}
t4 = r4[r4.muestra == "toda"]
mac("RfourStableToda", int((t4.signo_estable_f012 == "positivo").sum()))
mac("RfourCellsToda", len(t4))
sub = r4[r4.muestra != "toda"]
mac("RfourStableSub", int((sub.signo_estable_f012 == "positivo").sum()))
mac("RfourCellsSub", len(sub))
bad = sub[sub.signo_estable_f012 != "positivo"]
if len(bad) == 1:
    r = bad.iloc[0]
    if (r.comparacion, r.muestra) != ("clima-base", "desde2023"):
        raise SystemExit("R4 subsample exception changed; revise the text")
    mac("RfourSubExcH", int(r.h))
if not (t4.F_origen_min > 0).all():
    raise SystemExit("common tail-factor envelope no longer excludes zero at every h")
for cmp_, k in CM.items():
    x = t4[t4.comparacion == cmp_].sort_values("h")
    pos = x[x.T_origen_min > 0].h.tolist()
    # first h from which the common-position envelope excludes zero at every later horizon
    first = next(h for h in range(1, 14) if all(hh in pos for hh in range(h, 13)))
    mac(f"Rfour{k}Tfirst", first)
    r = one(x, h=12)
    for f in ["f0", "f1", "f2"]:
        mac(f"Rfour{k}{f.replace('0', 'Zero').replace('1', 'One').replace('2', 'Two')}", num(r[f"dBrier_{f}"]))
    ci(f"Rfour{k}Orig", r.orig_min, r.orig_max)
    ci(f"Rfour{k}F", r.F_origen_min, r.F_origen_max)
    ci(f"Rfour{k}T", r.T_origen_min, r.T_origen_max)
    mac(f"Rfour{k}Int", num(100 * r.frac_interior, 0))
    mac(f"Rfour{k}IntMin", num(100 * x.frac_interior.min(), 0))
    mac(f"Rfour{k}IntMax", num(100 * x.frac_interior.max(), 0))
    tfirst[k] = first
    if pos != list(range(first, 13)):
        raise SystemExit("common-position envelope excludes zero at a horizon below the first stable one; revise")
mac("RfourTfirst", max(tfirst.values()))
mac("RfourTnoMax", min(tfirst.values()) - 1)
mac("RfourSubN", sub.muestra.nunique())


# ---------------------------------------------------------------- R5: LP with lag augmentation
if set(read("ROB_R5_PARIDAD.csv").estado) != {"PASS"}:
    raise SystemExit("R5 parity failed")
cb = read("ROB_R5_CURVAS_B.csv")
cb["h"] = cb.h.astype(int)
for col in ["beta_sequia", "inferior", "superior", "supt_inferior", "supt_superior"]:
    cb[col] = cb[col].astype(float)
lp2 = lp.copy()
for col in ["supt_inferior", "supt_superior"]:
    lp2[col] = lp2[col].astype(float)


def excl(df):
    return hlist(df[(df.supt_inferior > 0) | (df.supt_superior < 0)].h.tolist())


def lprow(name, res, var, err, h=4):
    """Macros from the run's curves (HAC13/HAC24 variants) or from the new curves (R5)."""
    if err == "run":
        x = lp2[(lp2.resultado == res) & (lp2.segundo == "") & (lp2.escala_spei == 6) & (lp2.variante == var)
                & (lp2.episodio_excluido == "")]
    else:
        x = cb[(cb.resultado == res) & (cb.segundo == "") & (cb.escala_spei.astype(int) == 6)
               & (cb.variante == var) & (cb.errores == err)]
    if sorted(x.h.astype(int)) != list(range(13)):
        raise SystemExit(f"curve {res}/{var}/{err} incomplete")
    r = one(x, h=h)
    mac(name, num(r.beta_sequia))
    ci(name + "ci", r.inferior, r.superior)
    ci(name + "st", r.supt_inferior, r.supt_superior)
    mac(name + "Excl", excl(x))
    mac(name + "N", r.n)


lprow("LPfyvFourB", FYV, "base", "run")
lprow("LPfyvFourHACB", FYV, "HAC24", "run")
lprow("LPfyvFourNoGlobB", FYV, "no_globals", "run")
lprow("LPfyvFourNoCovidB", FYV, "exclude_full_COVID", "run")
lprow("LPfyvFourDynB", FYV, "dynamic", "run")
lprow("LPfyvFourFrom", FYV, "from2008", "run")
lprow("LPfyvFourGlobLag", FYV, "globals_lag1", "run")
lprow("LPfyvFourNoOrig", FYV, "exclude_origin_COVID", "HAC13")
lprow("LPfyvFourLagaug", FYV, "lagaug_shock", "HAC13")
lprow("LPfyvFourLagaugEHW", FYV, "lagaug_shock", "EHW")
lprow("LPfyvFourDynEHW", FYV, "dynamic", "EHW")
lprow("LPfyvFourEHW", FYV, "base", "EHW")
lprow("LPalimFourLagaugEHW", ALIM, "lagaug_shock", "EHW")
lprow("LPalimFourB", ALIM, "base", "run")
if "exclude_origin_COVID" in set(lp2[lp2.resultado == FYV].variante):
    raise SystemExit("exclude_origin_COVID for fruit and vegetables now exists in the run; revise the label")

# ---------------------------------------------------------------- design facts read from the code (m9)
# The inflation target (and hence the target+2 event) is defined only from this month (code/preparar.R).
import re
_m = re.findall(r"meta_origen_pp\[p\$fecha>='(\d{4})-(\d{2})-01'\]", (here.parent / "code" / "preparar.R").read_text())
if len(_m) != 1:
    raise SystemExit("could not locate the start of the inflation target in code/preparar.R")
mac("TargetStart", f"{_m[0][0]}--{_m[0][1]}")

# ================================================================ v1.1.0: direct logit vs three quantiles
# Tables written by code/logit_vs_cdf12.py and copied by code/collect_v11.py; each is first checked
# against results/tables/MANIFEST_V11.csv by SHA-256 (MANIFEST.csv, the v1.0.0 tables, is not touched).
# Frozen specification: author's notes outside the repository; reading rules coded in
# code/logit_vs_cdf12.py. All macros carry the prefix VOneOne; expanding window unless the name says
# Roll. The guards stop the build if a statement in the text (section sec:v11, abstract, conclusion, slides, README) no longer matches the tables.
import hashlib

for _r in read("MANIFEST_V11.csv").itertuples():
    if hashlib.sha256((T / _r.file).read_bytes()).hexdigest() != _r.sha256:
        raise SystemExit(f"{_r.file} differs from MANIFEST_V11.csv")
vres = json.load(open(T / "V11_RESUMEN.json"))
vm = read("V11_METRICAS.csv")
vm = vm[vm.muestra == "comun"]
vc = read("V11_CONTRASTES.csv")
venv = read("V11_ENVOLVENTE.csv")
vep = read("V11_EPISODIO.csv")
vrec = read("V11_RECALIBRACION.csv")
vrel = read("V11_CONFIABILIDAD.csv")
vlam = read("V11_LAMBDA.csv")
VW = {"expansiva": "", "ultimos120": "Roll"}
VERD = {"indeterminado": "indeterminate", "domina": "logit dominates", "queda_dominado": "logit dominated"}


def vmet(w, h, comp, col="brier"):
    return float(one(vm, ventana=w, h=h, competidor=comp)[col])


def vcon(w, h, loss, comp, ref="logit_base"):
    return one(vc, ventana=w, h=h, perdida=loss, competidor=comp, referencia=ref)


for w, wk in VW.items():
    persist_better = 0
    for h, k in H.items():
        s = vres["muestra_comun"][w][str(h)]
        p = f"VOneOne{wk}"
        mac(f"{p}N{k}", s["n"])
        mac(f"{p}Ev{k}", s["eventos"])
        mac(f"{p}Runs{k}", s["rachas"])
        for comp, ck in [("frecuencia", "Freq"), ("logit_base", "LogitBA"), ("logit_enso_clima", "LogitEC"),
                         ("cdf_cal60_base_f1", "CdfBA"), ("persistencia", "Persist")]:
            mac(f"{p}Brier{ck}{k}", num(vmet(w, h, comp)))
        for comp, ck in [("logit_base", "LogitBA"), ("cdf_cal60_base_f1", "CdfBA")]:
            mac(f"{p}Log{ck}{k}", num(vmet(w, h, comp, "log_001")))
        mac(f"{p}ClipCdfBA{k}", int(float(one(vm, ventana=w, h=h, competidor="cdf_cal60_base_f1").recortados_001)))
        persist_better += vmet(w, h, "persistencia") < vmet(w, h, "logit_base")
        r = one(venv, ventana=w, h=h, cuantiles="cal60", modelo="base")
        ci(f"{p}Env{k}", r.brier_inf, r.brier_sup)
        mac(f"{p}Verdict{k}", VERD[r.veredicto])
        mac(f"{p}Kthree{k}", int(r.k_de_3))
        mac(f"{p}Pos{k}", num(r.posicion_relativa, 2) if r.veredicto == "indeterminado" else "---")
    mac(f"VOneOne{wk}PersistBetter", int(persist_better))
    # reading rules (spec 6 and changes 2-4), as computed by the script before any text was written
    ve = venv[venv.ventana == w]
    mac(f"VOneOne{wk}EnvCells", len(ve))
    mac(f"VOneOne{wk}EnvIndet", int((ve.veredicto == "indeterminado").sum()))
    mac(f"VOneOne{wk}FreqBeaten", vres["reglas_de_lectura"]["frecuencia"][w]["horizontes_logit_base_mejora_frecuencia"])
    for fam in ["clima_en_logit", "clima_en_cdf"]:
        for mo in ["enso", "enso_clima"]:
            if vres["reglas_de_lectura"][fam][w][mo]["mejora"]:
                raise SystemExit(f"v11: {fam}/{w}/{mo} now improves; revise the text")
    rb = vres["reglas_de_lectura"]["robustez_recalibracion"][w]
    mac(f"VOneOne{wk}RobustCells", sum(rb[str(h)][mo]["robusto"] for h in H for mo in rb[str(h)]))
    mac(f"VOneOne{wk}RobustTotal", sum(len(rb[str(h)]) for h in H))

if (venv.veredicto != "indeterminado").any():
    raise SystemExit("v11: some logit-vs-envelope verdict is no longer indeterminate; revise the text")
# k of 3 under the inherited contrast (expanding, cal60 Base) vs the raw/raw design
if not ((venv[(venv.ventana == "expansiva") & (venv.cuantiles == "cal60") & (venv.modelo == "base")].k_de_3.astype(int) == 0).all()
        and (venv[(venv.ventana == "ultimos120") & (venv.cuantiles == "cal60") & (venv.modelo == "base")].k_de_3.astype(int) == 3).all()):
    raise SystemExit("v11: k of 3 for cal60 Base is no longer 0 (expanding) and 3 (rolling) at every h; revise the text")

# climate within each family (expanding): horizons in which ENSO+climate has a lower Brier and log score
for fam, comp, ref in [("Logit", "logit_enso_clima", "logit_base"), ("Cdf", "cdf_cal60_enso_clima_f1", "cdf_cal60_base_f1")]:
    nb = sum(vmet("expansiva", h, comp) < vmet("expansiva", h, ref) for h in H)
    nl = sum(vmet("expansiva", h, comp, "log_001") < vmet("expansiva", h, ref, "log_001") for h in H)
    mac(f"VOneOneClim{fam}BrierBetter", nb)
    mac(f"VOneOneClim{fam}LogBetter", nl)
for h, k in H.items():
    r = vcon("expansiva", h, "brier", "logit_enso_clima")
    mac(f"VOneOneDClimLogit{k}", num(r.delta))
    mac(f"VOneOneDClimLogitP{k}", num(r.p, 2))
# expanding window: horizons in which each climate logit beats the Base logit in both Brier and log score (the climate rule)
for c, k in [("logit_enso_clima", "Logit"), ("logit_enso", "Enso")]:
    mac(f"VOneOneClim{k}Both", sum(vmet("expansiva", h, c) < vmet("expansiva", h, "logit_base")
                                   and vmet("expansiva", h, c, "log_001") < vmet("expansiva", h, "logit_base", "log_001")
                                   for h in H))
# rolling window: horizons in which the ENSO+climate logit beats the Base logit in both Brier and log score
mac("VOneOneRollClimLogitBoth", sum(vmet("ultimos120", h, "logit_enso_clima") < vmet("ultimos120", h, "logit_base")
                                    and vmet("ultimos120", h, "logit_enso_clima", "log_001") < vmet("ultimos120", h, "logit_base", "log_001")
                                    for h in H))

# rolling window: the ENSO logit, and the horizons at which both climate logits beat Base in both scores
mac("VOneOneRollClimEnsoBoth", sum(vmet("ultimos120", h, "logit_enso") < vmet("ultimos120", h, "logit_base")
                                   and vmet("ultimos120", h, "logit_enso", "log_001") < vmet("ultimos120", h, "logit_base", "log_001")
                                   for h in H))
_hb = [h for h in H if all(vmet("ultimos120", h, c) < vmet("ultimos120", h, "logit_base")
                           and vmet("ultimos120", h, c, "log_001") < vmet("ultimos120", h, "logit_base", "log_001")
                           for c in ("logit_enso", "logit_enso_clima"))]
if len(_hb) != 1 or out[-1] != "\\newcommand{\\VOneOneRollClimEnsoBoth}{1}" or "\\newcommand{\\VOneOneRollClimLogitBoth}{1}" not in out:
    raise SystemExit("v11: the rolling-window horizons where the climate logits beat Base changed; revise the text")
mac("VOneOneRollClimBothH", _hb[0])

# logit vs frequency at h = 12 (nested, descriptive p)
r = vcon("expansiva", 12, "brier", "frecuencia")
mac("VOneOneDFreqTwelve", num(r.delta))
mac("VOneOneDFreqPTwelve", num(r.p, 2))

# CDF (factor 1) minus Base logit at h = 12: Brier and log score, full sample and by episode block
for loss, lk in [("brier", "Brier"), ("log_001", "Log")]:
    r = vcon("expansiva", 12, loss, "cdf_cal60_base_f1")
    mac(f"VOneOneDCdf{lk}Twelve", num(r.delta))
    mac(f"VOneOneDCdf{lk}PTwelve", num(r.p, 2))
    x = vep[(vep.ventana == "expansiva") & (vep.h == 12) & (vep.perdida == loss)
            & (vep.competidor == "cdf_cal60_base_f1") & (vep.referencia == "logit_base")]
    mac(f"VOneOneDCdf{lk}RunTwelve", num(one(x, bloque="racha").diferencial_medio))
    mac(f"VOneOneDCdf{lk}OutTwelve", num(one(x, bloque="total").diferencial_medio_sin_racha_anticipacion))
    mac(f"VOneOneDCdf{lk}DependsTwelve", "yes" if str(one(x, bloque="total").ranking_depende_del_episodio) == "True" else "no")
# log-score difference at h = 12 with the sensitivity clip [0.001, 0.999] (V11_METRICAS; no inference)
mac("VOneOneDCdfLogClipTwelve", num(vmet("expansiva", 12, "cdf_cal60_base_f1", "log_0001")
                                    - vmet("expansiva", 12, "logit_base", "log_0001")))
# own-model bounds of the ENSO+climate logit at h = 12 (cal60 ENSO+climate quantiles; table note)
r = one(venv, ventana="expansiva", h=12, cuantiles="cal60", modelo="enso_clima")
ci("VOneOneEnvECTwelve", r.brier_inf, r.brier_sup)
x = vep[(vep.ventana == "expansiva") & (vep.h == 12) & (vep.bloque == "total")]
if (x.eventos_fuera_de_racha_anticipacion.astype(int) != 0).any():
    raise SystemExit("v11: events outside the main episode at h=12; revise the text")
# the principal episode at h = 12 must be the run already reported in the note (EvTwelveRunStart/End)
_e12 = read("E01_EVENTOS_BASE.csv")
_e12 = _e12[(_e12.tipo == "cal60") & (_e12.h.astype(int) == 12) & (_e12.evento.astype(float) > 0)].t.astype(int)
if (int(x.episodio_inicio.iloc[0]), int(x.episodio_fin.iloc[0])) != (_e12.min(), _e12.max()) or x.episodio_inicio.nunique() != 1:
    raise SystemExit("v11: the h=12 episode differs from the run reported in the note")
mac("VOneOneRunNTwelve", int(one(vep[(vep.ventana == "expansiva") & (vep.h == 12) & (vep.perdida == "brier")
                                     & (vep.competidor == "cdf_cal60_base_f1")], bloque="racha").n))
mac("VOneOneAntN", int(one(vep[(vep.ventana == "expansiva") & (vep.h == 12) & (vep.perdida == "brier")
                               & (vep.competidor == "cdf_cal60_base_f1")], bloque="anticipacion").n))
# CDF minus logit comparisons (all factors and both CDF models) whose log-score ranking depends on the episode
x = vep[(vep.ventana == "expansiva") & (vep.h == 12) & (vep.bloque == "total") & (vep.perdida == "log_001")
        & (vep.referencia == "logit_base") & vep.competidor.str.startswith("cdf_")]
mac("VOneOneLogDepCells", int((x.ranking_depende_del_episodio.astype(str) == "True").sum()))
mac("VOneOneLogCells", len(x))
x = vep[(vep.ventana == "expansiva") & (vep.h == 12) & (vep.bloque == "total") & (vep.perdida == "brier")
        & (vep.referencia == "logit_base") & vep.competidor.str.startswith("cdf_")]
mac("VOneOneBrierDepCells", int((x.ranking_depende_del_episodio.astype(str) == "True").sum()))

# recalibration 2x2 at h = 12 (Base): k of 3 by design, and the size of the recalibrated-logit design.
# The robustness rule compares the three designs on identical origins, those of design (b)
# (muestra == interseccion_b); the rows with muestra == comun are the full-sample continuity rows.
vreci = vrec[vrec.muestra == "interseccion_b"]
for d, dk in [("heredado_logit_crudo_vs_cdf_cal60", "Inh"), ("a_logit_crudo_vs_cdf_sin_cal", "Raw"),
              ("b_logit_recalibrado_vs_cdf_cal60", "Rec")]:
    r = one(vreci, ventana="expansiva", h=12, modelo="base", diseno=d)
    mac(f"VOneOneRecK{dk}", int(r.k_de_3))
    mac(f"VOneOneRecVerdict{dk}", VERD[r.veredicto])
    if dk == "Rec":
        mac("VOneOneRecN", r.n)
        mac("VOneOneRecEv", r.eventos)
# The text describes exactly two model-horizon-window cells whose verdict differs across the three designs
# on identical origins, both at h = 12: expanding ENSO+climate (raw logit dominated by cal60, indeterminate
# against raw quantiles and after recalibrating the logit) and rolling ENSO (raw and recalibrated logit
# dominate cal60, indeterminate against raw quantiles).
_exp = {("expansiva", 12, "enso_clima"): {"heredado_logit_crudo_vs_cdf_cal60": "queda_dominado",
                                          "a_logit_crudo_vs_cdf_sin_cal": "indeterminado",
                                          "b_logit_recalibrado_vs_cdf_cal60": "indeterminado"},
        ("ultimos120", 12, "enso"): {"heredado_logit_crudo_vs_cdf_cal60": "domina",
                                     "a_logit_crudo_vs_cdf_sin_cal": "indeterminado",
                                     "b_logit_recalibrado_vs_cdf_cal60": "domina"}}
nr = vreci[vreci.robusto_a_recalibracion.astype(str) != "True"]
_got = {}
for _r in nr.itertuples():
    _got.setdefault((_r.ventana, int(_r.h), _r.modelo), {})[_r.diseno] = _r.veredicto
if _got != _exp or nr.n.astype(int).nunique() != 1 or nr.eventos.astype(int).nunique() != 1:
    raise SystemExit("v11: the cells whose verdict changes across the recalibration designs differ from the text; revise it")
mac("VOneOneRecExcN", int(nr.n.iloc[0]))
mac("VOneOneRecExcEv", int(nr.eventos.iloc[0]))

# reliability at h = 12 (expanding): the most populated bin of the Base logit and the lowest bin of the CDF
for comp, ck, tr in [("logit_base", "LogitBA", "2"), ("cdf_cal60_base_f1", "CdfBA", "0")]:
    r = one(vrel, ventana="expansiva", h=12, competidor=comp, tramo=int(tr))
    mac(f"VOneOneRel{ck}N", r.n)
    mac(f"VOneOneRel{ck}Lo", num(r.desde, 1))
    mac(f"VOneOneRel{ck}Hi", num(r.hasta, 1))
    mac(f"VOneOneRel{ck}P", num(r.prob_media, 2))
    mac(f"VOneOneRel{ck}F", num(r.frecuencia_observada, 2))

# lambda sensitivity (own intersection): (h, lambda) cells in which a climate logit beats the Base logit in Brier
lb = vlam[vlam.ventana == "expansiva"].copy()
lb["brier"] = lb.brier.astype(float)
cnt = tot = 0
for (h, lam), g in lb.groupby(["h", "lambda"]):
    b = float(g[g.modelo == "base"].brier.iloc[0])
    for mo in ["enso", "enso_clima"]:
        tot += 1
        cnt += float(g[g.modelo == mo].brier.iloc[0]) < b
mac("VOneOneLambdaClimBetter", int(cnt))
mac("VOneOneLambdaCells", tot)
# same count in the rolling window, split by where the cells fall (h of the descriptive both-score difference
# vs the rest, which must all be lambda = 10 at h = 1 or 3 and none at h = 12, as the text says)
lr = vlam[vlam.ventana == "ultimos120"].copy()
lr["brier"] = lr.brier.astype(float)
rcells, rtot = [], 0
for (h, lam), g in lr.groupby(["h", "lambda"]):
    b = float(g[g.modelo == "base"].brier.iloc[0])
    for mo in ["enso", "enso_clima"]:
        rtot += 1
        if float(g[g.modelo == mo].brier.iloc[0]) < b:
            rcells.append((int(h), float(lam), mo))
_at = [c for c in rcells if c[0] == _hb[0]]
_rest = [c for c in rcells if c[0] != _hb[0]]
if not _rest or any(c[1] != 10.0 or c[0] not in (1, 3) for c in _rest) or any(c[0] == 12 for c in rcells):
    raise SystemExit("v11: the rolling-window lambda cells in which climate beats Base moved; revise the text")
mac("VOneOneRollLambdaClimBetter", len(rcells))
mac("VOneOneRollLambdaCells", rtot)
mac("VOneOneRollLambdaClimAtH", len(_at))
mac("VOneOneRollLambdaClimRest", len(_rest))

mac("VOneOneParityChecks", vres["paridad"]["chequeos"])
mac("VOneOneParityFail", vres["paridad"]["FAIL"])
if vres["paridad"]["veredicto"] != "PASS":
    raise SystemExit("v11: parity checks did not pass")

with open(here / "numbers.tex", "w") as f:
    f.write("% Generated by paper/make_numbers.py from results/tables/. Do not edit by hand.\n")
    f.write("\n".join(out) + "\n")
print(f"wrote {len(out)} macros to {here / 'numbers.tex'}")
