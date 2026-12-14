#!/usr/bin/env python3
"""Draw paper/figures/*.pdf (and fig_wis_h12.png for the README) from results/tables/.

Usage: python3 paper/make_figures.py [tables_dir]
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("pdf")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib import ticker  # noqa: E402

here = Path(__file__).resolve().parent
T = Path(sys.argv[1]) if len(sys.argv) > 1 else here.parent / "results" / "tables"
F = here / "figures"
F.mkdir(exist_ok=True)

# Common style (paper/style/pub.mplstyle): Computer Modern, 9 pt, Okabe-Ito colour-blind-safe palette.
# Figures are drawn at their printed size: FULL is the text width of the note (6.5 in) and HALF the
# width used for single-panel figures; LaTeX includes them without scaling.
plt.style.use(here / "style" / "pub.mplstyle")
plt.rcParams["svg.hashsalt"] = "p12"
BLUE, ORANGE, AQUA = "#0072B2", "#D55E00", "#009E73"
INK, MUTED, GRID = "#1A1A1A", "#666666", "#E6E6E6"
FULL, HALF = 6.5, 4.6
META = {"CreationDate": None, "Creator": None, "Producer": None}


class TypoMinusFormatter(ticker.ScalarFormatter):
    """ScalarFormatter that writes the minus of negative ticks as a mathtext minus ($-$).

    The slide font (cmss10) has no U+2212 glyph, so the Unicode minus prints as a missing glyph and
    the ASCII hyphen is too short; the mathtext minus (stixsans) is a true typographic minus."""

    def __call__(self, x, pos=None):
        s = super().__call__(x, pos)
        return "$-$" + s[1:] if s.startswith("-") else s


def save(fig, name, typo_minus=False, png=None):
    if typo_minus:  # slide figures only: numeric axes get the mathtext minus
        for ax in fig.axes:
            for axis in (ax.xaxis, ax.yaxis):
                if type(axis.get_major_formatter()) is ticker.ScalarFormatter:
                    axis.set_major_formatter(TypoMinusFormatter(useMathText=False))
    fig.savefig(F / name, metadata=META)
    if png:  # PNG copy for the repository README, drawn after the PDF so that the PDF is unchanged;
        # about 1,400 px wide on an opaque white background, without software metadata, and its SHA-256
        # is pinned in figures/<png>.sha256 and checked by build.sh
        fig.savefig(F / png, dpi=300, facecolor="white", bbox_inches="tight", pad_inches=0.08,
                    metadata={"Software": None})
    plt.close(fig)


def read(name):
    return pd.read_csv(T / name, keep_default_na=False)


# (a) LP curves --------------------------------------------------------------
def fig_lp(size, name, compact=False):
    lp = read("LP_CURVAS.csv")
    lp = lp[(lp.variante == "base") & (lp.escala_spei.astype(int) == 6) & (lp.segundo == "")]
    # One name per index in the note, the slides and both figures (the text defines SAE).
    panels = [("ipc15_cuadro_15_frutas_y_verduras_indice", "Fruit and vegetables"),
              ("ipc_bienes_alimenticios", "Food goods"),
              ("ipcsae", "SAE")]
    fig, axes = plt.subplots(1, 3, figsize=size)
    for ax, (res, title) in zip(axes, panels):
        x = lp[lp.resultado == res].copy()
        for c in ["h", "beta_sequia", "inferior", "superior", "supt_inferior", "supt_superior"]:
            x[c] = x[c].astype(float)
        x = x.sort_values("h")
        # Neutral ink: blue/orange are reserved for Base vs ENSO+climate (visual review round 7, V7-02).
        ax.fill_between(x.h, x.supt_inferior, x.supt_superior, color=INK, alpha=0.10, lw=0, label="band for the whole curve (95%)" if compact else "sup-$t$ band (95%)")
        ax.fill_between(x.h, x.inferior, x.superior, color=INK, alpha=0.25, lw=0, label="95% interval at each $h$" if compact else "pointwise 95% CI")
        ax.plot(x.h, x.beta_sequia, color=INK, lw=2, label="estimate")
        ax.axhline(0, color=MUTED, lw=0.8)
        ax.set_title(title)
        ax.set_xticks([0, 2, 4, 6, 8, 10, 12])
        ax.set_xlabel("horizon $h$ (months)")
    axes[0].set_ylabel("$100\\times$ cum. log change" if compact else "$100\\times$ cum. log change, $t-1$ to $t+h$")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="outside upper center", ncol=3)
    save(fig, name, typo_minus=compact)


# (b) WIS h12 by model, original vs cal60 -------------------------------------
def fig_wis_h12(size, name, compact=False, png=None):
    m = read("CAL_METRICAS_CUANTILES_headline_expansiva_cal60.csv")
    m = m[(m.h.astype(int) == 12) & (m.muestra == "toda")]
    order = [("base", "Base"), ("enso", "ENSO"), ("enso_clima", "ENSO+climate"),
             ("climatologia", "Climatology"), ("random_walk", "Random walk")]
    # Colour = model (blue Base, orange ENSO+climate, as in every figure; other models in neutral ink);
    # marker = forecast: hollow circle original, filled circle recalibrated (visual review round 7, V7-02).
    col = {"base": BLUE, "enso_clima": ORANGE}
    fig, ax = plt.subplots(figsize=size)
    for i, (mo, lab) in enumerate(order):
        r = m[m.modelo == mo].iloc[0]
        a, b = float(r.wis_sin_cal), float(r.wis)
        c = col.get(mo, INK)
        ax.plot([a, b], [i, i], color=GRID, lw=2, zorder=1)
        ax.scatter(a, i, s=40, facecolor="white", edgecolor=c, lw=1.5, zorder=2)
        ax.scatter(b, i, s=40, color=c, edgecolor=c, lw=1.5, zorder=3)
    ax.scatter([], [], s=40, facecolor="white", edgecolor=INK, lw=1.5, label="Original")
    ax.scatter([], [], s=40, color=INK, edgecolor=INK, lw=1.5, label="Recalibrated")
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([lab for _, lab in order])
    ax.invert_yaxis()
    ax.set_xlabel("mean WIS, $h=12$" if compact else "mean WIS, headline inflation, $h=12$ (lower is better)")
    ax.grid(axis="y", visible=False)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=1 if compact else 2)
    save(fig, name, typo_minus=compact, png=png)


# (c) E02 components of the WIS change at h12 --------------------------------
def fig_e02_h12(size, name, compact=False):
    d = read("E02_DESCOMPOSICION_MEDIA.csv")
    d = d[d.h.astype(int) == 12]
    # Same component names in the note and the slides, as in the text of the E02 section.
    comps = [("delta_mediana", "median"), ("delta_anchura", "width"),
             ("delta_inferior", "lower\npenalty"), ("delta_superior", "upper\npenalty"), ("delta_wis", "total")]
    if compact:  # slide width: the full two-line labels of the penalties overlap; "pen." is spelled out on the slide
        comps = [(c, lab.replace("penalty", "pen.")) for c, lab in comps]
    fig, ax = plt.subplots(figsize=size)
    w = 0.38
    for j, (mo, lab, col) in enumerate([("base", "Base", BLUE), ("enso_clima", "ENSO+climate", ORANGE)]):
        r = d[d.modelo == mo].iloc[0]
        vals = [float(r[c]) for c, _ in comps]
        xs = [k + (j - 0.5) * (w + 0.02) for k in range(len(comps))]
        ax.bar(xs, vals, width=w, color=col, label=lab, edgecolor="white", linewidth=1)
    ax.axhline(0, color=MUTED, lw=0.8)
    ax.axvline(len(comps) - 1.5, color=GRID, lw=1)
    ax.set_xticks(range(len(comps)))
    ax.set_xticklabels([lab for _, lab in comps])
    ax.set_ylabel("recalibrated $-$ original")
    ax.grid(axis="x", visible=False)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2) if compact else ax.legend(loc="upper left")
    save(fig, name, typo_minus=compact)


# (d) E01 Brier bounds, ENSO+climate minus base ------------------------------
def fig_e01_bounds(size, name, compact=False):
    e = read("E01_COMPARACIONES.csv")
    e = e[(e.modelo == "enso_clima") & (e.muestra == "toda")]
    hs = [1, 3, 6, 12]
    fig, ax = plt.subplots(figsize=size)
    for i, h in enumerate(hs):
        r = e[e.h.astype(int) == h].iloc[0]
        lo, hi, pt = float(r.delta_min), float(r.delta_max), float(r.delta_cola1)
        # Neutral interval and point (blue/orange are reserved for Base vs ENSO+climate; V7-02); one name
        # for the envelope in legend, caption, text and slide (V7-06).
        ax.plot([i, i], [lo, hi], color=MUTED, lw=2.5, solid_capstyle="round",
                label=("worst-case envelope" if compact else "worst-case envelope [min, max]") if i == 0 else None)
        ax.scatter(i, pt, s=40, color=INK, edgecolor="white", lw=1.5, zorder=3,
                   label=("common tail fill-in (factor 1)" if compact else "tail completion, factor 1") if i == 0 else None)
    ax.axhline(0, color=MUTED, lw=0.8)
    ax.set_xticks(range(len(hs)))
    ax.set_xticklabels([f"$h={h}$" for h in hs])
    ax.set_xlim(-0.5, len(hs) - 0.5)
    ax.set_ylabel("Brier: ENSO+climate $-$ Base")
    ax.grid(axis="x", visible=False)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=1 if compact else 2)
    save(fig, name, typo_minus=compact)


# (e) cal60 on Base, h12: change in mean WIS by subsample (slides) ------------
def fig_cal_subsamples(size, name, compact=False):
    c = read("CAL_CONTRASTES_WIS_headline_expansiva_cal60.csv")
    c = c[(c.h.astype(int) == 12) & (c.modelo == "base") & (c.comparacion == "calibrado_menos_original")]
    # cmss10 has no en dash: the dash is set in mathtext (stixsans), as the minus of the slide axes.
    rows = [("toda", "Full sample"), ("2010_2019", "2010$\u2013$19"), ("2020_2022", "2020$\u2013$22"),
            ("2023_2026", "2023$\u2013$26")]
    fig, ax = plt.subplots(figsize=size)
    for i, (s, lab) in enumerate(rows):
        r = c[c.muestra == s].iloc[0]
        ax.plot([float(r.lower), float(r.upper)], [i, i], color=MUTED, lw=2.5, solid_capstyle="round",
                label="95% interval" if i == 0 else None)
        ax.scatter(float(r.delta), i, s=40, color=INK, edgecolor="white", lw=1.5, zorder=3,
                   label="change in mean WIS" if i == 0 else None)
    ax.axvline(0, color=MUTED, lw=0.8)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([lab for _, lab in rows])
    ax.invert_yaxis()
    ax.set_xlabel("recalibrated $-$ original, $h=12$")
    ax.grid(axis="y", visible=False)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=1)
    save(fig, name, typo_minus=compact)


# (f) v1.1.0: reliability of tail probabilities, expanding window ------------------
def fig_v11_reliability(size, name, h=12, compact=False):
    c = read("V11_CONFIABILIDAD.csv")
    c = c[(c.h.astype(int) == h) & (c.ventana == "expansiva") & (c.n.astype(int) > 0)]
    # Blue/orange keep their meaning (Base vs ENSO+climate); the quantile-implied CDF is ink, frequency muted.
    # ENSO+climate is drawn hollow so the Base logit bin it overlaps at h = 12 (0.48/0.09) stays visible; no point moves.
    series = [("logit_base", "logit, Base", BLUE, "o"), ("logit_enso_clima", "logit, ENSO+climate", ORANGE, "s"),
              ("cdf_cal60_base_f1", "three quantiles, Base (factor 1)", INK, "D"),
              ("frecuencia", "historical frequency", MUTED, "^")]
    fig, ax = plt.subplots(figsize=size)
    ax.plot([0, 1], [0, 1], color=MUTED, lw=0.8, ls="--")
    for comp, lab, col, mk in series:
        x = c[c.competidor == comp].sort_values("tramo")
        ax.plot(x.prob_media.astype(float), x.frecuencia_observada.astype(float), color=col, lw=1, alpha=0.6)
        # marker area grows with the number of forecasts in the bin; the legend uses a fixed size
        hollow = comp == "logit_enso_clima"
        ax.scatter(x.prob_media.astype(float), x.frecuencia_observada.astype(float), s=6 + 1.2 * x.n.astype(float),
                   facecolor="none" if hollow else col, marker=mk, edgecolor=col if hollow else "white",
                   lw=1.2 if hollow else 0.8, zorder=4 if hollow else 3, clip_on=False)
        ax.plot([], [], color=col, marker=mk, ls="none", ms=5, mfc="none" if hollow else col, label=lab)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_xlabel(f"mean forecast probability in bin, $h={h}$")
    ax.set_ylabel("observed frequency")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=1 if compact else 2)
    save(fig, name, typo_minus=compact)


# Note: printed size, included unscaled. Slides: drawn at the size they occupy on a 16:9 frame
# (16 cm x 9 cm), so the type stays legible without scaling either.
fig_lp((FULL, 2.5), "fig_lp_curves.pdf")
fig_wis_h12((HALF, 2.4), "fig_wis_h12.pdf", png="fig_wis_h12.png")
fig_e02_h12((HALF, 2.5), "fig_e02_h12.pdf")
fig_e01_bounds((HALF, 2.4), "fig_e01_bounds.pdf")
fig_v11_reliability((HALF, 2.9), "fig_v11_reliability.pdf")
# Slides: sans-serif type (Computer Modern Sans, as Beamer's text) and a larger size.
SLIDE_RC = {"font.family": "sans-serif", "font.sans-serif": ["cmss10", "DejaVu Sans"],
            "mathtext.fontset": "stixsans", "axes.unicode_minus": False, "axes.formatter.use_mathtext": False, "font.size": 10,
            "axes.labelsize": 10, "axes.titlesize": 10, "xtick.labelsize": 9, "ytick.labelsize": 9,
            "legend.fontsize": 9}
with plt.rc_context(SLIDE_RC):
    # Panel titles at 9 pt (at 10 pt "Fruit and vegetables" reaches the panel edge); ticks at 10 pt and a
    # taller figure so the axis numbers stay legible at a distance (visual review round 6, V6-02).
    with plt.rc_context({"axes.titlesize": 9, "xtick.labelsize": 10, "ytick.labelsize": 10}):
        fig_lp((5.4, 2.05), "slides_lp_curves.pdf", compact=True)
    fig_wis_h12((2.8, 2.2), "slides_wis_h12.pdf", compact=True)
    fig_e02_h12((2.8, 2.2), "slides_e02_h12.pdf", compact=True)
    fig_e01_bounds((2.8, 2.2), "slides_e01_bounds.pdf", compact=True)
    fig_cal_subsamples((2.8, 2.2), "slides_cal_subsamples.pdf", compact=True)
    fig_v11_reliability((2.8, 2.4), "slides_v11_reliability.pdf", compact=True)
print(f"wrote figures to {F}")
