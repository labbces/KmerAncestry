# -*- coding: utf-8 -*-
"""Figure 3 do pôster: margem de separação em função de k, cromossomo 1 (24 x 18 cm).

Margem = mediana, entre janelas, de C(esperada) - C(melhor concorrente), x 100.
Pontos: média dos três scaled; barras: amplitude entre scaled.
"""
from comum_poster import *
import numpy as np
from matplotlib.lines import Line2D

s = load_summary()
s = s[s.apply(lambda r: r.chromosome == CHR1[r.genome], axis=1)].copy()
s["margin_pct"] = s.margin_median * 100   # containment points ×100

SUB_COL = {"": "#2A5DA8", "repetitive": "#E8711F", "exclusive": "#2FB59B"}
def parts(cat):
    b, *rest = cat.split(" ")
    return b, (rest[0] if rest else "")

fig, axs = plt.subplots(1, 3, figsize=(cm(24), cm(18)), sharey=True)
fig.subplots_adjust(left=0.11, right=0.985, top=0.86, bottom=0.29, wspace=0.12)
KS = [19, 31, 50]
for ax, gname in zip(axs, GEN_ORDER):
    g = s[s.genome == gname]
    ax.axhline(0, color="#8A948C", lw=1.2, zorder=1)
    for cat in CAT_ORDER:
        base, sub = parts(cat)
        d = g[g.catalog == cat].groupby("k").margin_pct.agg(["mean", "min", "max"]).reindex(KS)
        best = cat == "Uniformized repetitive"
        col = SUB_COL[sub]
        ls = "-" if base == "Uniformized" else (0, (4, 2.5))
        ax.plot(KS, d["mean"], color=col, ls=ls, lw=3.2 if best else 1.9, zorder=4 if best else 3,
                solid_capstyle="round")
        ax.vlines(KS, d["min"], d["max"], color=col, lw=6 if best else 4, alpha=0.35, zorder=2)
        ax.scatter(KS, d["mean"], s=70 if best else 40, color=col,
                   marker="o" if base == "Uniformized" else "s",
                   edgecolor="white", linewidth=1.6, zorder=5 if best else 4)
    ax.set_title(gname, fontsize=16, weight="bold", color=NAVY, pad=26)
    ax.text(0.5, 1.03, GEN_SP[gname], transform=ax.transAxes, ha="center", fontsize=12.5,
            style="italic", color=MUTED)
    ax.set_xticks(KS); ax.set_xlim(14, 55)
    ax.tick_params(labelsize=13, length=0, pad=6)
    ax.grid(axis="y", color=GRID, lw=0.8); ax.set_axisbelow(True)
    ax.set_xlabel("k", fontsize=15, style="italic")
axs[0].set_ylabel("Separation margin\n(containment × 100)", fontsize=14.5, labelpad=8)
axs[2].text(54.5, -0.2, "no separation", fontsize=11, color=MUTED, va="top", ha="right")

# legend
handles, labels = [], []
for cat in CAT_ORDER:
    base, sub = parts(cat)
    best = cat == "Uniformized repetitive"
    handles.append(Line2D([0], [0], color=SUB_COL[sub], lw=3.2 if best else 2,
                          ls="-" if base == "Uniformized" else (0, (4, 2.5)),
                          marker="o" if base == "Uniformized" else "s", markersize=8 if best else 6.5,
                          markeredgecolor="white"))
    labels.append(cat)
leg = fig.legend(handles, labels, loc="lower center", ncol=2, frameon=False, fontsize=12.5,
                 bbox_to_anchor=(0.54, 0.055), columnspacing=2.2, handlelength=3.2, order=None) \
    if False else fig.legend([handles[i] for i in (0, 3, 1, 4, 2, 5)],
                             [labels[i] for i in (0, 3, 1, 4, 2, 5)],
                             loc="lower center", ncol=3, frameon=False, fontsize=12,
                             bbox_to_anchor=(0.54, 0.085), columnspacing=1.6, handlelength=3.0)
for t in leg.get_texts():
    if t.get_text() == "Uniformized repetitive":
        t.set_fontweight("bold")
fig.text(0.11, 0.015, "Chromosome 1 · margin: median over windows of C(expected) − C(best competitor)\n"
         "points: mean over scaled 100, 200, 500; bars (mostly hidden by points): range over scaled",
         fontsize=10.5, color=MUTED, linespacing=1.35)
save(fig, "fig3_margem_k")
