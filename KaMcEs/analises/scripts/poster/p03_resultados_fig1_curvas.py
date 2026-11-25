# -*- coding: utf-8 -*-
"""Figure 1 do pôster: curvas de contenção no cromossomo 1 do NpX (24 x 18 cm).

Mesmo k = 50 e scaled = 500; só muda o catálogo: (A) exclusivos uniformizados,
(B) repetitivos uniformizados. Desenha o primeiro homólogo (CM039579.1); o acerto
escrito no painel junta os 4 homólogos do Chr01.
Entrada: dados/resumo_validacao/npx/curves_fig14.tsv.gz e os summary.tsv.
"""
from comum_poster import *
import numpy as np

c = pd.read_csv(VALID / "npx" / "curves_fig14.tsv.gz", sep="\t")
s = load_summary()
REC, K, SC = "CM039579.1", 50, 500
c = c[(c.chromosome == "Chr01") & (c.k == K) & (c.scaled == SC) & (c.rec == REC)]

panels = [("Uniformized exclusive", "A", "Poor separation"),
          ("Uniformized repetitive", "B", "Clear separation")]

fig = plt.figure(figsize=(cm(24), cm(18)))
axs = [fig.add_axes([0.105, 0.585, 0.75, 0.30]), fig.add_axes([0.105, 0.135, 0.75, 0.30])]

for ax, (cat, letter, verdict) in zip(axs, panels):
    d = c[c.catalog == cat]
    acc = s[(s.genome == "NpX") & (s.chromosome == "Chr01") & (s.catalog == cat) &
            (s.k == K) & (s.scaled == SC)].accuracy_pct.iloc[0]
    ends = []
    for sp in SP_ORDER[::-1]:
        e = d[d.species == sp].sort_values("pos")
        x = e.pos / 1e6
        col = SP_COL[sp]
        main = sp in ("spontaneum", "officinarum")
        ax.fill_between(x, e.p25, e.p75, color=col, alpha=0.16 if main else 0.10, lw=0, zorder=1)
        ax.plot(x, e.med, color=col, lw=2.2 if sp == "spontaneum" else 1.6, zorder=3 if sp == "spontaneum" else 2)
        ends.append((sp, e.med.iloc[-40:].median()))
    ymax = d.p75.quantile(0.995) * 1.08
    ymin = 0 if letter == 'A' else np.floor(d.p25.quantile(0.002) * 20) / 20
    ax.set_ylim(ymin, ymax)
    ax.set_xlim(0, c.pos.max() / 1e6 + 0.5)
    ax.grid(axis="y", color=GRID, lw=0.8); ax.set_axisbelow(True)
    ax.tick_params(labelsize=13, length=0, pad=5)
    ax.set_ylabel("Containment", fontsize=15, labelpad=8)
    ax.text(0, 1.08, f"{letter}  {cat}", transform=ax.transAxes, fontsize=17, weight="bold",
            color=NAVY, va="bottom")
    ax.text(1.0, 1.08, f"{verdict} · {acc:.0f}% of windows correct", transform=ax.transAxes,
            fontsize=14, color=ORANGE if letter == "B" else MUTED, weight="bold", ha="right", va="bottom")
    # direct labels, de-collided
    ends.sort(key=lambda t: t[1])
    ys, mind = [], (ymax - ymin) * 0.11
    for sp, y in ends:
        y = max(y, (ys[-1] + mind) if ys else y)
        ys.append(y)
    for (sp, _), y in zip(ends, ys):
        ax.text(1.012, (y - ymin) / (ymax - ymin), f"S. {sp}", transform=ax.transAxes, fontsize=12.5,
                color=INK, style="italic", va="center",
                weight="bold" if sp == "spontaneum" else "normal")
        ax.plot([1.0, 1.008], [(y - ymin) / (ymax - ymin)] * 2, transform=ax.transAxes, color=SP_COL[sp],
                lw=3, clip_on=False, solid_capstyle="butt")

axs[1].set_xlabel("Position along NpX chromosome 1 (Mb)", fontsize=15, labelpad=6)
fig.text(0.105, 0.035, f"NpX (S. spontaneum) · k = {K}, scaled = {SC} · line: 1 Mb rolling median · band: p25–p75",
         fontsize=12, color=MUTED)
save(fig, "fig1_curvas_npx")
