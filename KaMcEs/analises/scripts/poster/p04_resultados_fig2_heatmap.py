# -*- coding: utf-8 -*-
"""Figure 2 do pôster: % de janelas certas no cromossomo 1 (24 x 18 cm).

Linhas: 6 catálogos; colunas: k x scaled; blocos: os 3 parentais.
Escala de cor de 50% (ou menos) a 100%.
"""
from comum_poster import *
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Rectangle, FancyBboxPatch

s = load_summary()
s = s[s.apply(lambda r: r.chromosome == CHR1[r.genome], axis=1)]

cmap = LinearSegmentedColormap.from_list("acc", ["#F3F6FA", "#C9D7EA", "#7FA0CF", "#2A5DA8", "#122E5C"])
VMIN, VMAX = 50, 100
norm = Normalize(VMIN, VMAX, clip=True)
COLS = [(k, sc) for k in (19, 31, 50) for sc in (100, 200, 500)]

W, H = 24, 18
fig = plt.figure(figsize=(cm(W), cm(H)))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(H, 0); ax.axis("off")

x0, cw, kgap, rh = 6.3, 1.82, 0.35, 0.6
def colx(j):
    return x0 + j * cw + (j // 3) * kgap

# column header
top = 0.4
for g, k in enumerate((19, 31, 50)):
    xa, xb = colx(3 * g), colx(3 * g + 2) + cw
    ax.text((xa + xb) / 2, top + 0.35, f"k = {k}", ha="center", va="center", fontsize=15, weight="bold", color=NAVY)
    ax.plot([xa + 0.1, xb - 0.1], [top + 0.8, top + 0.8], color=NAVY, lw=1.5)
for j, (k, sc) in enumerate(COLS):
    ax.text(colx(j) + cw / 2, top + 1.2, str(sc), ha="center", va="center", fontsize=12, color=MUTED)
ax.text(x0 - 0.25, top + 1.2, "scaled", ha="right", va="center", fontsize=12, color=MUTED, style="italic")

y = top + 1.75
for gname in GEN_ORDER:
    ax.text(0.3, y + 0.3, f"{gname}", fontsize=15, weight="bold", color=NAVY, va="center")
    ax.text(0.3 + len(gname) * 0.33 + 0.35, y + 0.3, f"({GEN_SP[gname]})", fontsize=12.5, style="italic",
            color=MUTED, va="center")
    y += 0.65
    g = s[s.genome == gname]
    for i, cat in enumerate(CAT_ORDER):
        yy = y + i * rh
        best = cat == "Uniformized repetitive"
        ax.text(x0 - 0.25, yy + rh / 2, cat, ha="right", va="center", fontsize=12.5,
                color=INK, weight="bold" if best else "normal")
        for j, (k, sc) in enumerate(COLS):
            v = g[(g.catalog == cat) & (g.k == k) & (g.scaled == sc)].accuracy_pct
            v = float(v.iloc[0]) if len(v) else np.nan
            fc = cmap(norm(v)) if np.isfinite(v) else "#FFFFFF"
            ax.add_patch(Rectangle((colx(j) + 0.03, yy + 0.03), cw - 0.06, rh - 0.06, fc=fc, ec="white", lw=0))
            lum = 0.2126 * fc[0] + 0.7152 * fc[1] + 0.0722 * fc[2] if np.isfinite(v) else 1
            ax.text(colx(j) + cw / 2, yy + rh / 2, "–" if not np.isfinite(v) else f"{v:.0f}",
                    ha="center", va="center", fontsize=11.5,
                    color="white" if lum < 0.6 else INK, weight="bold" if best else "normal")
    # highlight best row
    i = CAT_ORDER.index("Uniformized repetitive")
    ax.add_patch(FancyBboxPatch((colx(0) - 0.06, y + i * rh - 0.04), colx(8) + cw - colx(0) + 0.12, rh + 0.08,
                                boxstyle="round,pad=0,rounding_size=0.08", fc="none", ec=ORANGE, lw=2.4, zorder=5))
    y += len(CAT_ORDER) * rh + 0.45

# colour bar
cb_y, cb_x0, cb_w = y + 0.15, colx(0), colx(8) + cw - colx(0)
n = 200
for t in range(n):
    v = VMIN + (VMAX - VMIN) * t / (n - 1)
    ax.add_patch(Rectangle((cb_x0 + cb_w * t / n, cb_y), cb_w / n + 0.01, 0.38, fc=cmap(norm(v)), lw=0))
for v in (50, 60, 70, 80, 90, 100):
    xx = cb_x0 + cb_w * (v - VMIN) / (VMAX - VMIN)
    ax.text(xx, cb_y + 0.75, ("≤ 50" if v == 50 else str(v)), ha="center", va="center", fontsize=11.5, color=MUTED)
ax.text(x0 - 0.25, cb_y + 0.19, "windows correct (%)", ha="right", va="center", fontsize=12.5, color=INK)

save(fig, "fig2_acerto_heatmap")
