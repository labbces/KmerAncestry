# -*- coding: utf-8 -*-
"""Table 1 do pôster: validação em todos os cromossomos, scaled = 500 (23,3 x 15,2 cm).

Por genoma e combinação: acerto médio (amplitude entre cromossomos), margem
mediana (amplitude) e a espécie mais confundida (moda entre cromossomos,
ignorando a própria espécie esperada, que aparece quando só há empates).
"""
from comum_poster import *
from matplotlib.patches import Rectangle

s = load_summary()
s = s[s.scaled == 500]
COLS = [("Uniformized repetitive", 50), ("Normalized exclusive", 31), ("Normalized exclusive", 50)]

def cell(g, cat, k):
    d = s[(s.genome == g) & (s.catalog == cat) & (s.k == k)]
    m = d.margin_median * 100
    conf = d.main_confusion[d.main_confusion != d.expected.iloc[0]].dropna()
    return dict(acc=d.accuracy_pct.mean(), alo=d.accuracy_pct.min(), ahi=d.accuracy_pct.max(),
                mar=m.median(), mlo=m.min(), mhi=m.max(),
                conf=conf.mode().iloc[0] if len(conf) else "—",
                n=d.chromosome.nunique(), win=d.n_windows.sum())

W, H = 23.3, 15.2
fig = plt.figure(figsize=(cm(W), cm(H)))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(H, 0); ax.axis("off")

xg, xm = 0.25, 4.7            # genome, metric label
xs = [11.4, 15.6, 19.8]       # value-column centres
cw = 4.0

def t(x, y, txt, size=13, **kw):
    kw.setdefault("va", "center"); kw.setdefault("color", INK)
    ax.text(x, y, txt, fontsize=size, **kw)

# header
hy = 0.2
ax.add_patch(Rectangle((0, hy), W, 2.0, fc=NAVY, lw=0))
t(xg, hy + 0.95, "Genome", 14, color="white", weight="bold")
t(xm, hy + 0.95, "Metric", 14, color="white", weight="bold")
for x, (cat, k) in zip(xs, COLS):
    t(x, hy + 0.75, cat.replace(" ", "\n"), 12.5, color="white", weight="bold", ha="center",
      linespacing=1.15)
    t(x, hy + 1.55, f"k = {k}", 12.5, color="white", ha="center")
ax.add_patch(Rectangle((xs[0] - cw / 2 + 0.05, hy + 2.0), cw - 0.1, 0.08, fc=ORANGE, lw=0))

ROW = {"acc": 1.25, "mar": 1.05, "conf": 0.75}
y = hy + 2.08
worst_acc, worst_mar = [101] * 3, [99] * 3
for gi, g in enumerate(GEN_ORDER):
    cells = [cell(g, c, k) for c, k in COLS]
    blk = sum(ROW.values()) + 0.2
    if gi % 2 == 1:
        ax.add_patch(Rectangle((0, y), W, blk, fc="#F3F6F4", lw=0))
    t(xg, y + 0.55, g, 14.5, weight="bold", color=NAVY)
    t(xg, y + 1.15, GEN_SP[g], 12, style="italic", color=MUTED)
    t(xg, y + 1.75, f"{cells[0]['n']} chromosomes", 11.5, color=MUTED)
    t(xg, y + 2.25, f"{cells[0]['win'] / 1e6:.1f} M windows", 11.5, color=MUTED)
    yy = y + 0.1
    # accuracy
    t(xm, yy + 0.45, "Windows correct", 12)
    t(xm, yy + 0.92, "mean (range)", 10.5, color=MUTED)
    for j, (x, c) in enumerate(zip(xs, cells)):
        worst_acc[j] = min(worst_acc[j], c["acc"])
        t(x, yy + 0.42, f"{c['acc']:.1f}%", 15, ha="center", weight="bold", color=NAVY if j == 0 else INK)
        t(x, yy + 0.93, f"{c['alo']:.0f}–{c['ahi']:.0f}%", 11, ha="center", color=MUTED)
    yy += ROW["acc"]
    # margin
    t(xm, yy + 0.35, "Separation margin", 12)
    t(xm, yy + 0.8, "median (range)", 10.5, color=MUTED)
    for j, (x, c) in enumerate(zip(xs, cells)):
        worst_mar[j] = min(worst_mar[j], c["mar"])
        t(x, yy + 0.33, f"{c['mar']:.1f}", 14, ha="center", color=NAVY if j == 0 else INK,
          weight="bold" if j == 0 else "normal")
        t(x, yy + 0.8, f"{c['mlo']:.1f} to {c['mhi']:.1f}", 11, ha="center", color=MUTED)
    yy += ROW["mar"]
    # confusion
    t(xm, yy + 0.35, "Most confused with", 12)
    for x, c in zip(xs, cells):
        t(x, yy + 0.35, "—" if c["conf"] == "—" else f"S. {c['conf']}", 12, ha="center", style="italic")
    y += blk

# robustness rows
ax.plot([0, W], [y, y], color=NAVY, lw=1.6)
t(xg, y + 0.5, "Worst genome", 13.5, weight="bold")
t(xm, y + 0.5, "Windows correct", 12)
for j, x in enumerate(xs):
    t(x, y + 0.5, f"{worst_acc[j]:.1f}%", 14.5, ha="center", weight="bold", color=ORANGE if j == 0 else INK)
y += 1.0
t(xm, y + 0.4, "Separation margin", 12)
for j, x in enumerate(xs):
    t(x, y + 0.4, f"{worst_mar[j]:.1f}", 14, ha="center", weight="bold", color=ORANGE if j == 0 else INK)
y += 0.9
ax.plot([0, W], [y, y], color=NAVY, lw=1.6)
t(xg, y + 0.5, "scaled = 500 · statistics across chromosomes · margin: median of C(expected) − C(best competitor), × 100",
  10.5, color=MUTED)
save(fig, "table1_validacao")
