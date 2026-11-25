# -*- coding: utf-8 -*-
"""Workflow dos Métodos do pôster (24 x 30 cm), em 5 passos.

Os parâmetros escritos na figura (k, scaled, janela, passo, coberturas)
vêm do manual do KaMcEs e das anotações de sessão; mude aqui se mudarem.
"""
import numpy as np
from comum_poster import *
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle, Rectangle


OFF, SPO = ORANGE, NAVY  # species colours

W, H = 24, 30  # cm, real size on the poster
fig = plt.figure(figsize=(W / 2.54, H / 2.54))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")


def box(x, y, w, h, fc, ec="none", r=0.2, lw=1.2, z=2):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}",
                                fc=fc, ec=ec, lw=lw, zorder=z))


def t(x, y, s, size=14, **kw):
    kw.setdefault("color", INK)
    kw.setdefault("ha", "left"); kw.setdefault("va", "center")
    ax.text(x, y, s, fontsize=size, zorder=5, **kw)


# ---------- card frames ----------
n, gap, top, bottom = 5, 0.8, H - 0.25, 0.25
ch = (top - bottom - gap * (n - 1)) / n
titles = ["Data selection and collection",
          "Building the k-mer catalogs",
          "Sliding windows along the parental genomes",
          "Similarity curves (rolling median)",
          "Choice of catalog, k and scaled"]
cards = []
for i, title in enumerate(titles):
    y0 = top - (i + 1) * ch - i * gap
    cards.append(y0)
    box(0.25, y0, W - 0.5, ch, "white", ec=LINE, r=0.35, lw=1.5, z=1)
    cx, cy = 1.2, y0 + ch - 0.8
    ax.add_patch(Circle((cx, cy), 0.5, fc=ORANGE if i == n - 1 else NAVY, zorder=3))
    t(cx, cy, str(i + 1), 18, ha="center", weight="bold", color="white")
    t(2.05, cy, title, 19, weight="bold", color=NAVY)
    if i < n - 1:
        ax.add_patch(FancyArrowPatch((W / 2, y0 - 0.05), (W / 2, y0 - gap + 0.05), arrowstyle="-|>",
                                     mutation_scale=22, color=ORANGE, lw=3, zorder=4))

# content area of each card: from y0+0.3 to y0+ch-1.55
def area(i):
    return cards[i] + 0.3, cards[i] + ch - 1.5

# ---------- 1. data ----------
lo, hi = area(0)
# reads panel
box(0.9, lo, 9.6, hi - lo, PALE, ec=LINE, r=0.25)
t(1.3, hi - 0.45, "Sequencing reads", 15, weight="bold")
sp4 = [("S. officinarum", OFF), ("S. spontaneum", SPO), ("S. robustum", SAGE), ("S. barberi", "#9AA4A0")]
for j, (nm, c) in enumerate(sp4):
    x = 1.45 + (j % 2) * 4.6
    yy = hi - 1.2 - (j // 2) * 0.7
    ax.add_patch(Circle((x, yy), 0.17, fc=c, zorder=4))
    t(x + 0.35, yy, nm, 13.5, style="italic")
rng = np.random.default_rng(3)
for r in range(2):
    yy = lo + 0.35 + r * 0.32
    x = 1.3 + rng.uniform(0, 0.6)
    while x < 9.9:
        L = rng.uniform(1.0, 1.8)
        ax.plot([x, min(x + L, 9.9)], [yy, yy], color=SAGE if r % 2 else NAVY, lw=3,
                solid_capstyle="round", zorder=3)
        x += L + rng.uniform(0.25, 0.6)
# genomes panel
gx = 11.2
box(gx, lo, W - gx - 0.9, hi - lo, PALE, ec=LINE, r=0.25)
t(gx + 0.4, hi - 0.45, "Parental genomes", 15, weight="bold")
chips = [("LA Purple", "S. officinarum", OFF), ("NpX", "S. spontaneum", SPO), ("AP85-441", "S. spontaneum", SPO)]
cw = (W - gx - 0.9 - 0.8 - 0.5) / 3
for j, (name, sp, c) in enumerate(chips):
    x = gx + 0.4 + j * (cw + 0.25)
    box(x, lo + 0.3, cw, 1.75, c, r=0.2, z=3)
    t(x + cw / 2, lo + 1.5, name, 14, ha="center", weight="bold", color="white")
    t(x + cw / 2, lo + 0.8, sp, 11.5, ha="center", style="italic", color="white")

# ---------- 2. catalogs ----------
lo, hi = area(1)
t(2.05, hi - 0.15, "FracMinHash sketches (sourmash)  ·  k = 19, 31, 50  ·  scaled = 100, 200, 500", 13, color=SAGE)
gw = (W - 1.8 - 0.5) / 2
ch2 = hi - lo - 0.85
for j, (name, cov, fc) in enumerate([("Uniformized", "76×", NAVY), ("Normalized", "20×", SAGE)]):
    gx0 = 0.9 + j * (gw + 0.5)
    pw = 4.0
    box(gx0, lo, pw, ch2, fc, r=0.25, z=3)
    t(gx0 + pw / 2, lo + ch2 / 2 + 0.38, name, 16, ha="center", weight="bold", color="white")
    t(gx0 + pw / 2, lo + ch2 / 2 - 0.42, f"coverage {cov}", 13, ha="center", color="white")
    cx0 = gx0 + pw + 0.8
    cwid = gw - pw - 0.8
    sh = (ch2 - 0.2) / 2
    for q, (sub, desc, sfc, stc) in enumerate([("Repetitive", "abundance > 100", SAGE_BG, INK),
                                              ("Exclusive", "species-specific", ORANGE, "white")]):
        y = lo + ch2 - (q + 1) * sh - q * 0.2
        box(cx0, y, cwid, sh, sfc, r=0.2, z=3)
        t(cx0 + 0.3, y + sh / 2 + 0.22, sub, 14, weight="bold", color=stc)
        t(cx0 + 0.3, y + sh / 2 - 0.3, desc, 11.5, color=stc)
        ax.add_patch(FancyArrowPatch((gx0 + pw + 0.05, lo + ch2 / 2), (cx0 - 0.05, y + sh / 2),
                                     arrowstyle="-|>", mutation_scale=12, color=fc, lw=1.6, zorder=4))

# ---------- 3. sliding windows ----------
lo, hi = area(2)
bx0, bx1 = 1.2, 14.6
by = lo + 0.65
ax.add_patch(FancyBboxPatch((bx0, by), bx1 - bx0, 0.55, boxstyle="round,pad=0,rounding_size=0.27",
                            fc=SAGE_BG, ec=SAGE, lw=1.2, zorder=3))
t(bx0, by - 0.4, "chromosome (LA Purple · NpX · AP85-441)", 12, color=SAGE)
wx, ww, st = 4.6, 5.0, 1.1
for k in range(3):
    x = wx + k * st
    y = by + 1.25 + k * 0.5
    c = [NAVY, SAGE, ORANGE][k]
    ax.plot([x, x, x + ww, x + ww], [by + 0.6, y, y, by + 0.6], color=c, lw=2.2, zorder=4,
            solid_joinstyle="miter")
t(wx + 2 * st + ww / 2, by + 1.25 + 2 * 0.5 + 0.4, "window W = 1 Mb", 13.5, ha="center", weight="bold", color=ORANGE)
ax.add_patch(FancyArrowPatch((wx, by + 0.85), (wx + st, by + 0.85), arrowstyle="-|>",
                             mutation_scale=12, color=INK, lw=1.4, zorder=5))
t(wx - 0.2, by + 0.85, "step = 1 kb", 12.5, ha="right")
# containment box
fx = 15.4
box(fx, lo, W - fx - 0.9, hi - lo, ORANGE_BG, ec=ORANGE, r=0.25, lw=1.5)
fm = fx + (W - fx - 0.9) / 2
t(fm, hi - 0.5, "Containment", 15, ha="center", weight="bold", color=NAVY)
t(fm, lo + (hi - lo) / 2 - 0.05, r"$C = \dfrac{|W \cap R|}{|W|}$", 20, ha="center", color=NAVY)
t(fm, lo + 0.4, "W: window k-mers · R: catalog", 11.5, ha="center")

# ---------- 4. curves ----------
lo, hi = area(3)
px0, px1, py0, py1 = 1.9, 15.0, lo + 0.6, hi - 0.1
ax.plot([px0, px0, px1], [py1, py0, py0], color=INK, lw=1.5, zorder=4)
t((px0 + px1) / 2, lo + 0.2, "position along the chromosome", 12, ha="center", color=SAGE)
t(px0 - 0.4, (py0 + py1) / 2, "C", 14, ha="center", weight="bold", style="italic")
xs = np.linspace(px0 + 0.1, px1 - 0.1, 300)
u = (xs - xs[0]) / (xs[-1] - xs[0])
hgt = py1 - py0
curves = [(0.70 + 0.07 * np.sin(u * 9) + 0.04 * np.sin(u * 23), OFF),
          (0.30 + 0.06 * np.sin(u * 7 + 1) + 0.04 * np.sin(u * 19), SPO)]
for m, c in curves:
    yb = py0 + hgt * m
    ax.fill_between(xs, yb - hgt * 0.09, yb + hgt * 0.09, color=c, alpha=0.2, lw=0, zorder=3)
    ax.plot(xs, yb, color=c, lw=2.6, zorder=4)
lx = 16.0
for j, (lab, c) in enumerate([("S. officinarum catalog", OFF), ("S. spontaneum catalog", SPO)]):
    yy = hi - 0.4 - j * 0.75
    ax.plot([lx, lx + 0.9], [yy, yy], color=c, lw=3, zorder=4)
    t(lx + 1.15, yy, lab, 12.5, style="italic")
yy = hi - 0.4 - 2 * 0.75 - 0.15
ax.add_patch(Rectangle((lx, yy - 0.2), 0.9, 0.4, fc=SAGE, alpha=0.25, zorder=4))
ax.plot([lx, lx + 0.9], [yy, yy], color=SAGE, lw=2, zorder=4)
t(lx + 1.15, yy + 0.05, "1 Mb rolling median\n(band: p25–p75)", 12, linespacing=1.2)

# ---------- 5. catalog choice ----------
lo, hi = area(4)
mw, mh = 4.3, 0.78
for j, (name, fc, tc) in enumerate([("6 catalog types", NAVY, "white"), ("k = 19, 31, 50", SAGE, "white"),
                                    ("scaled 100, 200, 500", SAGE_BG, INK)]):
    y = hi - 0.35 - (j + 1) * mh - j * 0.22
    box(0.9, y, mw, mh, fc, r=0.15, z=3)
    t(0.9 + mw / 2, y + mh / 2, name, 12, ha="center", weight="bold", color=tc)
    ax.add_patch(FancyArrowPatch((0.9 + mw + 0.05, y + mh / 2), (6.2, lo + (hi - lo) / 2 - 0.15),
                                 arrowstyle="-", color=LINE, lw=1.6, zorder=2))
sx = 6.2
box(sx, lo + 0.2, W - sx - 0.9, hi - lo - 0.4, ORANGE_BG, ec=ORANGE, r=0.25, lw=1.5)
t(sx + 0.5, hi - 0.75, "Choose the catalog, k and scaled that best recover", 14.5, weight="bold", color=NAVY)
t(sx + 0.5, hi - 1.4, "the known ancestry of the parents:", 14.5, weight="bold", color=NAVY)
for yy, name, sp, c in [(lo + 1.15, "LA Purple", "S. officinarum", OFF),
                         (lo + 0.55, "NpX, AP85-441", "S. spontaneum", SPO)]:
    t(sx + 0.5, yy, name, 13.5, weight="bold")
    t(sx + 4.3, yy + 0.04, "→", 17, weight="bold")
    t(sx + 5.1, yy, sp, 13.5, style="italic", color=c, weight="bold")

save(fig, "workflow_figure")
