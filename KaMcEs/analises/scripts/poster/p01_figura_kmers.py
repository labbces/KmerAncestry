# -*- coding: utf-8 -*-
"""Figura conceitual de k-mers (Introdução do pôster, 26 x 8,6 cm).

Janela de k = 4 deslizando em ATGCATGCA e contagem dos k-mers.
"""
from comum_poster import *
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch



seq = "ATGCATGCA"
k = 4
kmers = [seq[i:i + k] for i in range(len(seq) - k + 1)]
style = {  # face, text
    "ATGC": (ORANGE, "white"),
    "TGCA": (NAVY, "white"),
    "GCAT": (SAGE, "white"),
    "CATG": (SAGE_BG, INK),
}

W, H = 26, 8.6  # cm
fig = plt.figure(figsize=(W / 2.54, H / 2.54))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")

def box(x, y, w, h, fc, ec="none", r=0.12, lw=1.2, z=2):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}",
                                fc=fc, ec=ec, lw=lw, zorder=z))

# ---------- Left: sliding window ----------
bw, gap = 1.12, 0.1
x0 = 3.0
seq_y, bh = 6.75, 0.95
ax.text(0.45, seq_y + bh / 2, "Sequence", ha="left", va="center", fontsize=11, weight="bold", color=INK)
for i, b in enumerate(seq):
    x = x0 + i * (bw + gap)
    box(x, seq_y, bw, bh, NAVY)
    ax.text(x + bw / 2, seq_y + bh / 2, b, ha="center", va="center", fontsize=16, weight="bold", color="white")
    ax.text(x + bw / 2, seq_y + bh + 0.28, str(i + 1), ha="center", va="center", fontsize=8, color=SAGE)

row_h, row_gap = 0.72, 0.13
top = seq_y - 0.35
for j, km in enumerate(kmers):
    y = top - (j + 1) * row_h - j * row_gap
    x = x0 + j * (bw + gap)
    fc, tc = style[km]
    box(x, y, k * bw + (k - 1) * gap, row_h, fc, r=0.18)
    for t, b in enumerate(km):
        ax.text(x + t * (bw + gap) + bw / 2, y + row_h / 2, b, ha="center", va="center",
                fontsize=13, weight="bold", color=tc)
    ax.text(0.45, y + row_h / 2, f"k-mer {j + 1}", ha="left", va="center", fontsize=10, color=SAGE)

# slide arrow
yarr = top - len(kmers) * (row_h + row_gap) - 0.05
xa0 = x0 + 0.2
xa1 = x0 + (len(seq)) * (bw + gap) - 0.3
ax.add_patch(FancyArrowPatch((xa0, yarr), (xa1, yarr), arrowstyle="-|>", mutation_scale=14,
                             color=ORANGE, lw=1.8, zorder=3))
ax.text((xa0 + xa1) / 2, yarr - 0.32, "window of size k = 4 slides 1 base at a time",
        ha="center", va="center", fontsize=10, color=INK, style="italic")

# ---------- Right: counting ----------
rx = 15.6
box(rx, 0.35, W - rx - 0.35, H - 0.7, PALE, ec=SAGE_BG, r=0.25, lw=1.2, z=1)
ax.text(rx + 0.45, H - 0.95, "Count each k-mer", ha="left", va="center", fontsize=13, weight="bold", color=NAVY)

counts = {}
for km in kmers:
    counts[km] = counts.get(km, 0) + 1
order = sorted(counts, key=lambda s: (-counts[s], kmers.index(s)))
cy = H - 2.05
unit = 2.1
for km in order:
    fc, tc = style[km]
    box(rx + 0.45, cy - 0.33, 2.55, 0.66, fc, r=0.15)
    ax.text(rx + 0.45 + 1.275, cy, km, ha="center", va="center", fontsize=12, weight="bold", color=tc)
    box(rx + 3.25, cy - 0.22, unit * counts[km], 0.44, ORANGE if counts[km] > 1 else SAGE_BG, r=0.1)
    ax.text(rx + 3.25 + unit * counts[km] + 0.25, cy, f"× {counts[km]}", ha="left", va="center",
            fontsize=12, weight="bold", color=INK)
    cy -= 1.08

# formula strip
fy = 0.75
box(rx + 0.45, fy, W - rx - 1.25, 1.15, ORANGE_BG, ec=ORANGE, r=0.2, lw=1.2)
ax.text(rx + 0.45 + (W - rx - 1.25) / 2, fy + 0.78,
        "L − k + 1 = 9 − 4 + 1 = 6 k-mers  (4 distinct)",
        ha="center", va="center", fontsize=10.5, weight="bold", color=NAVY)
ax.text(rx + 0.45 + (W - rx - 1.25) / 2, fy + 0.33,
        "Possible 4-mers: 4⁴ = 256", ha="center", va="center", fontsize=9.5, color=INK)

save(fig, "kmer_figure", dpi=600)
