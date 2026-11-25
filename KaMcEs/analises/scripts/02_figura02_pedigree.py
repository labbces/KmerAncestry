# -*- coding: utf-8 -*-
"""Figura 2: pedigree da SP80-3280, redesenhado da figura original e traduzido.

Os cruzamentos estão em pedigree_dados.py. A posição dos nós vem do Graphviz
(dados/pedigree/layout.svg, já calculado). Para recalcular depois de mudar um
cruzamento:

    python 02_figura02_pedigree.py --dot
    dot -Tsvg ../dados/pedigree/pedigree.dot -o ../dados/pedigree/layout.svg
"""
import collections
import html
import re
import sys

import pymupdf as fitz

from comum import DADOS, FIGURAS
from pedigree_dados import ARESTAS, ROT, TIPO

PASTA = DADOS / "pedigree"


def escreve_dot():
    o = ["digraph G {", "rankdir=BT; nodesep=0.15; ranksep=0.72; splines=true;",
         'node [shape=box, fixedsize=true, height=0.56, label=""]; edge [arrowsize=0.7];']
    for n in TIPO:
        w = (1.9 if n == "SP80-3280" else 1.42 if n.startswith("POLY") else 1.28 if n == "BANDJARMASIN HITAM"
             else 1.2 if n in ("WHITE TRANSPARENT", "SP71-1088") else 1.08)
        o.append(f'"{n}" [width={w}];')
    o += [f'"{g}" -> "{f}";' for g, f in ARESTAS] + ["}"]
    (PASTA / "pedigree.dot").write_text("\n".join(o), encoding="utf-8")


if "--dot" in sys.argv:
    escreve_dot()
    sys.exit("dados/pedigree/pedigree.dot escrito")

svg = (PASTA / "layout.svg").read_text(encoding="utf-8")
VW, VH = map(float, re.search(r'viewBox="[\d.\-]+ [\d.\-]+ ([\d.\-]+) ([\d.\-]+)"', svg, re.I).groups())
TX, TY = map(float, re.search(r"translate\(([\d.\-]+)[ ,]+([\d.\-]+)\)", svg).groups())
nos, setas = {}, []
for g in re.finditer(r'<g id="[^"]*" class="(node|edge)">\s*<title>(.*?)</title>(.*?)</g>', svg, re.S):
    t, corpo = html.unescape(g[2]), g[3]
    pontos = re.search(r'points="([^"]+)"', corpo)[1]
    if g[1] == "node":
        xs, ys = zip(*(map(float, p.split(",")) for p in pontos.split()))
        nos[t] = (min(xs) + TX, min(ys) + TY, max(xs) + TX, max(ys) + TY)
    else:
        setas.append((*t.split("->"), re.search(r' d="([^"]+)"', corpo)[1], pontos))
assert collections.Counter(s[:2] for s in setas) == collections.Counter(ARESTAS), "layout.svg não corresponde aos cruzamentos"
assert set(nos) == set(TIPO)

PALETAS = {
    "original": dict(officinarum="#7BAAD3", spontaneum="#D0687E", barberi="#FDC280", robustum="#FDE57F",
                     melhoramento="#CFE9BC", natural="#679E86", alvo="#4D4D4D"),
    "cores_das_pinturas": dict(officinarum="#6BCA70", spontaneum="#C66BBF", barberi="#BE4743", robustum="#0059A0",
                               melhoramento="#ECECEC", natural="#A9A9A9", alvo="#333333")}
LEGENDA = [("officinarum", "Saccharum officinarum", True), ("spontaneum", "S. spontaneum", True), ("barberi", "S. barberi", True),
           ("robustum", "S. robustum", True), ("melhoramento", "Híbrido de melhoramento", False), ("natural", "Híbrido natural", False)]


def canais(c):
    return [int(c[i:i + 2], 16) for i in (1, 3, 5)]


def escurece(c):
    return "#%02X%02X%02X" % tuple(int(v * 0.62) for v in canais(c))


def luminancia(c):
    return sum(p * v / 255 for p, v in zip((.2126, .7152, .0722), canais(c)))


def desenha(nome, P):
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{VW:.0f}" height="{VH:.0f}" viewBox="0 0 {VW:.2f} {VH:.2f}"><rect width="{VW}" height="{VH}" fill="white"/>']
    k = 0
    for a, b, d, p in setas:
        dx = 0
        if (a, b) == ("POJ213", "CP726"):       # POJ213 entra duas vezes: separa as duas setas
            dx, k = (-9, 9)[k], k + 1
        o.append(f'<g transform="translate({TX + dx},{TY})"><path d="{d}" fill="none" stroke="#6B6B6B" stroke-width="1.3"/><polygon points="{p}" fill="#3A3A3A" stroke="#3A3A3A"/></g>')
    for n, (x0, y0, x1, y1) in nos.items():
        t = TIPO[n]
        c, frente = P[t], "#FFFFFF" if luminancia(P[t]) < .4 else "#111111"
        o.append(f'<rect x="{x0:.1f}" y="{y0:.1f}" width="{x1 - x0:.1f}" height="{y1 - y0:.1f}" rx="9" fill="{c}" stroke="{escurece(c)}" stroke-width="1.3"/>')
        ls = ROT.get(n, n).split("\n")
        fs = 19 if t == "alvo" else 14.5 if len(ls) == 1 else 12.5 if max(map(len, ls)) > 11 else 13.5
        peso = ' font-weight="bold"' if t == "alvo" else ""
        for i, l in enumerate(ls):
            y = (y0 + y1) / 2 + fs * .36 + (i - (len(ls) - 1) / 2) * fs * 1.05
            o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{y:.1f}" text-anchor="middle" font-family="Helvetica" font-size="{fs}"{peso} fill="{frente}">{l}</text>')
    y = 30
    for chave, rot, it in LEGENDA:
        estilo = ' font-style="italic"' if it else ""
        o.append(f'<rect x="30" y="{y}" width="34" height="22" rx="6" fill="{P[chave]}" stroke="{escurece(P[chave])}" stroke-width="1.3"/>')
        o.append(f'<text x="76" y="{y + 17}" font-family="Helvetica" font-size="18"{estilo} fill="#111">{rot}</text>')
        y += 36
    s = "\n".join(o + ["</svg>"])
    (FIGURAS / f"figura02_pedigree_{nome}.svg").write_text(s, encoding="utf-8")
    doc = fitz.open(stream=s.encode("utf-8"), filetype="svg")
    z = 3000 / doc[0].rect.width
    doc[0].get_pixmap(matrix=fitz.Matrix(z, z), alpha=False).save(str(FIGURAS / f"figura02_pedigree_{nome}.png"))
    print(f"figura02_pedigree_{nome}")


for nome, P in PALETAS.items():
    desenha(nome, P)
