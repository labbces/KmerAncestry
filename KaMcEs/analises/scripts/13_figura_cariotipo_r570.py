# -*- coding: utf-8 -*-
"""Cariótipo da R570 com os mesmos parâmetros da Figura 19 (SP80-3280).

k = 50, scaled = 500, janelas de 1 Mb com passo de 1 kb, moda de 20% das janelas, regra de duas espécies
(S. spontaneum × S. officinarum), modo com passo de uma janela, barras de 20 de largura.

Entrada: as pinturas do KaMcEs em pinturas/R570/ (R570_<cromossomo>_k50_sc500_w1000000_d1000_pintura_moda.svg).
Comprimento, centrômero (CentIER) e marcas do tidk saem do próprio SVG, como na SP80-3280.

Saídas:
  figuras/figura_r570_cariotipo_w20_passo.png
  tabelas/composicao_r570_passo.csv   composição de cada cromossomo na largura de 20%, com passo
  tabelas/composicao_r570_grupos.csv  por grupo de homologia e no total

Empate: na pintura com passo, a borda de um trecho só com empate sai como uma diagonal longa (o desenho liga
os meios de dois trechos vizinhos). Na SP80-3280 esses cromossomos foram redesenhados com os limites do resumo
do cluster; aqui o limite é recuperado dos próprios meios: com o primeiro trecho começando em 0, a borda é o
dobro do primeiro meio, e o meio do segundo trecho tem de bater com ela.
"""
import collections
import csv
import re

from comum import DUAS_ESPECIES, LARGURA_ADOTADA, TABELAS, area, centromero, comprimento, faixas_passo, svgs, telomeros
from comum_figuras import figura19

PASTA = "R570"


def nome(arquivo):
    return arquivo.split("_k50")[0].removeprefix("R570_")


def grupo(c):
    return int(re.match(r"Chr(\d+)", c)[1])


def ordem(c):
    """Os simples por letra; os que juntam dois grupos (Chr5_9A) no fim."""
    return "_" in c, c


def rotulo(c):
    return c[3:].replace("_", "/")


def sem_diagonal(c, f):
    """Officinarum + empate com uma transição: refaz as faixas com a borda verdadeira."""
    (e1, p1), (e2, p2) = f
    assert (e1, e2) == ("officinarum", "empate") and len(p2) == 6, (c, f)
    (x0, a), (x1, b) = p2[1], p2[2]
    assert x0 == 1 and x1 == 0, (c, p2)
    borda = 2 * a                                   # meio do 1o trecho = borda / 2
    assert abs((borda + 1) / 2 - b) < 2e-3, (c, borda, b)   # meio do 2o trecho
    ret = lambda y0, y1: [(0, y0), (0, y1), (1, y1), (1, y0)]
    return [("officinarum", ret(0, borda)), ("empate", ret(borda, 1))], [borda, 1 - borda]


faixas, marcas, comp = {}, {}, {}
for arq, s in svgs(PASTA, lambda n: "_sc500_" in n and n.endswith("_pintura_moda.svg")):
    c = nome(arq)
    f = [(e, p) for w, e, p in faixas_passo(s) if w == LARGURA_ADOTADA]
    if "empate" in {e for e, _ in f}:
        f, areas = sem_diagonal(c, f)
        print(c, f"redesenhado: empate nos últimos {100 * areas[1]:.2f}% do cromossomo")
    else:
        t = [area(p) for _, p in f] + [0.0]          # cada faixa cobre a anterior
        areas = [x - y for x, y in zip(t, t[1:])]
    faixas[c] = f
    soma = dict.fromkeys(DUAS_ESPECIES + ["empate"], 0.0)
    for (e, _), x in zip(f, areas):
        soma[e] += 100 * x
    assert abs(sum(soma.values()) - 100) < 0.05, (c, soma)
    L = comprimento(s) / 1e6
    cen = centromero(s)
    tel = telomeros(s, L)
    marcas[c] = dict(cromossomo=c, comprimento_mb=L, cen_ini=cen[0] if cen else "", cen_fim=cen[1] if cen else "",
                     telomeros_mb=";".join(f"{t:.3f}" for t in tel))
    comp[c] = dict(cromossomo=c, grupo=grupo(c), comprimento_mb=f"{L:.3f}", **{e: f"{v:.2f}" for e, v in soma.items()})
print(len(faixas), "cromossomos")

ordenados = sorted(comp, key=lambda c: (grupo(c), ordem(c)))
with open(TABELAS / "composicao_r570_passo.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, ["cromossomo", "grupo", "comprimento_mb"] + DUAS_ESPECIES + ["empate"])
    w.writeheader()
    w.writerows(comp[c] for c in ordenados)

# por grupo e no total, ponderado pelo comprimento
cls = DUAS_ESPECIES + ["empate"]
tot = collections.defaultdict(lambda: dict.fromkeys(cls + ["mb", "n"], 0.0))
for c, r in comp.items():
    L = float(r["comprimento_mb"])
    for g in (f"Chr{grupo(c):02d}", "Total"):
        tot[g]["mb"] += L
        tot[g]["n"] += 1
        for e in cls:
            tot[g][e] += L * float(r[e]) / 100
inteiros = {e: sum(float(r[e]) >= 99.99 for r in comp.values()) for e in DUAS_ESPECIES}
with open(TABELAS / "composicao_r570_grupos.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["grupo", "cromossomos", "comprimento_mb"] + cls)
    for g in sorted(tot, key=lambda g: (g == "Total", g)):
        t = tot[g]
        w.writerow([g, int(t["n"]), f"{t['mb']:.1f}"] + [f"{100 * t[e] / t['mb']:.2f}" for e in cls])
print({g: {e: round(100 * tot[g][e] / tot[g]["mb"], 2) for e in cls} for g in ["Total"]},
      "inteiros:", inteiros, "mistos:", sum(0.01 < float(r["spontaneum"]) < 99.99 for r in comp.values()))

figura19([], marcas, LARGURA_ADOTADA, DUAS_ESPECIES, f"figura_r570_cariotipo_w{LARGURA_ADOTADA}_passo.png",
         com_empate=any(e == "empate" for f in faixas.values() for e, _ in f), faixas=faixas, bw=20,
         grupo_de=grupo, ordem_de=ordem, rotulo_de=rotulo)
