# -*- coding: utf-8 -*-
"""Figuras 18 e 19 com a regra de duas espécies (S. spontaneum × S. officinarum).

Figura 18: Chr03_Hap5, recombinante e sem empate nas cinco larguras. Para outro cromossomo:
  python 11_figuras18_19.py Chr06_Hap1
Figura 19: os 105 cromossomos na largura de 20%, com passo de uma janela (a do TCC) e em blocos.
"""
import csv
import gzip
import sys

from comum import DADOS, DUAS_ESPECIES, LARGURA_ADOTADA, TABELAS, area, faixas_passo, svgs
from comum_figuras import figura18, figura19

PASTA = "SP80-3280"
crom = sys.argv[1] if len(sys.argv) > 1 else "Chr03_Hap5"
figura18(PASTA, crom, f"figura18_pinturas_{crom.lower()}.png")

le = lambda n: list(csv.DictReader(open(TABELAS / n, encoding="utf-8")))
seg, marcas = le("segmentos_sp80.csv"), {m["cromossomo"]: m for m in le("marcas_sp80.csv")}
cluster = {r["cromossomo"]: r for r in le("composicao_sp80_passo.csv")}
faixas = {}
for nome, s in svgs(PASTA, lambda n: "_sc500_" in n and n.endswith("_pintura_moda.svg")):
    faixas[nome.split("_k50")[0]] = [(e, p) for w, e, p in faixas_passo(s) if w == LARGURA_ADOTADA]
assert faixas.keys() == marcas.keys() == cluster.keys()

limites = {}
with gzip.open(DADOS / "resumo_44" / "passo1_segmentos.tsv.gz", "rt", encoding="utf-8") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r["conjunto"] == "repetitivo" and r["pct"] == LARGURA_ADOTADA:
            limites.setdefault(r["cromossomo"], []).append((r["rotulo"], int(r["inicio"]) - 1, int(r["fim"]) - 1))

# Na pintura com passo, a borda de um trecho só com empate sai como uma diagonal longa, que não está
# nos dados (o desenho liga os meios de dois trechos vizinhos). Esses cromossomos são redesenhados com
# os limites do resumo do cluster. Em todos, a área de cada espécie tem de bater com a do cluster.
for c, f in faixas.items():
    especies = {e for e, _ in f}
    if "empate" in especies:
        assert especies == {"officinarum", "empate"}, c          # com transição de verdade, precisaria de outro desenho
        L = limites[c][-1][2]
        faixas[c] = [(e, [(0, a / L), (0, b / L), (1, b / L), (1, a / L)]) for e, a, b in limites[c]]
        areas = [area(p) for _, p in faixas[c]]
        print(c, "redesenhado com os limites do cluster")
    else:
        t = [area(p) for _, p in f] + [0.0]                      # cada faixa cobre a anterior
        areas = [x - y for x, y in zip(t, t[1:])]
    soma = dict.fromkeys(DUAS_ESPECIES + ["empate"], 0.0)
    for (e, _), x in zip(faixas[c], areas):
        soma[e] += 100 * x
    assert all(abs(soma[e] - float(cluster[c][e])) < 0.05 for e in soma), (c, soma, cluster[c])

tem_empate = any(e == "empate" for f in faixas.values() for e, _ in f)
figura19(seg, marcas, LARGURA_ADOTADA, DUAS_ESPECIES, f"figura19_cariotipo_w{LARGURA_ADOTADA}_passo.png",
         com_empate=tem_empate, faixas=faixas, bw=20)
figura19(seg, marcas, LARGURA_ADOTADA, DUAS_ESPECIES, f"figura19_cariotipo_w{LARGURA_ADOTADA}_blocos.png", com_empate=True)
