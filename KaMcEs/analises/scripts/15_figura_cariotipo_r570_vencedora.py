# -*- coding: utf-8 -*-
"""Cariótipo da R570 com a vencedora de cada janela, sem suavizar.

Mesmo desenho da Figura 21 (13_figura_cariotipo_r570.py), mas com as pinturas da `pintura --modo vencedora
--so-of-sp` do kamces: só S. officinarum e S. spontaneum disputaram cada janela (k = 50, scaled = 500, janelas
de 1 Mb com passo de 1 kb), e cada janela pinta o próprio passo com a vencedora, sem moda.

Entrada: pinturas/R570_vencedora/R570_<cromossomo>_k50_sc500_w1000000_d1000_pintura_vencedora.svg.
A pintura vencedora tem uma barra só, e cada <rect> colorido dela é um trecho (verde = officinarum,
magenta = spontaneum, cinza = empate, branco = janela sem hash, que fica sem cor). Ela não traz o número de
janelas nem os triângulos do tidk: comprimento, centrômero (CentIER) e telômeros saem da pintura moda do mesmo
cromossomo, em pinturas/R570/.

Saídas:
  figuras/figura_r570_cariotipo_vencedora.png
  tabelas/composicao_r570_vencedora.csv   composição de cada cromossomo (% do comprimento)
"""
import csv
import re

from comum import (COR_PARA_ESPECIE, DUAS_ESPECIES, PINTURAS, TABELAS, centromero, comprimento, svgs,
                   telomeros)
from comum_figuras import figura19

PASTA = "R570_vencedora"
CLASSES = DUAS_ESPECIES + ["empate", "sem_hash"]
BARRA = re.compile(r'<rect x="([\d.]+)" y="([\d.]+)" width="60" height="([\d.]+)" fill="(none|rgb\(([\d,]+)\))"')


def nome(arquivo):
    return arquivo.split("_k50")[0].removeprefix("R570_")


def grupo(c):
    return int(re.match(r"Chr(\d+)", c)[1])


def ordem(c):
    """Os simples por letra; os que juntam dois grupos (Chr5_9A) no fim."""
    return "_" in c, c


def rotulo(c):
    return c[3:].replace("_", "/")


def trechos(svg):
    """(classe, início, fim) em fração da barra, na ordem do desenho."""
    rects = [(float(m[1]), float(m[2]), float(m[3]), m[5]) for m in BARRA.finditer(svg)]
    x0, y0, alt, _ = next(r for r in rects if r[3] is None)          # o contorno da barra
    for x, y, h, cor in rects:
        if cor is None or abs(x - x0) > 0.01:
            continue
        classe = "sem_hash" if cor == "255,255,255" else COR_PARA_ESPECIE.get(cor)
        assert classe in CLASSES, (cor, classe)
        yield classe, (y - y0) / alt, (y + h - y0) / alt


faixas, marcas, comp = {}, {}, {}
for arq, s in svgs(PASTA, lambda n: "_sc500_" in n and n.endswith("_pintura_vencedora.svg")):
    c = nome(arq)
    soma, f = dict.fromkeys(CLASSES, 0.0), []
    for classe, a, b in trechos(s):
        soma[classe] += 100 * (b - a)
        if classe != "sem_hash":
            f.append((classe, [(0, a), (0, b), (1, b), (1, a)]))
    assert abs(sum(soma.values()) - 100) < 0.05, (c, soma)
    faixas[c] = f
    moda = (PINTURAS / "R570" / arq.replace("_vencedora", "_moda")).read_text(encoding="utf-8")
    L = comprimento(moda) / 1e6
    cen = centromero(moda)
    marcas[c] = dict(cromossomo=c, comprimento_mb=L, cen_ini=cen[0] if cen else "", cen_fim=cen[1] if cen else "",
                     telomeros_mb=";".join(f"{t:.3f}" for t in telomeros(moda, L)))
    comp[c] = dict(cromossomo=c, grupo=grupo(c), comprimento_mb=f"{L:.3f}", **{e: f"{v:.2f}" for e, v in soma.items()})
print(len(faixas), "cromossomos")

with open(TABELAS / "composicao_r570_vencedora.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, ["cromossomo", "grupo", "comprimento_mb"] + CLASSES)
    w.writeheader()
    w.writerows(comp[c] for c in sorted(comp, key=lambda c: (grupo(c), ordem(c))))

Lt = sum(float(r["comprimento_mb"]) for r in comp.values())
print("total (% do comprimento):",
      {e: round(sum(float(r["comprimento_mb"]) * float(r[e]) for r in comp.values()) / Lt, 2) for e in CLASSES},
      "inteiros:", {e: sum(float(r[e]) >= 99.99 for r in comp.values()) for e in DUAS_ESPECIES})

figura19([], marcas, "20", DUAS_ESPECIES, "figura_r570_cariotipo_vencedora.png", com_empate=True, faixas=faixas,
         bw=20, grupo_de=grupo, ordem_de=ordem, rotulo_de=rotulo)
