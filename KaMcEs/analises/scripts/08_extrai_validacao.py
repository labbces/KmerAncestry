# -*- coding: utf-8 -*-
"""Extrai das pinturas de validação (SVG) a fração de cada espécie por registro.

Saídas (tabelas/):
  pinturas_validacao.csv      fração por espécie em cada registro de validação (sem passo)
  pinturas_validacao_passo.csv  o mesmo no modo com passo de uma janela (k = 50, scaled = 500)

No modo sem passo, os blocos são retângulos e a leitura é exata. No modo com
passo, cada ponto da barra é dividido na largura pela proporção das espécies,
então a fração é medida pela área de cada cor na imagem (aproximada).
"""
import csv
import re

import numpy as np
import pymupdf as fitz

from comum import ALT, CORES_RGB, DX, ESPECIES, LARGURAS, TABELAS, X0, Y0, blocos, comprimento, svgs


def grava(nome, linhas):
    with open(TABELAS / nome, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, linhas[0].keys())
        w.writeheader()
        w.writerows(linhas)
    print(nome, len(linhas), "linhas")


# ------------------------------------------------------------- validação
GENOMA = {"AP85": "AP85-441", "of": "LA Purple", "sp": "NpX"}
ESPERADA = {"LA Purple": "officinarum", "NpX": "spontaneum", "AP85-441": "spontaneum"}


def info(nome):
    g = GENOMA[nome.split("_")[0]]
    m = re.search(r"_k(\d+)_sc(\d+)_", nome)
    reg = nome.split("_k")[0]
    return g, reg, int(re.search(r"Chr(\d+)", reg)[1]), m[1], m[2]


lin = []
for nome, s in svgs("validacao", lambda n: n.endswith("_sem_passo.svg")):
    g, reg, grupo, k, sc = info(nome)
    fr = {w: dict.fromkeys(ESPECIES, 0.0) for w in LARGURAS}
    for w, sp, ini, fim in blocos(s):
        fr[w][sp] += fim - ini
    for w in LARGURAS:
        t = sum(fr[w].values())
        lin.append(dict(genoma=g, registro=reg, grupo=grupo, k=k, scaled=sc, largura=w, comprimento=comprimento(s),
                        acerto=fr[w][ESPERADA[g]] / t, **{e: fr[w][e] / t for e in ESPECIES}))
grava("pinturas_validacao.csv", lin)

lin = []
for nome, s in svgs("validacao", lambda n: "_k50_sc500_" in n and n.endswith("_pintura_moda.svg")):
    g, reg, grupo, k, sc = info(nome)
    ox, oy = map(float, re.search(r'<g transform="translate\(([\d.]+),([\d.]+)\)"', s).groups())
    pix = fitz.open(stream=s.encode("utf-8"), filetype="svg")[0].get_pixmap(alpha=False)
    img = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, 3).astype(int)
    for i, w in enumerate(LARGURAS):
        barra = img[int(oy + Y0 + 2):int(oy + Y0 + ALT - 2), int(ox + X0 + DX * i + 3):int(ox + X0 + DX * i + 57)].reshape(-1, 3)
        n = {e: int(np.all(np.abs(barra - CORES_RGB[e]) <= 12, axis=1).sum()) for e in ESPECIES}
        t = sum(n.values())
        lin.append(dict(genoma=g, registro=reg, grupo=grupo, k=k, scaled=sc, largura=w, comprimento=comprimento(s),
                        acerto=n[ESPERADA[g]] / t, **{e: n[e] / t for e in ESPECIES}))
grava("pinturas_validacao_passo.csv", lin)
