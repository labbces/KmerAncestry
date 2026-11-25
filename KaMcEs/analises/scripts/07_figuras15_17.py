# -*- coding: utf-8 -*-
"""Figuras 15 a 17: recortes das grades de índices (os gráficos são os originais).

Os PNG originais têm 8400 x 3600 px, com k nas linhas (7, 19, 31) e scaled nas
colunas (200, 500, 1000). As posições dos painéis são medidas na própria imagem,
pela cor das tarjas (#353535), porque a largura do eixo y muda com o índice.

Atenção (Figura 17): usa scaled = 200, e em k = 31 o catálogo completo de
S. barberi com scaled = 200 tem um problema conhecido (ver README).
"""
import numpy as np
import pymupdf as fitz

from comum import DADOS, FIGURAS

GRADES = DADOS / "grades"
SCALED_FIG17 = 0          # coluna: 0 = scaled 200, 1 = 500, 2 = 1000


def arquivo(crom, met):
    return GRADES / f"{crom}_sliding_{met}_normal.png"


def colunas(f):
    """(início, fim) em x das três colunas de painéis."""
    p = fitz.Pixmap(str(f))
    a = np.frombuffer(p.samples, dtype=np.uint8).reshape(p.height, p.width, p.n)[:, :, :3].astype(int)
    tarja = abs(a - 0x35).sum(axis=2) < 30
    linha = np.where(tarja.sum(axis=1) > 3000)[0].min() + 5
    xs = np.where(tarja[linha])[0]
    seg = np.split(xs, np.where(np.diff(xs) > 1)[0] + 1)
    return [(int(s[0]), int(s[-1])) for s in seg]


def recorte(f, x0, y0, x1, y1):
    src = fitz.Pixmap(str(f))
    r = fitz.IRect(x0, y0, x1, y1)
    t = fitz.Pixmap(src.colorspace, r, src.alpha)
    t.copy(src, r)
    t.set_origin(0, 0)
    return t


def painel(f, y0, y1, col=0):
    """Uma coluna da grade (com o eixo y, se for a primeira) e a tarja de k."""
    c = colunas(f)[col]
    a = recorte(f, 0 if col == 0 else c[0] - 4, y0, c[1] + 6, y1)
    b = recorte(f, 8272, y0, 8372, y1)
    return a, b, a.width + b.width, a.height


def salva(nome, imagens, textos, W, H, largura=3000):
    doc = fitz.open()
    pg = doc.new_page(width=W, height=H)
    pg.draw_rect(pg.rect, color=None, fill=(1, 1, 1))
    for pm, x, y in imagens:
        pg.insert_image(fitz.Rect(x, y, x + pm.width, y + pm.height), stream=pm.tobytes("png"))
    for t, x, y in textos:
        pg.insert_text((x, y), t, fontsize=95, fontname="hebo")
    z = largura / W
    pg.get_pixmap(matrix=fitz.Matrix(z, z)).save(str(FIGURAS / nome))
    print(nome)


legenda = recorte(arquivo("Chr01_Hap1", "contencao"), 3320, 3470, 5140, 3550)
TOPO, VAO = 140, 120

# Figura 15: grade de contenção completa do Chr01_Hap1
g = recorte(arquivo("Chr01_Hap1", "contencao"), 0, 120, 8400, 3560)
salva("figura15_contencao_grade.png", [(g, 0, 0)], [], g.width, g.height)

# Figura 16: quatro índices, scaled = 200
itens = [("jaccard", "A) Jaccard"), ("sorensen", "B) Sorensen-Dice"),
         ("bray_curtis", "C) Bray-Curtis"), ("cosine", "D) Cosseno")]
ps = [(painel(arquivo("Chr01_Hap1", m), 126, 3310), rot) for m, rot in itens]
pw, ph = max(p[2] for p, _ in ps), max(p[3] for p, _ in ps)
imgs, txts = [], []
for i, ((a, b, w, h), rot) in enumerate(ps):
    x, y = (i % 2) * (pw + VAO), TOPO + (i // 2) * (ph + TOPO + 40)
    txts.append((rot, x + 20, y - 35))
    imgs += [(a, x, y), (b, x + a.width, y)]
W, H = 2 * pw + VAO, TOPO + 2 * (ph + TOPO + 40) + legenda.height
imgs.append((legenda, W / 2 - legenda.width / 2, H - legenda.height - 10))
salva("figura16_metricas.png", imgs, txts, W, H)

# Figura 17: contenção em k = 19 e 31, LA Purple e NpX
ps = [(painel(arquivo(c, "contencao"), 1195, 3310, SCALED_FIG17), rot)
      for c, rot in (("Chr01_of", "A) LA Purple (S. officinarum)"), ("Chr01_npXsp", "B) NpX (S. spontaneum)"))]
pw, ph = max(p[2] for p, _ in ps), max(p[3] for p, _ in ps)
imgs, txts = [], []
for i, ((a, b, w, h), rot) in enumerate(ps):
    x = i * (pw + VAO)
    txts.append((rot, x + 20, TOPO - 35))
    imgs += [(a, x, TOPO), (b, x + a.width, TOPO)]
W, H = 2 * pw + VAO, TOPO + ph + 60 + legenda.height
imgs.append((legenda, W / 2 - legenda.width / 2, H - legenda.height - 10))
salva("figura17_contencao_validacao.png", imgs, txts, W, H)
