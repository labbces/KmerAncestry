# -*- coding: utf-8 -*-
"""Desenho das Figuras 18 (um cromossomo, cinco larguras) e 19 (os 105 cromossomos)."""
import collections
import re

import pymupdf as fitz

from comum import COR_EMPATE, CORES_RGB, FIGURAS, svgs


def limpa(s):
    s = re.sub(r'<text[^>]*fill="#(?:444|555)"[^>]*>.*?</text>', "", s, flags=re.S)
    s = re.sub(r'<text[^>]*font-size="34"[^>]*>.*?</text>', "", s, flags=re.S)
    return re.sub(r'<text[^>]*font-size="19" fill="#333">[^<]*(?:janelas|Mb|blocos)[^<]*</text>', "", s, flags=re.S)


def rende(s, area, z=3):
    return fitz.open(stream=s.encode("utf-8"), filetype="svg")[0].get_pixmap(matrix=fitz.Matrix(z, z), clip=fitz.Rect(*area))


def esquerda(s):
    """Deslocamento horizontal do desenho no SVG."""
    return float(re.search(r'<g transform="translate\(([\d.]+),', s)[1])


def legenda(s):
    """Topo da legenda: acima do primeiro quadrado de espécie (a altura da página varia)."""
    return min(float(y) for y in re.findall(r'<rect x="[\d.]+" y="([\d.]+)" width="26"', s)) - 10.8


def figura18(pasta, cromossomo, destino):
    """(A) com passo de uma janela e (B) em blocos, sem título, subtítulo e contagens."""
    base = f"{cromossomo}_k50_sc500_w1000000_d1000_pintura_moda"
    txt = dict(svgs(pasta, lambda n: n in (base + ".svg", base + "_sem_passo.svg")))
    A, B = limpa(txt[base + ".svg"]), limpa(txt[base + "_sem_passo.svg"])
    # o recorte acompanha as barras: os valores são os do Chr01_Hap1 na regra das quatro espécies
    da, db = round(esquerda(A) - 202.52, 2), round(esquerda(B) - 187.27, 2)
    y = round(legenda(A), 1)
    pa = rende(A, (40 + da, 105, 1150 + da, 1125))
    pb = rende(B, (25 + db, 105, 1135 + db, 1125))
    pl = rende(A, (40, y, 1180, y + 92))
    W, H = pa.width + pb.width + 60, 120 + max(pa.height, pb.height) + 40 + pl.height
    pg = fitz.open().new_page(width=W, height=H)
    pg.draw_rect(pg.rect, color=None, fill=(1, 1, 1))
    pg.insert_image(fitz.Rect(0, 120, pa.width, 120 + pa.height), stream=pa.tobytes("png"))
    pg.insert_image(fitz.Rect(pa.width + 60, 120, W, 120 + pb.height), stream=pb.tobytes("png"))
    pg.insert_text((30, 95), "A", fontsize=90, fontname="hebo")
    pg.insert_text((pa.width + 90, 95), "B", fontsize=90, fontname="hebo")
    x, y = (W - pl.width) / 2, 120 + max(pa.height, pb.height) + 40
    pg.insert_image(fitz.Rect(x, y, x + pl.width, y + pl.height), stream=pl.tobytes("png"))
    pg.get_pixmap(matrix=fitz.Matrix(3000 / W, 3000 / W)).save(str(FIGURAS / destino))
    print(destino)


COR = {e: "rgb(%d,%d,%d)" % v for e, v in CORES_RGB.items()}
COR["empate"] = "rgb(%d,%d,%d)" % COR_EMPATE


def rotulo(c):
    m = re.search(r"fusion(\d+_\d+[a-z])_Hap(\d+)", c)
    if m:
        return "F" + m[1].replace("_", "/") + " H" + m[2]
    m = re.search(r"Hap(\d+)", c)
    return "H" + m[1] if m else "C14"


def ordem(c):
    return "fusion" in c, int(re.search(r"(?:Hap|Copy)(\d+)", c)[1])


def texto(x, y, t, tam, extra=""):
    return f'<text x="{x:.1f}" y="{y:.1f}" font-family="Helvetica" font-size="{tam}" {extra}>{t}</text>'


def figura19(seg, marcas, w, especies, destino, com_empate=False, faixas=None, bw=16,
             grupo_de=lambda c: int(c[3:5]), ordem_de=ordem, rotulo_de=rotulo):
    """Um painel por grupo de homologia; seg e marcas são as tabelas do 10.

    Com faixas = {cromossomo: [(espécie, pontos), ...]}, desenha a pintura com passo no lugar dos blocos.
    grupo_de, ordem_de e rotulo_de dão o grupo, a ordem no painel e o rótulo de cada cromossomo
    (o padrão é o da SP80-3280; a R570 passa os seus).
    """
    L = {c: float(m["comprimento_mb"]) for c, m in marcas.items()}
    LMAX = max(L.values())
    gap, H = 12, 330
    sc = H / LMAX
    grupos = collections.defaultdict(list)
    for c in L:
        grupos[grupo_de(c)].append(c)
    pw, ph = max(map(len, grupos.values())) * (bw + gap) + 90, H + 150
    W, Ht = 3 * pw + 80, 4 * ph + 30
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{Ht}" viewBox="0 0 {W} {Ht}"><rect width="{W}" height="{Ht}" fill="white"/>']
    for g in range(1, 11):
        ox, oy = ((g - 1) % 3) * (pw + 40) + 60, ((g - 1) // 3) * ph + 50
        o.append(texto(ox, oy - 15, f"Cromossomo {g}", 22, 'font-weight="bold"'))
        for t in range(0, int(LMAX) + 1, 50):
            y = oy + t * sc
            o.append(f'<line x1="{ox - 12}" y1="{y:.1f}" x2="{ox - 6}" y2="{y:.1f}" stroke="#333"/>')
            o.append(texto(ox - 16, y + 5, t, 13, 'text-anchor="end" fill="#333"'))
        o.append(f'<line x1="{ox - 6}" y1="{oy}" x2="{ox - 6}" y2="{oy + LMAX * sc:.1f}" stroke="#333"/>')
        o.append(texto(ox - 45, oy + H / 2, "posição (Mb)", 14, f'fill="#333" text-anchor="middle" transform="rotate(-90 {ox - 45} {oy + H / 2})"'))
        for i, c in enumerate(sorted(grupos[g], key=ordem_de)):
            x, m = ox + 10 + i * (bw + gap), marcas[c]
            for esp, pts in (faixas or {}).get(c, []):
                p = " ".join(f"{x + fx * bw:.2f},{oy + fy * L[c] * sc:.2f}" for fx, fy in pts)
                o.append(f'<polygon points="{p}" fill="{COR[esp]}"/>')
            for r in () if faixas else seg:
                if r["cromossomo"] == c and r["largura"] == w:
                    y0, y1 = (oy + float(r[k]) / 1e6 * sc for k in ("inicio", "fim"))
                    o.append(f'<rect x="{x}" y="{y0:.2f}" width="{bw}" height="{max(y1 - y0, 0.3):.2f}" fill="{COR[r["especie"]]}"/>')
            o.append(f'<rect x="{x}" y="{oy}" width="{bw}" height="{L[c] * sc:.2f}" fill="none" stroke="black" rx="4"/>')
            if m["cen_ini"]:
                a, b = float(m["cen_ini"]), float(m["cen_fim"])
                o.append(f'<path d="M {x + bw + 1} {oy + a * sc:.1f} H {x + bw + 5} V {oy + max(b, a + 1) * sc:.1f} H {x + bw + 1}" fill="none" stroke="#111" stroke-width="2"/>')
            for t in filter(None, m["telomeros_mb"].split(";")):
                y = oy + float(t) * sc
                o.append(f'<polygon points="{x - 7},{y - 3:.1f} {x - 1},{y:.1f} {x - 7},{y + 3:.1f}" fill="black"/>')
            ly, lx = oy + L[c] * sc + 8, x + bw / 2 + 4
            o.append(texto(lx, ly, rotulo_de(c), 12, f'text-anchor="end" transform="rotate(-90 {lx} {ly:.1f})"'))
    lx, ly = pw + 160, 3 * ph + 80
    for e in especies:
        o.append(f'<rect x="{lx}" y="{ly}" width="24" height="24" fill="{COR[e]}" stroke="black"/>')
        o.append(texto(lx + 36, ly + 19, "S. " + e, 22, 'font-style="italic"'))
        ly += 42
    if com_empate:
        o.append(f'<rect x="{lx}" y="{ly}" width="24" height="24" fill="{COR["empate"]}" stroke="black"/>')
        o.append(texto(lx + 36, ly + 19, "empate (sem vencedora)", 22))
        ly += 42
    o.append(f'<path d="M {lx + 8} {ly} H {lx + 16} V {ly + 24} H {lx + 8}" fill="none" stroke="#111" stroke-width="2.5"/>')
    o.append(texto(lx + 36, ly + 19, "centrômero (CentIER)", 22))
    ly += 42
    o.append(f'<polygon points="{lx + 6},{ly + 4} {lx + 20},{ly + 12} {lx + 6},{ly + 20}" fill="black"/>')
    o.append(texto(lx + 36, ly + 19, "repetição telomérica (tidk, ≥ 50 por janela de 10 kb)", 22))
    o.append("</svg>")
    z = 3000 / W
    doc = fitz.open(stream="\n".join(o).encode("utf-8"), filetype="svg")
    doc[0].get_pixmap(matrix=fitz.Matrix(z, z)).save(str(FIGURAS / destino))
    print(destino)
