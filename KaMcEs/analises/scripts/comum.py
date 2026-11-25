# -*- coding: utf-8 -*-
"""Caminhos, cores e leitura das pinturas, usados por todos os scripts."""
import re
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8")

RAIZ = Path(__file__).resolve().parents[1]
DADOS = RAIZ / "dados"
PINTURAS = RAIZ.parent / "pinturas"              # SVG do kamces, por genoma
FIGURAS = RAIZ / "figuras"
TABELAS = RAIZ / "tabelas"
for p in (FIGURAS, TABELAS):
    p.mkdir(exist_ok=True)

ESPECIES = ["officinarum", "spontaneum", "barberi", "robustum"]
LARGURAS = ["5", "10", "20", "25", "30"]          # % das janelas do cromossomo
CORES_RGB = {"officinarum": (107, 202, 112), "spontaneum": (198, 107, 191),
             "barberi": (190, 71, 67), "robustum": (0, 89, 160)}
COR_PARA_ESPECIE = {",".join(map(str, v)): k for k, v in CORES_RGB.items()}
# regra de 24/11/2026: só spontaneum e officinarum pintam; proporções iguais = empate
DUAS_ESPECIES = ["officinarum", "spontaneum"]
COR_EMPATE = (201, 201, 206)
COR_PARA_ESPECIE[",".join(map(str, COR_EMPATE))] = "empate"
LARGURA_ADOTADA = "20"                            # % das janelas, a do TCC

# geometria das barras nos SVG do kamces paint (unidades do viewBox)
X0, DX, LARG_BARRA, Y0, ALT = 11.23, 200.0, 60, 62.37, 900.0


def svgs(pasta, filtro):
    """Percorre (nome, texto) dos SVG de pinturas/<pasta>, com subpastas, cujo nome passa no filtro."""
    for p in sorted((PINTURAS / pasta).rglob("*.svg"), key=lambda p: p.name):
        if filtro(p.name):
            yield p.name, p.read_bytes().decode("utf-8")


def comprimento(svg):
    """Comprimento (pb) estimado pelo número de janelas do sliding.

    A largura de 5% vem escrita no SVG ("blocos de 5.713" ou "5.713 janelas");
    com janela de 1 Mbp e salto de 1 kbp, L = (n - 1) * 1 kbp + 1 Mbp.
    """
    m = re.search(r"blocos de ([\d.]+)", svg) or re.search(r">([\d.]+) janelas<", svg)
    n = int(m[1].replace(".", "")) / 0.05
    return (n - 1) * 1000 + 1_000_000


def blocos(svg):
    """(largura, espécie, início, fim) em fração da barra, de um SVG 'sem passo'."""
    for m in re.finditer(r'<rect x="([\d.]+)" y="([\d.]+)" width="60" height="([\d.]+)" fill="rgb\(([\d,]+)\)"', svg):
        x, y, h, cor = float(m[1]), float(m[2]), float(m[3]), m[4]
        if cor == "255,255,255":
            continue                                # fundo da barra
        barra = int(round((x - X0) / DX))
        ini = (y - Y0) / ALT
        yield LARGURAS[barra], COR_PARA_ESPECIE.get(cor, cor), ini, ini + h / ALT


def faixas_passo(svg):
    """(largura, espécie, pontos) de um SVG com passo, na ordem em que são desenhadas.

    Cada faixa vai da sua borda até o lado direito da barra e cobre a anterior. Os
    pontos são frações: x da largura da barra e y do comprimento do cromossomo.
    """
    for m in re.finditer(r'<polygon points="([^"]*)" fill="rgb\(([\d,]+)\)" stroke="none"', svg):
        pts = [tuple(map(float, q.split(","))) for q in m[1].split()]
        barra = int((pts[0][0] - X0 + 0.5) // DX)
        esq = X0 + DX * barra
        yield LARGURAS[barra], COR_PARA_ESPECIE.get(m[2], m[2]), [((x - esq) / LARG_BARRA, (y - Y0) / ALT) for x, y in pts]


def area(pts):
    """Área de um polígono (fração da barra, com os pontos de faixas_passo)."""
    return abs(sum(a * d - c * b for (a, b), (c, d) in zip(pts, pts[1:] + pts[:1]))) / 2


def centromero(svg):
    """(início, fim) em Mb, ou None quando o SVG não traz centrômero."""
    m = re.search(r"CentIER, ([\d,]+)[–-]([\d,]+) Mb", svg)
    return (float(m[1].replace(",", ".")), float(m[2].replace(",", "."))) if m else None


def telomeros(svg, comp_mb):
    """Posições (Mb) dos triângulos do tidk ao lado da primeira barra."""
    pos = []
    for p in re.finditer(r'<polygon[^>]*points="([^"]*)"', svg):
        pts = [tuple(map(float, q.split(","))) for q in p[1].split()]
        if len(pts) == 3 and max(x for x, _ in pts) < X0 + 0.07:
            pos.append((sum(y for _, y in pts) / 3 - Y0) / ALT * comp_mb)
    return pos


def br(x, d=1):
    """Número com vírgula decimal."""
    return f"{x:.{d}f}".replace(".", ",")
