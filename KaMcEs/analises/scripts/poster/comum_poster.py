# -*- coding: utf-8 -*-
"""Caminhos, fonte, cores e funções usados por todos os scripts do pôster."""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import pandas as pd

sys.stdout.reconfigure(encoding="utf-8")

RAIZ = Path(__file__).resolve().parents[2]
DADOS = RAIZ / "dados"
VALID = DADOS / "resumo_validacao"
LOGO = DADOS / "poster" / "kamces_logo.png"
SAIDA = RAIZ / "figuras" / "poster"
SAIDA.mkdir(parents=True, exist_ok=True)

# Fonte do template do banner (Arial). No Linux, Liberation Sans tem as mesmas medidas.
_disp = {f.name for f in font_manager.fontManager.ttflist}
FONTE = next((f for f in ("Arial", "Liberation Sans") if f in _disp), "DejaVu Sans")
plt.rcParams.update({
    "font.family": FONTE, "svg.fonttype": "none",     # texto editável no SVG
    "mathtext.fontset": "custom", "mathtext.rm": FONTE, "mathtext.it": f"{FONTE}:italic",
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#8A948C", "axes.linewidth": 1.0,
    "xtick.color": "#3B4550", "ytick.color": "#3B4550",
    "axes.labelcolor": "#1E293B", "text.color": "#1E293B",
})

# cores do template do banner
NAVY, ORANGE, SAGE, INK, MUTED = "#132740", "#FF7F2A", "#5C6C5E", "#1E293B", "#5B6572"
PALE, SAGE_BG, ORANGE_BG, LINE, GRID = "#F7FAF7", "#D8DFDA", "#FFF1E8", "#CFD8D0", "#E3E8E4"

# espécies: paleta conferida contra daltonismo (todos os pares, fundo claro)
SP_COL = {"officinarum": "#E8711F", "spontaneum": "#2A5DA8",
          "robustum": "#2FB59B", "barberi": "#A8326A"}
SP_ORDER = ["officinarum", "spontaneum", "robustum", "barberi"]

CAT_ORDER = ["Uniformized", "Uniformized repetitive", "Uniformized exclusive",
             "Normalized", "Normalized repetitive", "Normalized exclusive"]
GEN_ORDER = ["LA Purple", "NpX", "AP85-441"]
GEN_SP = {"LA Purple": "S. officinarum", "NpX": "S. spontaneum", "AP85-441": "S. spontaneum"}
CHR1 = {"LA Purple": "Chr01", "NpX": "Chr01", "AP85-441": "Chr1A"}


def load_summary():
    """Junta os summary.tsv dos três acessos (saída de scripts/cluster/resumo_validacao.R)."""
    fs = sorted(VALID.glob("*/summary.tsv"))
    if not fs:
        sys.exit(f"summary.tsv não encontrado em {VALID}")
    return pd.concat([pd.read_csv(f, sep="\t") for f in fs], ignore_index=True)


def cm(x):
    """Centímetros para polegadas (as figuras são desenhadas no tamanho real do pôster)."""
    return x / 2.54


def save(fig, nome, dpi=400):
    for ext in ("png", "svg", "pdf"):
        fig.savefig(SAIDA / f"{nome}.{ext}", dpi=dpi, facecolor="white")
    plt.close(fig)
    print(f"  figuras/poster/{nome}.png|svg|pdf")
