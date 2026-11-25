# -*- coding: utf-8 -*-
"""Contas analíticas da seção 4.4 (não dependem de dados)."""
import json
import math

from comum import TABELAS

c = {}
c["kmers_possiveis_k7"] = 4 ** 7
c["kmers_canonicos_k7"] = 4 ** 7 // 2                     # k ímpar: não há k-mer igual ao seu reverso complementar
c["hashes_por_janela_10kbp"] = {s: 10_000 / s for s in (200, 500, 1000)}
c["hashes_por_janela_1Mbp_sc500"] = 1_000_000 / 500
# cromossomo de 120 Mbp, janela de 10 kbp, salto de 100 bp
c["janelas_por_catalogo"] = (120_000_000 - 10_000) // 100 + 1
c["linhas_total"] = c["janelas_por_catalogo"] * 4 * 9     # 4 catálogos x 9 combinações de k e scaled
# fração esperada dos 8.192 k-mers canônicos em uma sequência aleatória de 10 kbp
n = 10_000 - 7 + 1
c["jaccard_esperado_k7"] = 1 - math.exp(-n / c["kmers_canonicos_k7"])
c["sorensen_de_jaccard_0.6"] = 2 * 0.6 / (1 + 0.6)
(TABELAS / "contas_secao44.json").write_text(json.dumps(c, indent=1), encoding="utf-8")
print(json.dumps(c, indent=1))
