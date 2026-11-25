# -*- coding: utf-8 -*-
"""Tabela 7: primeiro pico, limiar de erro e fração de k-mers de erro.

Regra do pico (a mesma da Figura 10): média móvel de 3 pontos; primeiro vale
depois da abundância 1 e primeiro máximo depois dele, pelo menos 2% acima do
vale; o pico é a maior contagem bruta a até 2 posições desse máximo.
Limiar: parte inteira de 30% do pico; k-mers de abundância <= limiar são erro.

Exceção escolhida à mão: S. robustum uniformizado faz um platô entre 5 e 8x e
não passa na regra; usa-se o máximo local bruto (6x), descrito como pico fraco.
"""
import collections
import csv

from comum import DADOS, TABELAS, br

TIPO = {"normal": "Completo", "uniformizado": "Uniformizado", "normalizado": "Normalizado"}
hist = collections.defaultdict(dict)
with open(DADOS / "hist/hist.tsv", encoding="utf-8", errors="replace") as f:
    next(f)
    for linha in f:                      # há cabeçalhos repetidos no meio do arquivo
        p = linha.rstrip("\n").split("\t")
        if len(p) == 8 and p[0] != "catalogo" and p[3] == "0":
            hist[(TIPO[p[2]], p[1])][int(p[6])] = int(p[7])


def acha_pico(d):
    s = {a: sum(d.get(b, 0) for b in (a - 1, a, a + 1)) / 3 for a in range(2, 102)}
    vale = None
    for a in range(3, 100):
        if vale is None and s[a] <= s[a - 1] and s[a] < s[a + 1]:
            vale = a
        elif vale is not None and s[a] >= s[a - 1] and s[a] > s[a + 1]:
            if s[a] >= 1.02 * s[vale]:
                return vale, max(range(a - 2, a + 3), key=lambda b: d.get(b, 0))
            return None, None
    return None, None


linhas = []
for tipo in TIPO.values():
    for esp in ("barberi", "officinarum", "robustum", "spontaneum"):
        d = hist.get((tipo, esp))
        if d is None:
            continue                     # S. spontaneum uniformizado = completo
        vale, pico = acha_pico(d)
        if (tipo, esp) == ("Uniformizado", "robustum"):
            pico = 6
        dist, ocor = sum(d.values()), sum(a * n for a, n in d.items())
        r = dict(tipo=tipo, especie=esp, vale=vale or "", pico=pico or "", limiar="", erro_distintos="",
                 erro_ocorrencias="", abundancia1=100 * d[1] / dist, distintos=dist)
        if pico:
            lim = int(0.3 * pico)
            r["limiar"] = lim
            r["erro_distintos"] = 100 * sum(n for a, n in d.items() if a <= lim) / dist
            r["erro_ocorrencias"] = 100 * sum(a * n for a, n in d.items() if a <= lim) / ocor
        linhas.append(r)

with open(TABELAS / "tabela07_completa.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, linhas[0].keys())
    w.writeheader()
    w.writerows(linhas)
with open(TABELAS / "tabela07.csv", "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f, delimiter=";")
    w.writerow(["Tipo", "Espécie", "Primeiro pico (x)", "Limiar (x)", "Erro: % dos distintos",
                "Erro: % das ocorrências", "Abundância 1: % dos distintos"])
    for r in linhas:
        t = r["pico"] != ""
        w.writerow([r["tipo"], "S. " + r["especie"], r["pico"] if t else "–", f"≤ {r['limiar']}" if t else "–",
                    br(r["erro_distintos"]) if t else "–", br(r["erro_ocorrencias"]) if t else "–", br(r["abundancia1"])])
print(len(linhas), "linhas em tabelas/tabela07.csv")
