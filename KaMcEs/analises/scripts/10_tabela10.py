# -*- coding: utf-8 -*-
"""SP80-3280 com a regra de duas espécies (S. spontaneum × S. officinarum): segmentos e Tabela 10.

Cada trecho vai para a maior entre as proporções de spontaneum e de officinarum na moda.
Proporções iguais saem como empate (sem vencedora).

A Tabela 10 usa o modo com passo de uma janela, resumido no cluster (dados/resumo_44/passo1.tsv,
feito por cluster/resumo_pinturas/): cada ponto é dividido pela proporção das espécies entre as
janelas da moda que o cobrem. Os blocos (sem passo) vêm das pinturas.

Saídas (tabelas/):
  segmentos_sp80.csv          blocos contíguos, por largura (sem passo)
  marcas_sp80.csv             comprimento, centrômero e marcas do tidk por cromossomo
  composicao_sp80_passo.csv   composição de cada cromossomo na largura adotada, com passo
  tabela10.csv           composição por grupo na largura adotada (20%), com passo
  tabela10_larguras.csv  composição por grupo nas cinco larguras e nos dois modos
  numeros_secao45.json           composição, segmentos, mosaicos e cromossomos inteiros
"""
import collections
import csv
import json

from comum import (DADOS, DUAS_ESPECIES, LARGURA_ADOTADA, LARGURAS, TABELAS, blocos, br, centromero, comprimento,
                   svgs, telomeros)

CLASSES = DUAS_ESPECIES + ["empate"]


def grava(nome, linhas):
    with open(TABELAS / nome, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, linhas[0].keys())
        w.writeheader()
        w.writerows(linhas)
    print(nome, len(linhas), "linhas")


def grava_tabela(nome, linhas):
    with open(TABELAS / nome, "w", newline="", encoding="utf-8-sig") as f:
        csv.writer(f, delimiter=";").writerows(linhas)
    print(nome)


# centrômeros do CentIER: o resumo do cluster traz os 105; as pinturas, só os dos 91 não fusionados
cens = {}
with open(DADOS / "resumo_44" / "marcas.tsv", encoding="utf-8") as f:
    for r in csv.DictReader(f, delimiter="	"):
        if r["conjunto"] == "repetitivo" and r["tipo"] == "centromero":
            assert r["cromossomo"] not in cens, r
            cens[r["cromossomo"]] = (int(r["inicio"]) / 1e6, int(r["fim"]) / 1e6)
assert len(cens) == 105

seg, marcas = [], []
for nome, s in svgs("SP80-3280", lambda n: "_sc500_" in n and n.endswith("_pintura_moda_sem_passo.svg")):
    crom, L = nome.split("_k50")[0], comprimento(s)
    coberto = collections.Counter()
    for w, sp, ini, fim in blocos(s):
        assert sp in CLASSES, (nome, sp)
        coberto[w] += fim - ini
        seg.append(dict(cromossomo=crom, largura=w, especie=sp, inicio=ini * L, fim=fim * L, comprimento=L))
    assert all(abs(coberto[w] - 1) < 1e-3 for w in LARGURAS), (nome, coberto)   # nada fica em branco
    cen, Lm, svg = cens[crom], L / 1e6, centromero(s)
    assert 0 <= cen[0] < cen[1] <= Lm + 0.1, (crom, cen, Lm)
    assert svg is None or max(abs(a - b) for a, b in zip(cen, svg)) < 0.011, (crom, cen, svg)
    tel = telomeros(s, Lm)
    marcas.append(dict(cromossomo=crom, comprimento_mb=Lm, cen_ini=cen[0], cen_fim=cen[1],
                       tel_internas=sum(1 <= t <= Lm - 1 for t in tel),
                       pontas=any(t < 1 for t in tel) + any(t > Lm - 1 for t in tel),
                       telomeros_mb=";".join(f"{t:.3f}" for t in tel)))
grava("segmentos_sp80.csv", seg)
grava("marcas_sp80.csv", marcas)

# ------------------------------------------------------------- Tabela 10
# tam[modo][largura][cromossomo] = {classe: pb}
tam = {m: {w: collections.defaultdict(collections.Counter) for w in LARGURAS} for m in ("passo", "blocos")}
segmentos = {"passo": collections.Counter(), "blocos": collections.Counter(r["largura"] for r in seg)}
for r in seg:
    tam["blocos"][r["largura"]][r["cromossomo"]][r["especie"]] += r["fim"] - r["inicio"]
with open(DADOS / "resumo_44" / "passo1.tsv", encoding="utf-8") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r["conjunto"] == "repetitivo":
            assert float(r["area_NA"]) == 0, r
            tam["passo"][r["pct"]][r["cromossomo"]].update({e: float(r["area_" + e]) for e in CLASSES})
            segmentos["passo"][r["pct"]] += int(r["segmentos"])
assert all(len(tam[m][w]) == 105 for m in tam for w in LARGURAS)

linhas = []
for c, v in sorted(tam["passo"][LARGURA_ADOTADA].items()):
    t = sum(v.values())
    linhas.append(dict(cromossomo=c, comprimento_mb=f"{t / 1e6:.3f}", **{e: f"{100 * v[e] / t:.2f}" for e in CLASSES}))
grava("composicao_sp80_passo.csv", linhas)

grupos = [(f"Chr{i:02d}", lambda c, g=f"Chr{i:02d}": c.startswith(g)) for i in range(1, 11)]
grupos += [("Não fusionados", lambda c: "fusion" not in c), ("Fusionados", lambda c: "fusion" in c), ("Total", lambda c: True)]
cab = ["S. " + e for e in DUAS_ESPECIES] + ["Empate"]
adotada, todas, num = [["Grupo", "Cromossomos"] + cab], [["Grupo", "Cromossomos", "Modo", "Largura"] + cab], {}
for nome, f in grupos:
    for modo in tam:
        for w in LARGURAS:
            cr = [c for c in tam[modo][w] if f(c)]
            t = {e: sum(tam[modo][w][c][e] for c in cr) for e in CLASSES}
            pct = {e: 100 * t[e] / sum(t.values()) for e in CLASSES}
            num[f"composicao|{modo}|{nome}|{w}"] = dict(cromossomos=len(cr), **pct, gbp={e: t[e] / 1e9 for e in CLASSES})
            todas.append([nome, len(cr), modo, w + "%"] + [br(pct[e], 2) for e in CLASSES])
            if modo == "passo" and w == LARGURA_ADOTADA:
                adotada.append([nome, len(cr)] + [br(pct[e], 1) for e in CLASSES])
grava_tabela("tabela10.csv", adotada)
grava_tabela("tabela10_larguras.csv", todas)

# ------------------------------------------------------------- contagens
for modo in tam:
    for w in LARGURAS:
        tem = {c: {e for e in CLASSES if v[e] > 0} for c, v in tam[modo][w].items()}
        num[f"cromossomos|{modo}|{w}"] = dict(
            segmentos=segmentos[modo][w],
            duas_especies=sorted(c for c, v in tem.items() if set(DUAS_ESPECIES) <= v),
            so_officinarum=sum(v == {"officinarum"} for v in tem.values()),
            so_spontaneum=sum(v == {"spontaneum"} for v in tem.values()),
            uma_especie_e_empate=sorted(c for c, v in tem.items() if "empate" in v and len(v) == 2 and not set(DUAS_ESPECIES) <= v),
            com_empate=sorted(c for c, v in tem.items() if "empate" in v))
(TABELAS / "numeros_secao45.json").write_text(json.dumps(num, ensure_ascii=False, indent=1), encoding="utf-8")
print("numeros_secao45.json")
