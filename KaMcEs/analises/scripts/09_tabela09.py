# -*- coding: utf-8 -*-
"""Tabela 9 (acerto da validação após a moda) e números citados com ela na seção 4.5."""
import csv
import json

from comum import LARGURAS, TABELAS, br


def le(nome):
    with open(TABELAS / nome, encoding="utf-8") as f:
        return list(csv.DictReader(f))


def grava(nome, linhas):
    with open(TABELAS / nome, "w", newline="", encoding="utf-8-sig") as f:
        csv.writer(f, delimiter=";").writerows(linhas)
    print(nome)


num = {}
# ------------------------------------------------------------- Tabela 9
val, passo = le("pinturas_validacao.csv"), le("pinturas_validacao_passo.csv")


def media(linhas, campo):
    """Média ponderada pelo comprimento do registro, em %."""
    L = sum(float(r["comprimento"]) for r in linhas)
    return 100 * sum(float(r[campo]) * float(r["comprimento"]) for r in linhas) / L


sem_moda = {}
with open(TABELAS / "tabela08.csv", encoding="utf-8") as f:
    for r in csv.DictReader(f):
        if r["catalogo"] == "Repetitivos uniformizados":
            sem_moda[r["genome"]] = float(r["media"])
tab8 = [["Genoma", "Modo", "Sem moda"] + [w + "%" for w in LARGURAS]]
for g in ("LA Purple", "NpX", "AP85-441"):
    for modo, fonte in (("Blocos", val), ("Passo de uma janela", passo)):
        v = [media([r for r in fonte if r["genoma"] == g and r["k"] == "50" and r["scaled"] == "500" and r["largura"] == w],
                   "acerto") for w in LARGURAS]
        num[f"t8|{g}|{modo}"] = v
        tab8.append([g, modo, br(sem_moda[g])] + [br(x) for x in v])
grava("tabela09.csv", tab8)
la = lambda w, k="50": [r for r in val if r["genoma"] == "LA Purple" and r["k"] == k and r["scaled"] == "500" and r["largura"] == w]
for w in ("5", "30"):
    num[f"la_erro|{w}"] = [media(la(w), "barberi"), media(la(w), "robustum")]
num["la_k19_w5"] = media(la("5", "19"), "acerto")
num["la_inteiros_w30"] = sum(float(r["acerto"]) > 0.999 for r in la("30"))
num["la_piores_w30"] = sorted((r["grupo"], round(100 * float(r["barberi"]))) for r in la("30") if float(r["acerto"]) <= 0.999)
npx30 = [r for r in val if r["genoma"] == "NpX" and r["k"] == "50" and r["scaled"] == "500" and r["largura"] == "30"]
num["npx_inteiros_w30"] = sum(float(r["acerto"]) > 0.999 for r in npx30)
num["registros"] = [len(la("5")), len(npx30), len({r["registro"] for r in val if r["genoma"] == "AP85-441"})]
(TABELAS / "numeros_tabela09.json").write_text(json.dumps(num, ensure_ascii=False, indent=1), encoding="utf-8")
print("numeros_tabela09.json")
