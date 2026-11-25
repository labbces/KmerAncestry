#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
checkr.py - confere o que da para conferir num .R sem ter o R instalado.

POR QUE ISTO EXISTE
-------------------
Um erro de PARSE num .R nao aparece quando voce edita: aparece quando o array
ja foi submetido, em todas as 105 tarefas ao mesmo tempo, com uma mensagem
curta e sem numero de linha util. Foi o que aconteceu com

    switch(vr, "" = "", "valid" = " (validacao)")

Em R, um argumento de NOME VAZIO e erro de parse - "tentativa de usar um nome
de variavel com comprimento zero" - e o arquivo inteiro deixa de carregar.
Aqui isso custa milissegundos, antes do qsub.

O que ele confere (nao e um parser de R, e a lista dos tropecos reais):
  1. nome de argumento vazio:  f("" = x)
  2. parenteses, colchetes e chaves desbalanceados ou mal aninhados
  3. aspas nao fechadas

    python3 checkr.py stages/plots.R stages/pintura.R
"""
from __future__ import annotations

import sys
from pathlib import Path

ABRE = {"(": ")", "[": "]", "{": "}"}
FECHA = {v: k for k, v in ABRE.items()}


def analisa(caminho: Path) -> list[str]:
    texto = caminho.read_text(encoding="utf-8", errors="replace")
    problemas: list[str] = []
    i, n, linha = 0, len(texto), 1
    pilha: list[tuple[str, int]] = []
    # posicao do ultimo token relevante antes da string atual
    anterior = ""          # "(" , "," ou outro
    while i < n:
        c = texto[i]
        if c == "\n":
            linha += 1; i += 1; continue
        if c == "#":                                   # comentario ate o fim
            j = texto.find("\n", i)
            i = j if j >= 0 else n
            continue
        if c in "\"'`":
            aspas, ini_linha, ini = c, linha, i
            i += 1
            corpo = []
            while i < n and texto[i] != aspas:
                if texto[i] == "\\":
                    corpo.append(texto[i:i + 2]); i += 2; continue
                if texto[i] == "\n":
                    linha += 1
                corpo.append(texto[i]); i += 1
            if i >= n:
                problemas.append(f"linha {ini_linha}: aspas {aspas} nao fechada")
                break
            i += 1                                     # fecha a aspa
            if not corpo and anterior in ("(", ","):
                # olha adiante: um '=' que nao seja '==' faz disto um NOME
                j = i
                while j < n and texto[j] in " \t\n":
                    j += 1
                if j < n and texto[j] == "=" and texto[j:j + 2] != "==":
                    problemas.append(
                        f"linha {ini_linha}: nome de argumento VAZIO "
                        f"({aspas}{aspas} = ...). Em R isso e erro de parse; "
                        f"trate o caso vazio antes da chamada.")
            anterior = "str"
            continue
        if c in ABRE:
            pilha.append((c, linha)); anterior = c; i += 1; continue
        if c in FECHA:
            if not pilha or pilha[-1][0] != FECHA[c]:
                problemas.append(f"linha {linha}: '{c}' sem par correspondente")
                return problemas
            pilha.pop(); anterior = c; i += 1; continue
        if c == ",":
            anterior = ","; i += 1; continue
        if c not in " \t":
            anterior = c
        i += 1
    for ch, ln in pilha:
        problemas.append(f"linha {ln}: '{ch}' aberto e nunca fechado")
    return problemas


def main() -> int:
    alvos = [Path(a) for a in sys.argv[1:]]
    if not alvos:
        alvos = sorted(Path(__file__).resolve().parent.glob("*.R"))
    ruim = 0
    for r in alvos:
        if not r.exists():
            print(f"  {r}: nao existe"); ruim += 1; continue
        ps = analisa(r)
        if ps:
            ruim += 1
            print(f"  {r.name}:")
            for x in ps:
                print(f"    {x}")
    if ruim:
        print(f"\n  {ruim} arquivo(s) .R com problema.")
        return 1
    print("  sintaxe dos .R: sem problemas conhecidos")
    return 0


if __name__ == "__main__":
    sys.exit(main())
