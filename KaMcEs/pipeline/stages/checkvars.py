#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
checkvars.py - acha nome atribuido em UM ramo do if e usado depois dele.

POR QUE ISTO EXISTE
-------------------
A cache dos catalogos foi acrescentada assim:

    references = referencias_da_cache(...)
    if references is not None:
        common_scaled = int(args.scaled)
    else:
        sourmash = import_sourmash()      # <- so aqui
        ...
    ...
    for window in iter_window_sketches(sourmash=sourmash, ...)   # <- usado aqui

Na via da cache o nome `sourmash` nunca era atribuido, e a tarefa morria de
UnboundLocalError NA PRIMEIRA JANELA - depois de mapear o catalogo, depois da
conferencia de retomada, minutos adentro. O Python nao avisa: nao e erro de
sintaxe, e o py_compile passa.

Nenhum dos testes pegou porque eles exercitavam a FUNCAO nova isolada, nao o
caminho inteiro. Esta conferencia pega, custa milissegundos, e roda antes do
qsub - como o checkflags e o checkr.

O QUE ELA REPORTA
-----------------
Nome que (1) e atribuido dentro de UM ramo de um if que TEM else, (2) nao e
atribuido antes daquele if na mesma funcao, e (3) e LIDO depois do if. Isso e
exatamente a forma do defeito acima.

FALSO POSITIVO CONHECIDO: um ramo que sempre sai (return/raise/continue) torna
o uso seguro. A conferencia entende return, raise, continue e break no fim do
ramo que NAO atribui, e nesse caso nao reclama.

    python3 checkvars.py stages/*.py
"""
from __future__ import annotations

import ast
import sys
from pathlib import Path


def _nomes(nos, ctx) -> set:
    fora = set()
    for no in nos:
        for x in ast.walk(no):
            if isinstance(x, ast.Name) and isinstance(x.ctx, ctx):
                fora.add(x.id)
    return fora


def _sai_sempre(corpo) -> bool:
    """O ramo termina em return/raise/continue/break?"""
    if not corpo:
        return False
    ultimo = corpo[-1]
    if isinstance(ultimo, (ast.Return, ast.Raise, ast.Continue, ast.Break)):
        return True
    if isinstance(ultimo, ast.If):      # if/else em que os dois lados saem
        return _sai_sempre(ultimo.body) and _sai_sempre(ultimo.orelse)
    return False


def confere_funcao(fn) -> list:
    """Lista de (linha_do_if, nome, ramo) suspeitos nesta funcao."""
    achados = []
    ifs = [n for n in ast.walk(fn) if isinstance(n, ast.If) and n.orelse]
    for no in ifs:
        so_body = _nomes(no.body, ast.Store) - _nomes(no.orelse, ast.Store)
        so_else = _nomes(no.orelse, ast.Store) - _nomes(no.body, ast.Store)
        fim_do_if = max((x.lineno for c in (no.body + no.orelse)
                         for x in ast.walk(c) if hasattr(x, "lineno")),
                        default=no.lineno)
        # ATRIBUIDO ANTES deste if? entao nao ha risco. Os PARAMETROS da
        # funcao contam como atribuidos antes de tudo - sem isto, todo
        # parametro reatribuido dentro de um if virava falso positivo (foi o
        # caso do `table` no _sort_table do parquetio).
        antes = {a.arg for a in list(fn.args.args) + list(fn.args.kwonlyargs)
                 + list(fn.args.posonlyargs)}
        if fn.args.vararg:
            antes.add(fn.args.vararg.arg)
        if fn.args.kwarg:
            antes.add(fn.args.kwarg.arg)
        antes |= {x.id for x in ast.walk(fn)
                  if isinstance(x, ast.Name) and isinstance(x.ctx, ast.Store)
                  and x.lineno < no.lineno}

        # O PRIMEIRO uso depois do if, e onde o nome volta a ser atribuido
        # depois do if. Um `for k, mh in ...` posterior religa o nome, e o uso
        # dentro do laco e seguro - foi o caso do `mh` no catalogs.py.
        depois, religado = {}, {}
        for x in ast.walk(fn):
            if not isinstance(x, ast.Name) or x.lineno <= fim_do_if:
                continue
            if isinstance(x.ctx, ast.Load):
                depois.setdefault(x.id, x.lineno)
            elif isinstance(x.ctx, ast.Store):
                religado.setdefault(x.id, x.lineno)

        for nomes, ramo, outro in ((so_body, "if", no.orelse),
                                   (so_else, "else", no.body)):
            if _sai_sempre(outro):
                continue          # o outro ramo sempre sai: uso seguro
            for nome in sorted(nomes):
                if nome in antes or nome not in depois:
                    continue
                # religado antes do primeiro uso? tambem seguro
                if nome in religado and religado[nome] <= depois[nome]:
                    continue
                achados.append((no.lineno, nome, ramo, depois[nome]))
    return achados


def main(argv) -> int:
    alvos = [Path(a) for a in argv[1:]]
    if not alvos:
        alvos = sorted(Path(__file__).resolve().parent.glob("*.py"))
    problemas = 0
    for caminho in alvos:
        try:
            arvore = ast.parse(caminho.read_text(encoding="utf-8", errors="replace"))
        except SyntaxError as exc:
            print(f"ERROR [checkvars] {caminho.name}: nao compila ({exc})",
                  file=sys.stderr)
            problemas += 1
            continue
        for fn in ast.walk(arvore):
            if not isinstance(fn, (ast.FunctionDef, ast.AsyncFunctionDef)):
                continue
            for linha_if, nome, ramo, linha_uso in confere_funcao(fn):
                problemas += 1
                print(f"ERROR [checkvars] {caminho.name}:{linha_if} em "
                      f"{fn.name}(): '{nome}' e atribuido so no ramo '{ramo}' "
                      f"e usado na linha {linha_uso}. Pelo outro ramo ele chega "
                      "sem valor (UnboundLocalError em execucao).",
                      file=sys.stderr)
    if problemas:
        print(f"ERROR [checkvars] {problemas} caso(s); corrija antes de submeter",
              file=sys.stderr)
        return 1
    print("  nenhum nome atribuido em so um ramo do if e usado depois")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
