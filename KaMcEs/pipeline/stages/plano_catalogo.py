#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
plano_catalogo.py - quebra um manifesto do sliding em PASSADAS de UM catalogo.

A IDEIA (do orientador do Yuri): em vez de abrir os quatro catalogos de uma
combinacao ao mesmo tempo, abrir UM, varrer todos os cromossomos que precisam
dele, gravar as partes, fechar, e so entao abrir o proximo. Em qualquer
instante ha um catalogo na memoria em vez de quatro.

E o padrao do ./kamces sliding e do ./kamces refazer (o --juntos volta ao
array unico). O sliding passa o manifesto inteiro; o refazer, so o que falta
(o checar_sliding.py chama escreve_plano com a lista de pendentes).

COMO FICA A SAIDA. Cada passada escreve na MESMA pasta .parts da sua
combinacao (cromossomo, k, scaled, janela), so com a sua referencia: o sliding
roda com --passada-de-catalogo, entao as partes se acumulam; depois da ultima
passada do grupo, cada janela tem uma linha por referencia e o array do
consolidar junta tudo num Parquet. Isso ja e como a retomada funciona - uma
janela so conta como completa quando TODAS as referencias da corrida estao la
-, entao nao ha mecanismo novo, so uma ordem nova.

GRUPO = (k, scaled, LISTA DE REFERENCIAS). A lista entra na chave porque um
manifesto pode ter dois conjuntos (--all, --uniform --exclusivos) com o mesmo
k e scaled. Agrupar so por (k, scaled) dava a TODAS as linhas do grupo as
referencias da PRIMEIRA linha: a arvore uniformizada era calculada contra os
catalogos completos (ou os exclusivos), e o Parquet saia com o nome certo e o
conteudo errado.

ORDEM DAS PASSADAS: do catalogo mais leve para o mais pesado, isto e, scaled
decrescente (500, 200, 100, 50) e k crescente; empate na ordem em que o
conjunto aparece no manifesto. Os primeiros resultados aparecem rapido e o caso
caro fica para o fim, quando voce ja sabe que o resto funciona.

    python3 plano_catalogo.py --manifesto sliding.tsv --destino PASTA

Grava em PASTA: passo_gNN_k{k}_sc{sc}_{ref}.tsv (uma lista por passada),
consolidar_gNN_k{k}_sc{sc}.tsv, plano.json e plano.tsv - este NA ORDEM DE
SUBMISSAO, que e o que a corrente de qsub (lib/corrente.sh) le:
    tipo  k  scaled  referencia  lista  n_linhas
"""
from __future__ import annotations

import argparse
import json
import sys
from collections import defaultdict
from pathlib import Path


def log(etapa: str, msg: str) -> None:
    print(f"INFO [{etapa}] {msg}", flush=True)


def aviso(etapa: str, msg: str) -> None:
    print(f"AVISO [{etapa}] {msg}", flush=True)


def _campos(linha: str) -> list:
    campos = linha.rstrip("\n").split("\t")
    while len(campos) < 5:
        campos.append("")
    return campos


def escreve_plano(destino: Path, linhas: list) -> dict:
    """linhas: as linhas do manifesto (fasta, saida, k, scaled, referencias
    [, w, d]), sem o fim de linha. Devolve o plano (passos e consolidacoes)."""
    destino = Path(destino)
    destino.mkdir(parents=True, exist_ok=True)
    for padrao in ("passo_*.tsv", "consolidar_*.tsv"):
        for antigo in destino.glob(padrao):
            antigo.unlink()

    grupos: dict[tuple, list] = defaultdict(list)
    primeira_vez: dict[tuple, int] = {}
    for i, linha in enumerate(linhas):
        if not linha.strip():
            continue
        campos = _campos(linha)
        try:
            k, sc = int(campos[2]), int(campos[3])
        except ValueError:
            aviso("plano", f"linha sem k/scaled numericos, fora do plano: {linha[:80]}")
            continue
        refs = tuple(x for x in campos[4].split(",") if x)
        chave = (k, sc, refs)
        grupos[chave].append(linha.rstrip("\n"))
        primeira_vez.setdefault(chave, i)

    passos, consolidacoes = [], []
    ordem = sorted(grupos, key=lambda c: (-c[1], c[0], primeira_vez[c]))
    for gi, (k, sc, refs) in enumerate(ordem, start=1):
        linhas_g = grupos[(k, sc, refs)]
        if not refs:
            aviso("plano", f"k={k} scaled={sc}: manifesto sem coluna de "
                           "referencias; este grupo fica de fora do plano")
            continue
        for ref in refs:
            arq = destino / f"passo_g{gi:02d}_k{k}_sc{sc}_{ref}.tsv"
            with arq.open("w", encoding="utf-8") as fh:
                for linha in linhas_g:
                    campos = _campos(linha)
                    campos[4] = ref          # UMA referencia nesta passada
                    fh.write("\t".join(campos) + "\n")
            passos.append({"grupo": gi, "k": k, "scaled": sc, "ref": ref,
                           "lista": str(arq), "n": len(linhas_g)})
        # O consolidar recebe a lista COMPLETA de referencias do grupo: e com
        # ela que ele confere que cada janela tem uma linha por referencia.
        arq_c = destino / f"consolidar_g{gi:02d}_k{k}_sc{sc}.tsv"
        arq_c.write_text("".join(x + "\n" for x in linhas_g), encoding="utf-8")
        consolidacoes.append({"grupo": gi, "k": k, "scaled": sc, "lista": str(arq_c),
                              "n": len(linhas_g)})

    plano = {"passos": passos, "consolidacoes": consolidacoes}
    (destino / "plano.json").write_text(json.dumps(plano, indent=1), encoding="utf-8")

    # O MESMO plano em TSV, NA ORDEM DE SUBMISSAO, porque quem encadeia os
    # qsub e shell, e shell nao le JSON. As linhas 'passo' de um grupo vem
    # juntas, seguidas da linha 'consolidar' dele: cada passo segura no passo
    # anterior (UM catalogo aberto por vez) e cada consolidar segura no ultimo
    # passo do proprio grupo.
    cons_por_grupo = {c["grupo"]: c for c in consolidacoes}
    linhas_tsv = []
    for gi in sorted({p["grupo"] for p in passos}):
        for p in (x for x in passos if x["grupo"] == gi):
            linhas_tsv.append("passo\t%d\t%d\t%s\t%s\t%d"
                              % (p["k"], p["scaled"], p["ref"], p["lista"], p["n"]))
        c = cons_por_grupo.get(gi)
        if c:
            linhas_tsv.append("consolidar\t%d\t%d\t-\t%s\t%d"
                              % (c["k"], c["scaled"], c["lista"], c["n"]))
    (destino / "plano.tsv").write_text("".join(x + "\n" for x in linhas_tsv),
                                       encoding="utf-8")
    if passos:
        log("plano", f"{len(passos)} passada(s) de UM catalogo, "
                     f"{len(consolidacoes)} consolidacao(oes); em {destino}")
        for p in passos[:4]:
            log("plano", f"  k={p['k']} sc={p['scaled']} {p['ref']}: "
                         f"{p['n']} saida(s)")
        if len(passos) > 4:
            log("plano", f"  ... e {len(passos) - 4} passada(s)")
    return plano


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--manifesto", type=Path, required=True,
                    help="O manifesto do sliding (fasta, saida, k, scaled, referencias, w, d).")
    ap.add_argument("--destino", type=Path, required=True,
                    help="Pasta onde gravar as listas das passadas e o plano.")
    a = ap.parse_args()
    if not a.manifesto.is_file():
        print(f"ERROR [plano] manifesto nao existe: {a.manifesto}", file=sys.stderr)
        return 1
    linhas = [x for x in a.manifesto.read_text(encoding="utf-8").splitlines() if x.strip()]
    plano = escreve_plano(a.destino, linhas)
    if not plano["passos"]:
        print("ERROR [plano] nenhuma passada: o manifesto esta vazio ou sem "
              "coluna de referencias", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
