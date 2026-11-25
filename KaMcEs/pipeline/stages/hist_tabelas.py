#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
hist_tabelas.py - as tabelas POR CATALOGO do ./kamces hist (--tabela e --so-plot).

Uma tabela por .sig, em HIST_DIR:

    hist_kmers_{catalogo}_{k}_scaled{N}.tsv
    (hist_kmers_officinarum_uniformizado_31_scaled200.tsv)

no formato da tabela unica (hist_kmers.tsv). Juntas, sao as mesmas linhas que
o hist leria dos .sig - e o --so-plot desenha delas sem reabrir nenhum .sig.
Quem grava cada uma e o hist_kmers.py --um, numa tarefa do array.

    listar    os .sig do pedido cuja tabela falta ou e MAIS VELHA que o .sig
              (catalogo refeito depois da tabela); com --forcar, todos. Sai
              uma linha  sig<TAB>tabela  por tarefa do array.
    conferir  o --so-plot desenha das tabelas por catalogo ou da tabela unica?
              Imprime MODO=tabelas ou MODO=unica. As tabelas por catalogo
              valem quando cobrem o pedido inteiro; se faltar alguma e a
              tabela unica existir, vale a unica; senao, as que houver (com
              aviso do que falta).
    juntar    concatena as tabelas do pedido numa so, para o plano.

O PEDIDO e o mesmo do hist_kmers.py: os tipos (--catalogos), k, scaled, as
especies e o --sample, com a mesma regra (o normal da referencia faz o papel
do uniformizado dela). No conferir e no juntar, a selecao e feita sobre os
NOMES das tabelas: o --so-plot nao depende dos .sig - eles so sao olhados
para dizer o que falta e o que ficou velho.
"""
from __future__ import annotations

import argparse
import shutil
import sys
from pathlib import Path

AQUI = Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI))

import hist_kmers as hk                          # noqa: E402

PipelineError = hk.PipelineError
GLOB_TABELA = "hist_kmers_*_scaled*.tsv"
ROTULO_FILTRO = {"normal": "sem filtro", "filtrado": "filtrados", "exclusivos": "exclusivos",
                 "repetitivo": "repetitivos"}


def log(etapa, msg, nivel="INFO"):
    print(f"{nivel} [{etapa}] {msg}", file=sys.stderr, flush=True)


def pedido(a):
    ks = hk.lista_int(a.ks, "--ks")
    scaleds = hk.lista_int(a.scaled, "--scaled")
    raizes = hk.palavras(a.raizes)
    tipos = hk.valida_tipos(a.catalogos)
    entra = hk.regra_de_entrada(tipos, a.referencia)
    especies = set(hk.palavras(a.especies)) or None
    return ks, scaleds, raizes, tipos, entra, especies


def sigs_do_pedido(a, exige=True, quieto=False):
    ks, scaleds, raizes, _t, entra, especies = pedido(a)
    sel = hk.seleciona(hk.candidatos(a.catalogs_dir, hk.R_SIG, "*.sig"),
                       ks, scaleds, raizes, entra, especies)
    return hk.aplica_sample(sel, a.sample, exige=exige, quieto=quieto) if sel else sel


def tabelas_do_pedido(a):
    ks, scaleds, raizes, _t, entra, especies = pedido(a)
    sel = hk.seleciona(hk.candidatos(a.tabelas_dir, hk.R_TABELA, GLOB_TABELA),
                       ks, scaleds, raizes, entra, especies)
    return hk.aplica_sample(sel, a.sample, exige=False) if sel else sel


def filtros_pedidos(tipos):
    """Os filtros que o --catalogos pede, pelos tipos."""
    saida = set()
    for t in tipos:
        saida.add("exclusivos" if t.endswith("_exclusivos")
                  else "repetitivo" if t.endswith("_repetitivo")
                  else "filtrado" if t.endswith("_filtrado") else "normal")
    return saida


def velhas(a, tabelas):
    """As tabelas mais velhas que o proprio .sig (o catalogo foi refeito)."""
    if a.catalogs_dir is None:
        return []
    saida = []
    for tab, nome, k, sc, _i in tabelas:
        sig = a.catalogs_dir / f"{nome}_{k}_scaled{sc}.sig"
        try:
            if sig.stat().st_mtime > tab.stat().st_mtime:
                saida.append(tab)
        except OSError:
            continue
    return saida


def exemplos(nomes, n=3):
    nomes = list(nomes)
    return ", ".join(nomes[:n]) + (f" ... (+{len(nomes) - n})" if len(nomes) > n else "")


# ------------------------------------------------------------------ listar --
def listar(a) -> int:
    if a.catalogs_dir is None:
        raise PipelineError("listar precisa do --catalogs-dir")
    sigs = sigs_do_pedido(a, exige=True)
    if not sigs:
        _k, _s, _r, tipos, _e, especies = pedido(a)
        raise PipelineError(
            f"nenhum catalogo dos tipos {{{', '.join(sorted(tipos))}}} em {a.catalogs_dir}"
            + (f" das especies {', '.join(sorted(especies))}" if especies else "")
            + f" para k={hk.lista_int(a.ks, '--ks')} scaled={hk.lista_int(a.scaled, '--scaled')}")
    falta, velha, pronta, quebrados = [], [], [], []
    for sig, nome, k, sc, _i in sigs:
        tab = a.tabelas_dir / hk.nome_tabela(nome, k, sc)
        if not sig.exists():            # ligacao cujo alvo sumiu
            quebrados.append(sig.name)
            continue
        if a.forcar:
            falta.append((sig, tab))
            continue
        try:
            st = tab.stat()
        except OSError:
            falta.append((sig, tab))
            continue
        if st.st_size == 0:
            falta.append((sig, tab))
        elif sig.stat().st_mtime > st.st_mtime:
            velha.append((sig, tab))
        else:
            pronta.append((sig, tab))
    for sig, tab in falta + velha:
        print(f"{sig}\t{tab}")
    if a.forcar:
        log("tabela", f"{len(sigs)} .sig no pedido: todos refeitos (FORCAR)")
    else:
        log("tabela", f"{len(sigs)} .sig no pedido: {len(falta)} sem tabela, "
                      f"{len(velha)} com a tabela mais velha que o .sig, "
                      f"{len(pronta)} pronta(s)")
    if velha:
        log("tabela", "a refazer, mais velhas que o .sig (o catalogo mudou depois): "
                      + exemplos(t.name for _s, t in velha))
    if quebrados:
        log("tabela", f"{len(quebrados)} ligacao(oes) sem alvo, puladas: "
                      + exemplos(quebrados), "AVISO")
    return 0


# ---------------------------------------------------------------- conferir --
def conferir(a) -> int:
    _k, _s, _r, tipos, _e, _sp = pedido(a)
    tabs = tabelas_do_pedido(a)
    unica = a.tabela_unica
    tem_unica = bool(unica) and unica.is_file() and unica.stat().st_size > 0
    if not tabs:
        if tem_unica:
            print("MODO=unica")
            return 0
        raise PipelineError(
            f"--so-plot: nao ha o que desenhar - nem tabelas por catalogo "
            f"({GLOB_TABELA}) do pedido em {a.tabelas_dir}, nem a tabela unica"
            + (f" {unica}" if unica else "") + ".\n"
            "  Rode antes  ./kamces hist --tabela  (uma tabela por catalogo), com os\n"
            "  mesmos --niveis/--catalogos/--sample, ou o hist sem --so-plot.")
    feitas = {(nome, k, sc) for _t, nome, k, sc, _i in tabs}
    faltam = []
    if a.catalogs_dir is not None and a.catalogs_dir.is_dir():
        faltam = [hk.nome_tabela(nome, k, sc)
                  for _s, nome, k, sc, _i in sigs_do_pedido(a, exige=False, quieto=True)
                  if (nome, k, sc) not in feitas]
    if faltam and tem_unica:
        log("so-plot", f"tabelas por catalogo: {len(tabs)} de {len(tabs) + len(faltam)} do "
                       f"pedido - vale a tabela unica, {unica.name}")
        log("so-plot", f"  faltam {exemplos(faltam)}; o ./kamces hist --tabela faz")
        print("MODO=unica")
        return 0
    # Pediu um filtro que nenhuma tabela tem: erro aqui, antes da fila (o plano
    # diria o mesmo, mas so no log do job).
    tem = {info[2] for _t, _n, _k, _s, info in tabs}
    sem = sorted(filtros_pedidos(tipos) - tem)
    if sem:
        nomes = {"normal": "SEM FILTRO", "filtrado": "FILTRADOS", "exclusivos": "EXCLUSIVOS",
                 "repetitivo": "REPETITIVOS"}
        raise PipelineError(
            f"--so-plot: o --catalogos pede os {' e os '.join(nomes[f] for f in sem)}, e "
            "nenhuma tabela por catalogo do pedido os tem.\n"
            f"  Elas tem: {', '.join(ROTULO_FILTRO[f] for f in sorted(tem))}. Faca as que "
            "faltam com o mesmo pedido:\n"
            f"  ./kamces hist --tabela --catalogos {','.join(sem)} ...")
    log("so-plot", f"{len(tabs)} tabela(s) por catalogo ({GLOB_TABELA}) em {a.tabelas_dir}")
    if faltam:
        log("so-plot", f"faltam {len(faltam)} ({exemplos(faltam)}): ficam de fora; "
                       "o ./kamces hist --tabela faz", "AVISO")
    v = velhas(a, tabs)
    if v:
        log("so-plot", f"{len(v)} tabela(s) mais velha(s) que o .sig - o catalogo mudou "
                       f"depois ({exemplos(t.name for t in v)}); o ./kamces hist --tabela "
                       "refaz", "AVISO")
    print("MODO=tabelas")
    return 0


# ------------------------------------------------------------------ juntar --
def juntar(a) -> int:
    if a.saida is None:
        raise PipelineError("juntar precisa do --saida")
    tabs = tabelas_do_pedido(a)
    if not tabs:
        raise PipelineError(f"nenhuma tabela por catalogo ({GLOB_TABELA}) do pedido em "
                            f"{a.tabelas_dir}")
    cab = "\t".join(hk.CABECALHO) + "\n"
    a.saida.parent.mkdir(parents=True, exist_ok=True)
    with a.saida.open("w", encoding="utf-8") as fo:
        fo.write(cab)
        for tab, _n, _k, _s, _i in tabs:
            with tab.open(encoding="utf-8") as fi:
                if fi.readline() != cab:
                    raise PipelineError(f"{tab.name}: o cabecalho nao e o do hist_kmers.py "
                                        "(tabela de outra versao?) - refaca com FORCAR=1 "
                                        "./kamces hist --tabela")
                shutil.copyfileobj(fi, fo)
    v = velhas(a, tabs)
    if v:
        log("juntar", f"{len(v)} tabela(s) mais velha(s) que o .sig "
                      f"({exemplos(t.name for t in v)})", "AVISO")
    with a.saida.open(encoding="utf-8") as fh:
        n = sum(1 for _ in fh) - 1
    log("juntar", f"{len(tabs)} tabela(s) por catalogo, {n} linha(s) -> {a.saida}")
    return 0


def main() -> int:
    comum = argparse.ArgumentParser(add_help=False)
    comum.add_argument("--tabelas-dir", type=Path, required=True,
                       help="Onde ficam as tabelas por catalogo (HIST_DIR).")
    comum.add_argument("--catalogs-dir", type=Path, default=None,
                       help="CATALOGS_DIR (os .sig): o que falta e o que ficou velho.")
    comum.add_argument("--ks", nargs="+", required=True)
    comum.add_argument("--scaled", nargs="+", required=True)
    comum.add_argument("--raizes", nargs="+", required=True,
                       help="O SPECIES do config (o tipo sai do que vem depois).")
    comum.add_argument("--catalogos", nargs="+", default=None,
                       help="Os tipos, como no hist_kmers.py (o HIST_TIPOS).")
    comum.add_argument("--referencia", default="spontaneum")
    comum.add_argument("--especies", nargs="*", default=None,
                       help="So estas especies (vazio: todas).")
    comum.add_argument("--sample", default=None,
                       help="Os N primeiros catalogos, ou QUAIS (nomes com virgula).")
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="acao", required=True)
    pl = sub.add_parser("listar", parents=[comum],
                        help="sig<TAB>tabela das que faltam ou estao velhas")
    pl.add_argument("--forcar", action="store_true", help="Todas, mesmo as prontas.")
    pc = sub.add_parser("conferir", parents=[comum],
                        help="MODO=tabelas ou MODO=unica, para o --so-plot")
    pc.add_argument("--tabela-unica", type=Path, default=None,
                    help="A hist_kmers.tsv (o --so-plot de antes).")
    pj = sub.add_parser("juntar", parents=[comum], help="Concatena as do pedido")
    pj.add_argument("--saida", type=Path, default=None)
    a = p.parse_args()
    if a.especies:
        a.especies = [" ".join(a.especies)]
    try:
        return {"listar": listar, "conferir": conferir, "juntar": juntar}[a.acao](a)
    except PipelineError as exc:
        print(f"ERROR [hist] {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
