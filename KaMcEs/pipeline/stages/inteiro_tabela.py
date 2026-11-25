#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
inteiro_tabela.py - junta os TSV do ./kamces inteiro numa tabela so.

  python3 inteiro_tabela.py --raiz INTEIRO_DIR --tabela INTEIRO_DIR/inteiro.tsv
                            [--manifesto manifest.tsv] [--especies ...]

Le INTEIRO_DIR/<conjunto>/<cromossomo>/<cromossomo>_k<k>_sc<scaled>.tsv - um
por tarefa, de todas as submissoes ate aqui -, confere o cabecalho de cada um e
grava a tabela unica, ordenada por conjunto, genoma, cromossomo, k, scaled e
especie. A gravacao e atomica: quem abre a tabela no meio nunca ve metade.

--manifesto: o da submissao que acabou de rodar. As saidas dele que faltam (ou
estao vazias, ou ilegiveis) sao listadas e o codigo de saida e 1 - a tarefa
que morreu aparece aqui, e nao como umas linhas a menos que ninguem nota.

No log sai tambem o resumo legivel: por cromossomo, a contencao em cada
especie e a maior (o da submissao, com --manifesto; senao o de tudo, ate
--mostra blocos).
"""
from __future__ import annotations

import argparse
import csv
import os
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from inteiro import CAMPOS  # noqa: E402  (o cabecalho e o do inteiro.py)

R_SAIDA = re.compile(r"_k\d+_sc\d+\.tsv$")
ORDEM_CONJUNTOS = ["normal", "uniform", "exclusivos", "normalizado",
                   "exclusivos_normalizado", "repetitivo", "repetitivo_normalizado"]


def log(etapa: str, msg: str, nivel: str = "INFO") -> None:
    print(f"{nivel} [{etapa}] {msg}", flush=True)


def le_saida(p: Path) -> list:
    with p.open(encoding="utf-8", newline="") as fh:
        leitor = csv.DictReader(fh, delimiter="\t")
        if leitor.fieldnames != CAMPOS:
            raise ValueError("o cabecalho nao e o do inteiro.py")
        return list(leitor)


def chave_natural(s: str):
    """Chr2 antes de Chr10."""
    return [int(x) if x.isdigit() else x.lower() for x in re.split(r"(\d+)", s or "")]


def _int(x) -> int:
    try:
        return int(x)
    except (TypeError, ValueError):
        return 0


def chave_linha(d: dict, especies):
    conj = d.get("conjunto", "")
    esp = d.get("especie", "")
    return (ORDEM_CONJUNTOS.index(conj) if conj in ORDEM_CONJUNTOS else len(ORDEM_CONJUNTOS),
            conj, (d.get("genoma") or "").lower(), chave_natural(d.get("cromossomo", "")),
            _int(d.get("k")), _int(d.get("scaled")),
            especies.index(esp) if esp in especies else len(especies), esp,
            d.get("catalogo", ""))


def grava(tabela: Path, linhas) -> None:
    tabela.parent.mkdir(parents=True, exist_ok=True)
    tmp = tabela.with_name(f".{tabela.name}.{os.getpid()}.tmp")
    with tmp.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=CAMPOS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(linhas)
    os.replace(tmp, tabela)


def resumo(linhas, especies, mostra: int) -> None:
    """Por cromossomo (e conjunto): uma linha por k x scaled, a contencao em
    cada especie e a maior. Empate no maximo e 'empate', nao uma escolha."""
    blocos = {}
    for d in linhas:
        b = (d["conjunto"], d["genoma"], d["cromossomo"])
        blocos.setdefault(b, {}).setdefault((_int(d["k"]), _int(d["scaled"])), {})[
            d["especie"]] = float(d["contencao"])
    if not blocos:
        return
    presentes = sorted({e for b in blocos.values() for v in b.values() for e in v},
                       key=lambda e: (especies.index(e) if e in especies else len(especies), e))
    larg = max(11, max(len(e) for e in presentes) + 2)
    chaves = sorted(blocos, key=lambda b: (
        ORDEM_CONJUNTOS.index(b[0]) if b[0] in ORDEM_CONJUNTOS else len(ORDEM_CONJUNTOS),
        b[0], b[1].lower(), chave_natural(b[2])))
    for b in chaves[:mostra]:
        conj, gen, crom = b
        log("resumo", f"{conj or '(sem conjunto)'} | {crom} ({gen})")
        log("resumo", "     k  scaled" + "".join(e.rjust(larg) for e in presentes) + "  maior")
        for (k, sc) in sorted(blocos[b]):
            v = blocos[b][(k, sc)]
            cel = "".join((f"{v[e]:.5f}" if e in v else "-").rjust(larg) for e in presentes)
            topo = max(v.values()) if v else 0.0
            quem = [e for e, x in v.items() if x == topo]
            log("resumo", f"{k:6d} {sc:7d}{cel}  {quem[0] if len(quem) == 1 else 'empate'}")
    if len(chaves) > mostra:
        log("resumo", f"... e mais {len(chaves) - mostra} bloco(s) - a tabela tem tudo")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="Junta os TSV do ./kamces inteiro numa tabela so.")
    ap.add_argument("--raiz", type=Path, required=True,
                    help="INTEIRO_DIR: as saidas estao em <raiz>/<conjunto>/<cromossomo>/.")
    ap.add_argument("--tabela", type=Path, required=True, help="A tabela unica a gravar.")
    ap.add_argument("--manifesto", type=Path, default=None,
                    help="O manifesto da submissao: as saidas dele que faltam sao listadas.")
    ap.add_argument("--especies", nargs="+", default=[],
                    help="A ordem das especies na tabela e no resumo.")
    ap.add_argument("--mostra", type=int, default=12,
                    help="Quantos blocos (cromossomo x conjunto) o resumo mostra (padrao: 12).")
    a = ap.parse_args(argv)

    if not a.raiz.is_dir():
        log("tabela", f"{a.raiz} nao existe: nada rodou ainda", "ERROR")
        return 1
    arquivos = sorted(p for p in a.raiz.glob("*/*/*.tsv")
                      if not p.name.startswith(".") and R_SAIDA.search(p.name))
    linhas, ruins, lidas = [], {}, {}
    for p in arquivos:
        try:
            ls = le_saida(p)
        except (OSError, ValueError, csv.Error, UnicodeDecodeError) as exc:
            ruins[str(p)] = str(exc)
            continue
        if not ls:
            ruins[str(p)] = "sem linhas"
            continue
        lidas[str(p)] = ls
        linhas.extend(ls)
    linhas.sort(key=lambda d: chave_linha(d, a.especies))
    grava(a.tabela, linhas)
    log("tabela", f"{len(linhas)} linha(s) de {len(lidas)} saida(s) -> {a.tabela}")
    for p, motivo in list(ruins.items())[:10]:
        log("tabela", f"ignorada ({motivo}): {p}")
    if len(ruins) > 10:
        log("tabela", f"... e mais {len(ruins) - 10} ignorada(s)")

    rc = 0
    desta = linhas
    if a.manifesto is not None:
        esperados = []
        try:
            with a.manifesto.open(encoding="utf-8") as fh:
                for linha in fh:
                    campos = linha.rstrip("\n").split("\t")
                    if len(campos) >= 2 and campos[1]:
                        # Path(): o mesmo caminho que o glob da (sem // nem /
                        # no fim, que um INTEIRO_DIR com barra final daria)
                        esperados.append(str(Path(campos[1])))
        except OSError as exc:
            log("tabela", f"nao consegui ler o manifesto {a.manifesto}: {exc}", "ERROR")
            return 1
        faltam = [e for e in esperados if e not in lidas]
        desta = [d for e in esperados if e in lidas for d in lidas[e]]
        if faltam:
            rc = 1
            log("tabela", f"{len(faltam)} de {len(esperados)} saida(s) desta submissao "
                          "faltam (a tarefa morreu? veja o log do inteiro):", "ERROR")
            for e in faltam[:10]:
                log("tabela", f"  falta: {e}" + (f" ({ruins[e]})" if e in ruins else ""))
            if len(faltam) > 10:
                log("tabela", f"  ... e mais {len(faltam) - 10}")
        else:
            log("tabela", f"as {len(esperados)} saida(s) desta submissao estao na tabela")
    resumo(desta, a.especies, a.mostra)
    return rc


if __name__ == "__main__":
    raise SystemExit(main())
