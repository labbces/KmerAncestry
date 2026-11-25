#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
limpar.py - remove arquivos que nao sao Parquet de uma arvore ja convertida,
            mas SO quando o Parquet equivalente ja existe e tem linhas.

A trava e o ponto todo: um CSV perdido na arvore de Parquet costuma ter dados
de verdade (foi gerado por um sliding que escreveu no formato errado). Apagar
antes de regerar perde o trabalho. Aqui, nada e removido sem que o substituto
esteja no lugar e legivel.

  python3 limpar.py --dir DIR                 # so lista, nao apaga
  python3 limpar.py --dir DIR --apagar        # apaga o que for seguro
  python3 limpar.py --dir DIR --apagar --sim  # sem perguntar
"""
from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path


def parquet_util(path: Path):
    """(existe_e_tem_linhas, n_linhas_ou_None)."""
    if not path.exists():
        return False, None
    try:
        import pyarrow.parquet as pq
    except ImportError:
        # Sem pyarrow, exigimos ao menos um arquivo nao-trivial com o magic.
        try:
            with path.open("rb") as fh:
                if fh.read(4) != b"PAR1":
                    return False, None
            return path.stat().st_size > 1024, None
        except OSError:
            return False, None
    try:
        n = pq.ParquetFile(str(path)).metadata.num_rows
        return n > 0, n
    except Exception:
        return False, None


def human(n):
    for u in ("B", "KiB", "MiB", "GiB"):
        if abs(n) < 1024:
            return "%.1f %s" % (n, u)
        n /= 1024.0
    return "%.1f TiB" % n


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", type=Path, action="append", required=True,
                    help="Arvore a limpar. Pode repetir.")
    ap.add_argument("--apagar", action="store_true",
                    help="Sem isto, apenas lista.")
    ap.add_argument("--sim", action="store_true", help="Nao perguntar.")
    ap.add_argument("--sufixos", nargs="+", default=[".csv", ".tsv", ".txt"])
    a = ap.parse_args()

    seguros, presos = [], []
    for raiz in a.dir:
        if not raiz.is_dir():
            print("aviso: %s nao existe, pulando" % raiz)
            continue
        for p in sorted(raiz.rglob("*")):
            if not p.is_file() or p.name.startswith("."):
                continue
            if p.suffix.lower() not in a.sufixos:
                continue
            equivalente = p.with_suffix(".parquet")
            ok, n = parquet_util(equivalente)
            (seguros if ok else presos).append((p, equivalente, n))

    print("=" * 74)
    print(" LIMPEZA: arquivos que nao sao Parquet numa arvore de Parquet")
    print("=" * 74)
    for raiz in a.dir:
        print(" arvore: %s" % raiz)
    print("-" * 74)
    print("  seguros para apagar : %d   (o .parquet existe e tem linhas)" % len(seguros))
    print("  a MANTER            : %d   (sem .parquet valido ao lado)" % len(presos))
    print("=" * 74)

    if presos:
        print("\n NAO serao apagados - regere estes antes:")
        for p, eq, _ in presos[:10]:
            print("   %s" % p)
            print("     falta: %s" % eq.name)
        if len(presos) > 10:
            print("   ... e mais %d" % (len(presos) - 10))
        print("\n   ./kamces refazer --submit     # regera no formato certo")

    if not seguros:
        print("\n Nada seguro para apagar agora.")
        return 0 if not presos else 1

    total = sum(p.stat().st_size for p, _, _ in seguros)
    print("\n Seguros (%s no total):" % human(total))
    for p, eq, n in seguros[:10]:
        print("   %s" % p)
        print("     substituido por %s (%s linhas)" % (eq.name, n if n is not None else "?"))
    if len(seguros) > 10:
        print("   ... e mais %d" % (len(seguros) - 10))

    if not a.apagar:
        print("\n Isto foi so uma listagem. Para apagar:")
        print("   ./kamces limpar --apagar")
        return 0

    if not a.sim:
        try:
            r = input("\n Apagar os %d arquivo(s) seguros? [s/N] " % len(seguros))
        except EOFError:
            r = ""
        if r.strip().lower() != "s":
            print(" Nada apagado.")
            return 0

    n_ok = 0
    for p, _, _ in seguros:
        try:
            os.unlink(p)
            n_ok += 1
        except OSError as exc:
            print(" falhou apagar %s: %s" % (p, exc), file=sys.stderr)
    print("\n %d arquivo(s) apagados, %s liberados." % (n_ok, human(total)))
    if presos:
        print(" %d ainda aguardando o Parquet equivalente." % len(presos))
    return 0


if __name__ == "__main__":
    sys.exit(main())
