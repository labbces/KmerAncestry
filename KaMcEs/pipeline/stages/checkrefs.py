#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
checkrefs.py - confere se o sliding vai ENCONTRAR as assinaturas de referencia.

Usa exatamente a mesma funcao de busca do sliding.py
(build_reference_candidates), entao o que passa aqui passa la.

  python3 checkrefs.py --catalogs-dir DIR --species officinarum robustum ... \\
                       --ks 7 19 31 --scaleds 200 500 1000

Sai com codigo 1 se faltar qualquer combinacao.
"""
from __future__ import annotations

import argparse
import itertools
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "lib"))
import sliding


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--catalogs-dir", type=Path, required=True)
    ap.add_argument("--species", nargs="+", required=True)
    ap.add_argument("--ks", nargs="+", type=int, required=True)
    ap.add_argument("--scaleds", nargs="+", type=int, required=True)
    a = ap.parse_args()

    print("=" * 72)
    print(" Assinaturas de referencia: o sliding consegue encontrar?")
    print("=" * 72)
    print(" pasta: %s" % a.catalogs_dir)

    if not a.catalogs_dir.is_dir():
        print("\n ERRO: a pasta nao existe.", file=sys.stderr)
        return 1

    presentes = sorted(p.name for p in a.catalogs_dir.iterdir() if p.is_file())
    print(" arquivos: %d" % len(presentes))

    faltando, achados = [], []
    for sp, k, sc in itertools.product(a.species, a.ks, a.scaleds):
        cands = sliding.build_reference_candidates(a.catalogs_dir, sp, k, sc)
        hit = next((c for c in cands if c.exists()), None)
        if hit:
            achados.append((sp, k, sc, hit.name))
        else:
            faltando.append((sp, k, sc, [c.name for c in cands]))

    total = len(achados) + len(faltando)
    print("-" * 72)
    print("  encontradas : %d de %d" % (len(achados), total))
    print("  faltando    : %d" % len(faltando))
    print("=" * 72)

    if achados:
        print("\n exemplos do que casou:")
        for sp, k, sc, nome in achados[:4]:
            print("   %-12s k=%-3d scaled=%-5d -> %s" % (sp, k, sc, nome))

    if faltando:
        sp, k, sc, cands = faltando[0]
        print("\n NAO ENCONTREI, por exemplo, %s k=%d scaled=%d." % (sp, k, sc))
        print(" O sliding aceitaria qualquer um destes nomes:")
        for c in cands[:8]:
            print("   %s" % c)
        print("\n O que existe na pasta (primeiros 12):")
        for n in presentes[:12]:
            print("   %s" % n)
        if len(presentes) > 12:
            print("   ... e mais %d" % (len(presentes) - 12))
        print("\n Se os nomes vierem do merge.sh antigo (algo como")
        print(" 'officinarum_7.zip.sig'), renomeie para o padrao acima, ou")
        print(" regere os catalogos com  ./kamces catalogs  (o singlesketch")
        print(" ja grava no formato certo).")
        print("\n Renomeacao em massa, conferindo antes de aplicar:")
        print("   cd %s" % a.catalogs_dir)
        print("   for f in *.sig; do echo \"$f\"; done      # veja o padrao")
        return 1

    print("\n Todas as %d combinacoes foram encontradas." % total)
    return 0


if __name__ == "__main__":
    sys.exit(main())
