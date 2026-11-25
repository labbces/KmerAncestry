#!/usr/bin/env python3
"""
Filtra zips por VALIDADE, e nao por tamanho.

Um manysketch interrompido deixa um zip truncado: ele tem bytes, passa em
qualquer teste de `[ -s arquivo ]`, e so estoura la na frente, no `sig merge`.
O `zipfile.is_zipfile` le o indice no fim do arquivo - custa quase nada e pega
exatamente esse caso.

Dois modos:

    python3 zips_ok.py a.zip b.zip ...   # imprime os caminhos que abrem
    python3 zips_ok.py --dir <pasta>     # imprime os NOMES que abrem na pasta

Sem argumentos, le os caminhos da entrada padrao, um por linha.
"""
from __future__ import annotations

import sys
import zipfile
from pathlib import Path


def serve(caminho: Path) -> bool:
    try:
        return caminho.stat().st_size > 0 and zipfile.is_zipfile(caminho)
    except OSError:
        return False


def main() -> int:
    argv = sys.argv[1:]
    if argv and argv[0] == "--dir":
        if len(argv) < 2:
            print("uso: zips_ok.py --dir <pasta>", file=sys.stderr); return 2
        pasta = Path(argv[1])
        if not pasta.is_dir():
            return 0                      # pasta ainda nao existe: nada valido
        for c in sorted(pasta.glob("*.zip")):
            if not c.name.startswith(".") and serve(c):
                print(c.name)
        return 0
    alvos = argv or [l.strip() for l in sys.stdin if l.strip()]
    for a in alvos:
        if serve(Path(a)):
            print(a)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
