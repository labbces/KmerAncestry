#!/usr/bin/env python3
"""
Quantas tarefas de catalogs-ms cabem num teto de disco.

Cada tarefa segura UM par de FASTQ enquanto esboca, e apaga em seguida. O pico
do estagio e entao a soma dos acessos que estiverem baixando ao mesmo tempo -
ou seja, o -tc do array. Este script responde qual -tc cabe no teto no PIOR
CASO: os N maiores acessos simultaneos.

Os tamanhos vem de stages/tamanhos_acessos.tsv (coluna Bytes do SraRunTable) e
NAO entram em conta nenhuma de k-mer: servem so para dimensionar a fila.

    ./kamces catalogs-ms            # usa isto sozinho
    python3 planejar_disco.py --teto-gb 1000 --pendentes lista.txt
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

AQUI = Path(__file__).resolve().parent
TABELA = AQUI / "tamanhos_acessos.tsv"


def carrega() -> dict[str, int]:
    tam: dict[str, int] = {}
    if not TABELA.exists():
        return tam
    for linha in TABELA.read_text(encoding="utf-8").splitlines():
        if not linha or linha.startswith("#"):
            continue
        partes = linha.split("\t")
        if len(partes) >= 2 and partes[1].strip().isdigit():
            tam[partes[0].strip()] = int(partes[1])
    return tam


def main() -> int:
    p = argparse.ArgumentParser(description="Quantas tarefas cabem no teto de disco.")
    p.add_argument("--teto-gb", type=float, required=True)
    p.add_argument("--folga", type=float, default=1.3,
                   help="Fator sobre o tamanho da tabela. O .gz do servidor pode "
                        "nao ter exatamente os Bytes que o SRA reporta. Padrao: 1.3")
    p.add_argument("--pendentes", type=Path, default=None,
                   help="Arquivo com um acesso por linha (so os que faltam). "
                        "Sem ele, considera todos os da tabela.")
    p.add_argument("--maximo", type=int, default=0,
                   help="Teto adicional (ex.: o MAX_JOBS da fila).")
    p.add_argument("--quieto", action="store_true", help="So o numero.")
    a = p.parse_args()

    tam = carrega()
    if not tam:
        # Sem tabela nao da para dimensionar: devolve 1, que e sempre seguro.
        if not a.quieto:
            print("AVISO: tamanhos_acessos.tsv ausente; usando -tc 1 por seguranca",
                  file=sys.stderr)
        print(1)
        return 0

    if a.pendentes and a.pendentes.exists():
        querem = [l.strip() for l in a.pendentes.read_text().splitlines() if l.strip()]
        tamanhos = sorted((tam[x] for x in querem if x in tam), reverse=True)
        sem_tabela = [x for x in querem if x not in tam]
    else:
        tamanhos = sorted(tam.values(), reverse=True)
        sem_tabela = []

    if not tamanhos:
        print(a.maximo if a.maximo > 0 else 1)
        return 0

    # Quem nao esta na tabela conta como o MAIOR conhecido: nunca subestimar.
    maior = max(tamanhos)
    tamanhos = sorted(tamanhos + [maior] * len(sem_tabela), reverse=True)

    teto = a.teto_gb * 1e9
    acum = 0.0
    cabem = 0
    for t in tamanhos:
        acum += t * a.folga
        if acum > teto:
            break
        cabem += 1

    if cabem < 1:
        cabem = 1          # uma tarefa sempre roda; o job confere o disco sozinho
    if a.maximo > 0:
        cabem = min(cabem, a.maximo)

    if not a.quieto:
        pior = sum(sorted(tamanhos, reverse=True)[:cabem]) * a.folga
        print(f"pendentes: {len(tamanhos)} acesso(s)"
              f"{f' ({len(sem_tabela)} sem tamanho na tabela, contados como o maior)' if sem_tabela else ''}",
              file=sys.stderr)
        print(f"maior acesso: {maior/1e9:.0f} GB   teto: {a.teto_gb:.0f} GB   "
              f"folga: {a.folga:g}x", file=sys.stderr)
        print(f"-tc {cabem}: pior caso {pior/1e9:.0f} GB de {a.teto_gb:.0f} GB",
              file=sys.stderr)
    print(cabem)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
