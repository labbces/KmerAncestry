#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
consolidar.py - junta as PARTES de uma saida do sliding no arquivo final.

POR QUE ISTO EXISTE SEPARADO DO SLIDING
---------------------------------------
Uma corrida interrompida deixa a saida numa pasta `.parts`. Quando essas
partes ja contem TODAS as janelas do cromossomo, nao ha uma unica comparacao a
calcular: falta so concatenar. Fazer isso pelo caminho do sliding custa
carregar os catalogos de referencia inteiros na memoria antes de qualquer
coisa - no scaled 200 foram ~20 GB de RSS e 8 minutos para 299 milhoes de
hashes - para no fim so juntar arquivos.

Aqui nao se abre sketch nenhum. Nao se importa sourmash. O que se le sao as
proprias partes, e o que se escreve e o arquivo final.

A CONCATENACAO E A MESMA
------------------------
Este script NAO reimplementa nada: ele chama
`parquetio.RowWriter.consolidate()`, exatamente a funcao que roda no fim de
toda tarefa bem-sucedida do sliding. O que muda e quem chama e quando.

    python3 consolidar.py --saida .../Chr01_Hap1_k19_sc200.parquet \\
        [--references a,b,c,d] [--no-sort]

DUAS SALVAGUARDAS
-----------------
1. Se a pasta `.parts` nao existir, o script NAO faz nada e sai com 0. O
   RowWriter CRIA a pasta de partes no construtor, e uma `.parts` vazia
   deixada para tras faz a conferencia seguinte ler "RESTO" onde nao ha resto
   nenhum - um estado inventado por quem foi conferir.
2. A troca do arquivo final e atomica (os.replace) e as partes so somem depois
   dela. Se algo falhar no meio, as partes continuam onde estao e nada se
   perde.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

AQUI = Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI))                       # para achar o sliding
sys.path.insert(0, str(AQUI.parent / "lib"))        # para achar o parquetio

import parquetio                                    # noqa: E402


def log(etapa: str, msg: str) -> None:
    print(f"INFO [{etapa}] {msg}", flush=True)


def colunas_do_sliding() -> list:
    """A lista de colunas vem do sliding, nao de uma copia daqui.

    Duas listas de colunas no pacote foi exatamente o defeito que um dia fez o
    Arrow recusar a escrita ("window_id como int64"): elas divergem sozinhas.
    Se por algum motivo o sliding nao importar, o consolidar diz isso e para -
    escrever Parquet com esquema adivinhado seria pior."""
    import sliding
    return list(sliding.OUTPUT_FIELDNAMES)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--saida", type=Path, required=True,
                    help="O caminho FINAL da saida (o .parquet), nao a pasta "
                         "de partes.")
    ap.add_argument("--references", default="",
                    help="Rotulos das referencias, separados por virgula. "
                         "Usado so para ordenar; nenhum sketch e aberto.")
    ap.add_argument("--no-sort", action="store_true",
                    help="Nao ordenar na consolidacao.")
    a = ap.parse_args()

    partes = Path(str(a.saida) + parquetio.PARTS_SUFFIX)
    if not partes.is_dir():
        log("consolidar", f"sem pasta de partes em {partes.name} - nada a fazer")
        return 0
    arquivos = sorted(partes.glob(parquetio.PART_GLOB))
    if not arquivos:
        log("consolidar", f"{partes.name} esta vazia - nada a fazer")
        return 0

    antes = a.saida.exists()
    log("consolidar", f"{len(arquivos)} parte(s) -> {a.saida}"
                      + ("  (havia um arquivo final: entra na juncao)" if antes else ""))

    ordem = [x for x in a.references.split(",") if x] or None
    escritor = parquetio.RowWriter(a.saida, colunas_do_sliding())
    try:
        resumo = escritor.consolidate(reference_order=ordem, sort=not a.no_sort)
    finally:
        # O close() nao pode desfazer nada: a essa altura o final ja foi
        # trocado por os.replace, ou nao foi trocado e as partes seguem la.
        try:
            escritor.close()
        except Exception:
            pass

    if not resumo.get("parts"):
        print(f"ERROR [consolidar] nada foi consolidado em {a.saida}",
              file=sys.stderr)
        return 1
    log("consolidar", f"{resumo['parts']} fonte(s) -> {resumo['rows']} linha(s)"
                      + (", ordenadas" if resumo.get("sorted") else "")
                      + f" (modo {resumo.get('modo', '?')})")
    if not a.saida.exists():
        print(f"ERROR [consolidar] {a.saida} nao existe depois de consolidar",
              file=sys.stderr)
        return 1
    if partes.is_dir():
        # consolidate() remove a pasta; se sobrou, e uma .parts vazia recriada
        # pelo construtor do RowWriter - tirar daqui evita que a conferencia
        # seguinte a leia como RESTO.
        sobrou = sorted(partes.glob(parquetio.PART_GLOB))
        if sobrou:
            print(f"ERROR [consolidar] {len(sobrou)} parte(s) sobraram em "
                  f"{partes}", file=sys.stderr)
            return 1
        try:
            partes.rmdir()
            log("consolidar", "pasta de partes vazia removida")
        except OSError:
            pass
    log("consolidar", f"pronto: {a.saida}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
