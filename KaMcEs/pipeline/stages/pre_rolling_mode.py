#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
pre_rolling_mode.py - UMA JANELA POR LINHA, com a especie vencedora.

O .parquet do sliding tem uma linha por janela x catalogo: quatro linhas por
janela, uma por especie. Aqui cada janela vira UMA linha, com a especie de
MAIOR contencao (window_containment_in_reference). E uma copia reduzida do
Parquet, feita para a analise seguinte (a moda movel olha a sequencia de
vencedoras ao longo do cromossomo).

Colunas do CSV, nesta ordem:

  record_id                        o registro do FASTA (cabecalho)
  window_size, step, ksize, scaled a janela, o passo, o k e o scaled
  start, end                       a janela, 1-based e com as duas pontas
  window_containment_in_reference  a contencao da vencedora (o maximo da janela)
  species                          a especie vencedora

  scaled = common_scaled do Parquet (o scaled em que os catalogos foram
  comparados); start e end = start_1based e end_1based. A especie e a RAIZ do
  nome do catalogo (barberi_normalizado -> barberi), pela mesma regra do
  inteiro.py (especie_de).

AS REGRAS DA VENCEDORA SAO AS DA PINTURA (pintura.R, vencedoras()):
  - "empate": duas ou mais especies com EXATAMENTE o mesmo valor maximo. Nao ha
    vencedora, e escolher uma seria inventar. Em k pequeno isso e comum: 2,7%
    das janelas do AP85 Chr1A em k=19 (janela de 1 Mb), 0,5% em k=50;
  - NA: janela sem nenhum hash (window_hash_count = 0, um trecho de N) ou com
    um valor que nao e numero. A contencao vai como esta no Parquet.

SO ALGUMAS ESPECIES NA DISPUTA (--disputa officinarum spontaneum; o ./kamces
pre-rolling-mode --so-of-sp, pedido do Yuri em 14/12): so os catalogos dessas
especies entram na escolha da vencedora. Os outros (robustum, barberi) ficam
de fora da janela inteira: nao vencem, nao empatam e nao tornam a janela NA.
A contencao do CSV e a maior entre os da disputa. As regras sao as mesmas:
"empate" quando os da disputa dividem exatamente o maximo, NA sem hash. O
./kamces grava esses CSV numa arvore propria (<conjunto>_of_sp).

As linhas saem na ordem dos registros no Parquet e, dentro de cada um, pelo
inicio da janela. Cada janela tem que ter uma linha por catalogo; se faltar
uma, o arquivo e recusado (Parquet truncado: rode o ./kamces refazer).

Uso (o pre_rolling_mode.job monta a linha a partir do manifesto):

  python3 pre_rolling_mode.py --pasta INDEXES_DIR/Chr01_Hap1 --saida SAIDA/Chr01_Hap1 \\
      [--w 10000 --d 100] [--ks 19 31] [--scaleds 500] [--especies officinarum ...]
      [--disputa officinarum spontaneum]

--pasta tambem aceita um .parquet so. Saida: um CSV por .parquet, com o mesmo
nome (.csv no lugar de .parquet), escrito num temporario e renomeado no fim:
um CSV pela metade nunca fica com o nome final.
"""
from __future__ import annotations

import argparse
import csv
import os
import re
import sys
import traceback
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from inteiro import especie_de  # noqa: E402  (a raiz do nome do catalogo)

COLUNAS = ["record_id", "window_size", "step", "ksize", "scaled", "start", "end",
           "window_containment_in_reference", "species"]

# Coluna do CSV -> colunas aceitas no Parquet, a primeira que existir. Os
# nomes do KaMcEs vem primeiro; os outros sao os do kamces novo.
FONTES = {
    "record_id": ("record_id",),
    "window_size": ("window_size",),
    "step": ("step",),
    "ksize": ("ksize",),
    "scaled": ("common_scaled", "scaled"),
    "start": ("start_1based", "start"),
    "end": ("end_1based", "end"),
    "reference_name": ("reference_name",),
    "window_containment_in_reference": ("window_containment_in_reference",),
}
CONSTANTES = ("window_size", "step", "ksize", "scaled")   # um valor por arquivo
EMPATE = "empate"
NOME = re.compile(r"_k(\d+)_sc(\d+)(_w(\d+)_d(\d+))?\.parquet$")


class Recusado(Exception):
    """Um arquivo que nao da para reduzir; os outros da pasta continuam."""


def log(etapa: str, msg: str, nivel: str = "INFO") -> None:
    # o formato do resto do KaMcEs ('INFO [etapa] ...'), que o monitorar le
    print(f"{nivel} [{etapa}] {msg}", flush=True)


def parse_args(argv=None):
    p = argparse.ArgumentParser(
        description="Uma linha por janela, com a especie de maior contencao (CSV).")
    p.add_argument("--pasta", required=True,
                   help="pasta de um cromossomo na arvore do sliding, ou um .parquet")
    p.add_argument("--saida", required=True, help="pasta onde os CSV sao escritos")
    p.add_argument("--w", type=int, help="so os *_w<w>_d<d>.parquet desta janela (pb)")
    p.add_argument("--d", type=int, help="o passo da janela (pb); vai junto com --w")
    p.add_argument("--ks", type=int, nargs="+", help="so estes k (padrao: todos)")
    p.add_argument("--scaleds", type=int, nargs="+", help="so estes scaled (padrao: todos)")
    p.add_argument("--especies", nargs="+",
                   default=["officinarum", "robustum", "spontaneum", "barberi"],
                   help="as especies (o SPECIES do config): a raiz do nome de cada catalogo")
    p.add_argument("--disputa", nargs="+", metavar="ESPECIE",
                   help="so os catalogos destas especies disputam a janela "
                        "(ex.: --disputa officinarum spontaneum); os outros ficam de fora")
    args = p.parse_args(argv)
    if (args.w is None) != (args.d is None):
        p.error("--w e --d vao juntos")
    if args.disputa is not None:
        if len(args.disputa) < 2 or len(set(args.disputa)) != len(args.disputa):
            p.error("--disputa precisa de duas ou mais especies diferentes")
        fora = [e for e in args.disputa if e not in args.especies]
        if fora:
            p.error(f"--disputa: {', '.join(fora)} nao esta no --especies "
                    f"({' '.join(args.especies)})")
    return args


def arquivos_de(args) -> list:
    """Os .parquet pedidos: a janela pelo NOME (como na pintura), e o k e o
    scaled tambem pelo nome - o que fica de fora nem chega a ser aberto."""
    pasta = Path(args.pasta)
    if pasta.is_file():
        return [pasta]
    if not pasta.is_dir():
        raise Recusado(f"{pasta} nao existe")
    todos = sorted(p for p in pasta.glob("*.parquet") if not p.name.startswith("."))
    escolhidos = []
    for p in todos:
        m = NOME.search(p.name)
        if m is None:
            continue
        if args.w is not None and (m.group(3) is None or
                                   (int(m.group(4)), int(m.group(5))) != (args.w, args.d)):
            continue
        if args.ks and int(m.group(1)) not in args.ks:
            continue
        if args.scaleds and int(m.group(2)) not in args.scaleds:
            continue
        escolhidos.append(p)
    if not escolhidos:
        filtro = []
        if args.w is not None:
            filtro.append(f"janela _w{args.w}_d{args.d}")
        if args.ks:
            filtro.append("k " + ",".join(map(str, args.ks)))
        if args.scaleds:
            filtro.append("scaled " + ",".join(map(str, args.scaleds)))
        raise Recusado(f"nenhum .parquet{' de ' + ', '.join(filtro) if filtro else ''} "
                       f"em {pasta} ({len(todos)} .parquet na pasta)")
    return escolhidos


def le_parquet(caminho: Path) -> dict:
    """As colunas que interessam, como arrays numpy. Os textos (record_id e
    reference_name) viram codigos: (codigos, valores distintos), na ordem em
    que aparecem no arquivo."""
    import numpy as np
    import pyarrow as pa
    import pyarrow.compute as pc
    import pyarrow.parquet as pq

    existentes = set(pq.ParquetFile(str(caminho)).schema_arrow.names)
    nomes = {}
    for col, aceitas in FONTES.items():
        achada = next((a for a in aceitas if a in existentes), None)
        if achada is None:
            raise Recusado(f"falta a coluna {' ou '.join(aceitas)}")
        nomes[col] = achada
    tem_hash = "window_hash_count" in existentes
    lidas = list(nomes.values()) + (["window_hash_count"] if tem_hash else [])
    tabela = pq.read_table(str(caminho), columns=lidas)

    dados = {}
    for col, nome in nomes.items():
        coluna = tabela.column(nome)
        if col in ("record_id", "reference_name"):
            if pa.types.is_dictionary(coluna.type):   # texto gravado como fator
                coluna = coluna.cast(pa.string())
            codificada = pc.dictionary_encode(coluna.combine_chunks())
            dados[col] = (codificada.indices.to_numpy(zero_copy_only=False).astype(np.int64),
                          [str(v) for v in codificada.dictionary.to_pylist()])
        else:
            dados[col] = coluna.to_numpy()
    dados["window_hash_count"] = (tabela.column("window_hash_count").to_numpy()
                                  if tem_hash else None)
    dados["linhas"] = tabela.num_rows
    return dados


def uma_por_janela(dados: dict, especies, disputa=None) -> dict:
    """Uma linha por janela: a vencedora, pelas regras da pintura. Com disputa,
    so os catalogos dessas especies concorrem (ver o cabecalho)."""
    import numpy as np

    n = dados["linhas"]
    rec, registros = dados["record_id"]
    ref, catalogos = dados["reference_name"]
    if n == 0:
        raise Recusado("o arquivo nao tem linhas")
    n_cat = len(catalogos)
    if n % n_cat != 0:
        raise Recusado(f"{n} linhas nao e multiplo de {n_cat} catalogos: falta linha "
                       "de alguma janela (Parquet truncado?)")

    constantes = {}
    for col in CONSTANTES:
        v = dados[col]
        if v.min() != v.max():
            raise Recusado(f"{col} varia dentro do arquivo ({v.min()} a {v.max()})")
        constantes[col] = int(v[0])

    # registro (na ordem do arquivo), inicio da janela, catalogo
    ordem = np.lexsort((ref, dados["start"], rec))
    rec, inicio, ref = rec[ordem], dados["start"][ordem], ref[ordem]
    fim = dados["end"][ordem]
    cont = dados["window_containment_in_reference"][ordem].astype(np.float64)
    n_jan = n // n_cat
    # uma janela = n_cat linhas seguidas (codigos 0, 1, ... do catalogo, nessa
    # ordem), do mesmo registro, com o mesmo inicio e o mesmo fim
    Reg, Ini, Cat, Fim = (x.reshape(n_jan, n_cat) for x in (rec, inicio, ref, fim))
    if ((Reg != Reg[:, :1]).any() or (Ini != Ini[:, :1]).any() or (Fim != Fim[:, :1]).any()
            or (Cat != np.arange(n_cat)).any()):
        raise Recusado(f"nem toda janela tem uma linha de cada um dos {n_cat} catalogos "
                       "(Parquet truncado ou duplicado?)")

    raiz = [especie_de(c, especies) for c in catalogos]
    # Quem disputa: todos os catalogos, ou so os das especies do --disputa. A
    # coluna c de M e o catalogo c (conferido acima).
    if disputa:
        faltam = [e for e in disputa if e not in raiz]
        if faltam:
            raise Recusado(f"--disputa: nenhum catalogo de {', '.join(faltam)} neste arquivo "
                           f"(ha: {', '.join(catalogos)})")
        sel = np.array([c for c in range(n_cat) if raiz[c] in disputa], dtype=np.int64)
    else:
        sel = np.arange(n_cat, dtype=np.int64)
    M = cont.reshape(n_jan, n_cat)[:, sel]
    ruim = (~np.isfinite(M)).any(axis=1)
    M = np.where(np.isfinite(M), M, -np.inf)
    topo = M.max(axis=1)
    no_topo = M == topo[:, None]
    n_topo = no_topo.sum(axis=1)
    vence = sel[no_topo.argmax(axis=1)]                    # a 1a no topo
    sem_dado = ruim.copy()
    if dados["window_hash_count"] is not None:
        sem_dado |= dados["window_hash_count"][ordem].reshape(n_jan, n_cat)[:, 0] == 0

    rotulo = np.array(raiz + [EMPATE, None], dtype=object)
    escolha = np.where(n_topo > 1, len(raiz), vence)
    escolha = np.where(sem_dado, len(raiz) + 1, escolha)
    contencao = np.where(ruim, np.nan, topo)
    return {
        "record_id": np.array(registros, dtype=object)[Reg[:, 0]],
        "start": Ini[:, 0], "end": Fim[:, 0],
        "window_containment_in_reference": contencao,
        "species": rotulo[escolha],
        "constantes": constantes,
        "catalogos": catalogos,
        "raiz": raiz,
        "empates": int((n_topo[~sem_dado] > 1).sum()),
        "sem_dado": int(sem_dado.sum()),
    }


def grava_csv(caminho: Path, j: dict) -> None:
    """Num temporario e depois os.replace: um CSV pela metade nunca fica com o
    nome final. NA como o R escreve (o read.csv e o pandas leem como faltante)."""
    caminho.parent.mkdir(parents=True, exist_ok=True)
    tmp = caminho.with_name(f".{caminho.name}.{os.getpid()}.tmp")
    c = j["constantes"]
    fixas = (c["window_size"], c["step"], c["ksize"], c["scaled"])
    try:
        with tmp.open("w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh, lineterminator="\n")
            w.writerow(COLUNAS)
            for rec, ini, fim, cont, esp in zip(
                    j["record_id"].tolist(), j["start"].tolist(), j["end"].tolist(),
                    j["window_containment_in_reference"].tolist(), j["species"].tolist()):
                w.writerow((rec, *fixas, ini, fim,
                            "NA" if cont != cont else repr(cont),
                            "NA" if esp is None else esp))
        os.replace(tmp, caminho)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise


def roda(args) -> int:
    saida = Path(args.saida)
    arquivos = arquivos_de(args)
    log("inicio", f"{len(arquivos)} arquivo(s) de {args.pasta} -> {saida}")
    if args.disputa:
        log("disputa", f"so {', '.join(args.disputa)} disputam cada janela; os outros "
                       "catalogos ficam de fora")
    falhas = 0
    for arq in arquivos:
        destino = saida / (arq.name[: -len(".parquet")] + ".csv")
        try:
            j = uma_por_janela(le_parquet(arq), args.especies, args.disputa)
        except Recusado as exc:
            falhas += 1
            log(arq.name, f"RECUSADO: {exc}", "ERROR")
            continue
        except Exception as exc:               # noqa: BLE001  (Parquet ilegivel)
            falhas += 1
            log(arq.name, f"RECUSADO: nao deu para ler ({type(exc).__name__}: {exc})", "ERROR")
            continue
        grava_csv(destino, j)
        n_jan = len(j["start"])
        pares = ", ".join(f"{c}->{r}" for c, r in zip(j["catalogos"], j["raiz"]))
        log(arq.name, f"{n_jan:,} janelas ({pares}); empate {j['empates']:,} "
                      f"({100 * j['empates'] / n_jan:.2f}%), sem dado {j['sem_dado']:,} "
                      f"-> {destino}")
    if falhas:
        log("fim", f"{falhas} de {len(arquivos)} arquivo(s) recusado(s) (veja acima)", "ERROR")
        return 1
    log("fim", f"{len(arquivos)} CSV em {saida}")
    return 0


def main(argv=None) -> int:
    args = parse_args(argv)
    try:
        return roda(args)
    except Recusado as exc:
        log("pre-rolling-mode", str(exc), "ERROR")
        return 1
    except KeyboardInterrupt:
        log("pre-rolling-mode", "interrompido (usuario ou fila)", "ERROR")
        return 130
    except Exception as exc:                   # noqa: BLE001
        log("inesperado", f"{type(exc).__name__}: {exc}", "ERROR")
        traceback.print_exc()
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
