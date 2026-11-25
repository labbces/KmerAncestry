#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
inteiro.py - o CROMOSSOMO INTEIRO contra cada catalogo de referencia, sem janela.

O sliding mede quanto de cada JANELA esta em cada catalogo. Aqui a janela e o
cromossomo todo: um esboco so e, para cada catalogo,

    contencao = |cromossomo ∩ catalogo| / |cromossomo|

em hashes distintos - a mesma conta do window_containment_in_reference do
sliding, com o cromossomo no lugar da janela.

O MESMO ESBOCO DO SLIDING, pelas funcoes dele (importadas, nao copiadas):
  - o FASTA lido em blocos (iter_fasta_sequence_chunks), registro a registro:
    nenhum k-mer atravessa dois registros;
  - cada bloco hasheado de uma vez pelo sourmash (seq_to_hashes, force=True,
    bad_kmers_as_zeroes=True), com os k-1 anteriores na frente: o k-mer com N
    sai como 0 e fica de fora;
  - a semente vem dos catalogos, e so ficam os hashes <= max_hash do scaled;
  - os catalogos vem da cache .npy quando ela tem todos os desta combinacao
    (k, scaled), senao do .sig pelo sourmash - e entao a cache e gravada;
  - a contencao sai do compute_metrics do sliding.
Uma janela do tamanho do cromossomo, no sliding, daria o mesmo numero.

Uso (o inteiro.job monta a linha a partir do manifesto do ./kamces inteiro):

  python3 inteiro.py --fasta of_Chr01.fa --reference-dir CATALOGS_DIR \\
      --references officinarum_x,robustum_x,spontaneum_x,barberi_x \\
      --ksize 31 --scaled 500 --output of_Chr01_k31_sc500.tsv \\
      [--cache-dir CACHE_NPY] [--conjunto exclusivos_normalizado] \\
      [--genoma of] [--cromossomo of_Chr01] [--especies officinarum ...]

Saida: um TSV, uma linha por catalogo (as colunas de CAMPOS). A tabela unica,
com todas as tarefas, e o inteiro_tabela.py que monta.
"""
from __future__ import annotations

import argparse
import csv
import os
import sys
import traceback
from dataclasses import dataclass
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sliding  # noqa: E402  (o esboco e a metrica sao os do sliding)

PipelineError = sliding.PipelineError

CAMPOS = ["genoma", "cromossomo", "conjunto", "k", "scaled", "especie", "catalogo",
          "contencao", "hashes_em_comum", "hashes_cromossomo", "hashes_catalogo",
          "registros", "comprimento_pb", "kmers_validos", "fasta", "arquivo_catalogo"]

# Hashes guardados (com repeticao) antes de compactar em (hash, contagem). Em
# scaled 500 um cromossomo de 150 Mb da ~300 mil: nem chega perto. O teto e
# para scaled pequeno (scaled 1 = um hash por k-mer).
COMPACTAR_A_CADA = 20_000_000


class _Log:
    """O log das funcoes do sliding, sem o prefixo de porcentagem: aqui nao ha
    janelas para contar, e um '[  0.00%]' em toda linha pareceria tarefa
    parada. Mesmo formato do resto ('INFO [etapa] ...'), que o monitorar le."""

    def write(self, stage: str, message: str, level: str = "INFO") -> None:
        print(f"{level} [{stage}] {message}", flush=True)


def log(etapa: str, msg: str, nivel: str = "INFO") -> None:
    sliding._LOGGER.write(etapa, msg, nivel)


@dataclass(frozen=True)
class EsbocoCromossomo:
    """O cromossomo no papel da janela, para o compute_metrics do sliding: os
    atributos que ele le de uma WindowSketch, sem o dict (um cromossomo em
    scaled pequeno tem milhoes de hashes)."""

    hash_to_weight: object      # HashCatalog: len() e o numero de hashes
    arrays: tuple               # (hashes, pesos), como WindowSketch.arrays
    hash_count: int
    total_weight: float
    squared_weight_sum: float


def parse_args(argv=None) -> argparse.Namespace:
    ap = argparse.ArgumentParser(
        description=("O cromossomo inteiro contra cada catalogo de referencia: "
                     "um esboco so, a contencao |cromossomo & catalogo| / "
                     "|cromossomo|. O esboco e o do sliding.py."))
    ap.add_argument("--fasta", type=Path, required=True,
                    help="FASTA do cromossomo (texto ou .gz).")
    ap.add_argument("--reference-dir", type=Path, required=True,
                    help="Pasta dos catalogos ({rotulo}_{k}_scaled{N}.sig).")
    ap.add_argument("--references", required=True,
                    help="Rotulos dos catalogos, separados por virgula.")
    ap.add_argument("--ksize", "-k", type=int, required=True, help="Tamanho do k-mer.")
    ap.add_argument("--scaled", type=int, required=True,
                    help="O scaled, o do nome do .sig (_scaled<N>).")
    ap.add_argument("--output", type=Path, required=True, help="O TSV desta tarefa.")
    ap.add_argument("--cache-dir", type=Path, default=None,
                    help="A cache .npy dos catalogos (a mesma do sliding).")
    ap.add_argument("--sem-cache", action="store_true",
                    help="Ignora a cache .npy: nao le e nao grava.")
    ap.add_argument("--conjunto", default="",
                    help="O conjunto de referencia (exclusivos_normalizado, ...), para a tabela.")
    ap.add_argument("--genoma", default="",
                    help="O rotulo do genoma (of, sp, AP85); vazio = principal.")
    ap.add_argument("--cromossomo", default="",
                    help="O nome do cromossomo na tabela (padrao: o do FASTA).")
    ap.add_argument("--especies", nargs="+", default=list(sliding.DEFAULT_REFERENCE_NAMES),
                    help="As especies, para a coluna especie (a raiz do nome do catalogo).")
    ap.add_argument("--hash-chunk-size", type=int, default=sliding.DEFAULT_HASH_CHUNK_SIZE,
                    help="Bases por chamada ao sourmash (padrao: %(default)s).")
    return ap.parse_args(argv)


def confere(args) -> list:
    """Caminhos e numeros, antes de carregar qualquer catalogo."""
    if not args.fasta.is_file():
        raise PipelineError(f"o FASTA nao existe: {args.fasta}")
    if not args.reference_dir.is_dir():
        raise PipelineError(f"a pasta dos catalogos nao existe: {args.reference_dir}")
    if args.ksize <= 0:
        raise PipelineError("--ksize precisa ser > 0")
    if args.scaled <= 0:
        raise PipelineError("--scaled precisa ser > 0")
    if args.hash_chunk_size <= 0:
        raise PipelineError("--hash-chunk-size precisa ser > 0")
    nomes = [x.strip() for x in args.references.split(",") if x.strip()]
    if not nomes:
        raise PipelineError("--references vazio")
    if len(set(nomes)) != len(nomes):
        raise PipelineError(f"--references repete um rotulo: {args.references}")
    return nomes


def nome_do_fasta(fasta: Path) -> str:
    """O mesmo 'stem' do driver: Chr01.fa.gz -> Chr01."""
    nome = fasta.name
    if nome.endswith(".gz"):
        nome = nome[:-3]
    return nome.rsplit(".", 1)[0] if "." in nome else nome


def especie_de(catalogo: str, especies) -> str:
    """A raiz do nome do catalogo: officinarum_normalizado_filtrado_exclusivos
    -> officinarum. O nome mais longo que casar vence."""
    achadas = [e for e in especies if catalogo == e or catalogo.startswith(e + "_")]
    return max(achadas, key=len) if achadas else catalogo


def _compacta(pares):
    """[(hashes, contagens ou None = uma de cada)] -> (hashes unicos e
    ordenados, contagens)."""
    import numpy as np
    if not pares:
        return np.zeros(0, dtype=np.uint64), np.zeros(0, dtype=np.int64)
    h = np.concatenate([p[0] for p in pares])
    c = np.concatenate([p[1] if p[1] is not None else np.ones(p[0].size, dtype=np.int64)
                        for p in pares])
    if h.size == 0:
        return h.astype(np.uint64), c.astype(np.int64)
    ordem = np.argsort(h, kind="stable")
    h = h[ordem]
    c = c[ordem]
    inicio = np.flatnonzero(np.r_[True, h[1:] != h[:-1]])
    return h[inicio], np.add.reduceat(c, inicio)


def esboco_do_fasta(sourmash, fasta: Path, ksize: int, scaled: int, seed,
                    tamanho_bloco: int = sliding.DEFAULT_HASH_CHUNK_SIZE):
    """O esboco FracMinHash do FASTA inteiro: (hashes, contagens, info).

    hashes: uint64, ordenados e sem repeticao; contagens: quantas vezes cada um
    apareceu. info: registros, comprimento_pb e kmers_validos (os k-mers sem N,
    antes do corte do scaled).

    E o laco do iter_window_sketches do sliding sem as janelas: o mesmo hasher
    (a semente dos catalogos), o mesmo bloco com os k-1 anteriores na frente, o
    mesmo descarte do 0 (k-mer com N) e do hash acima do max_hash."""
    import numpy as np

    hasher = sliding.make_sourmash_minhash(sourmash=sourmash, ksize=ksize,
                                           scaled=scaled, seed=seed)
    max_hash = np.uint64(sliding.get_max_hash_for_scaled(scaled))
    pares = []
    pendentes, limite = 0, COMPACTAR_A_CADA
    registros = comprimento = validos = 0
    cauda = ""
    for evento, registro, posicao, seq in sliding.iter_fasta_sequence_chunks(
            fasta, tamanho_bloco):
        if evento == "record_start":
            registros += 1
            cauda = ""                 # nenhum k-mer atravessa dois registros
            continue
        comprimento += len(seq)
        entrada = cauda + seq
        if len(entrada) < ksize:
            cauda = entrada
            continue
        try:
            brutos = hasher.seq_to_hashes(entrada, force=True, bad_kmers_as_zeroes=True)
        except ValueError as exc:
            inicio = int(posicao) - len(cauda)
            raise PipelineError(f"nao consegui hashear {registro}:{inicio}-"
                                f"{inicio + len(entrada) - 1}: {exc}") from exc
        esperado = len(entrada) - ksize + 1
        if len(brutos) != esperado:
            raise PipelineError(f"o sourmash devolveu {len(brutos)} hashes para um bloco "
                                f"de {esperado} k-mers ({registro}:{posicao})")
        h = np.fromiter(brutos, dtype=np.uint64, count=esperado)
        del brutos
        bons = h != 0
        validos += int(np.count_nonzero(bons))
        h = h[bons & (h <= max_hash)]
        if h.size:
            pares.append((h, None))
            pendentes += int(h.size)
            if pendentes >= limite:
                pares = [_compacta(pares)]
                pendentes = int(pares[0][0].size)
                limite = max(COMPACTAR_A_CADA, 2 * pendentes)
        cauda = entrada[-(ksize - 1):] if ksize > 1 else ""
    hashes, contagens = _compacta(pares)
    return hashes, contagens, {"registros": registros, "comprimento_pb": comprimento,
                               "kmers_validos": validos}


def carrega_referencias(sourmash, args, nomes):
    """Os catalogos, como o sliding os carrega: da cache .npy quando ela tem
    todos; senao do .sig (e a cache e gravada para as proximas tarefas)."""
    refs = sliding.referencias_da_cache(args, nomes)
    if refs is not None:
        return refs
    carregadas = sliding.load_reference_metadata(
        sourmash=sourmash, reference_dir=args.reference_dir, reference_names=nomes,
        ksize=args.ksize, requested_scaled=args.scaled)
    refs = sliding.normalize_references(loaded_references=carregadas,
                                        common_scaled=args.scaled, ksize=args.ksize)
    del carregadas
    sliding.grava_cache_das_referencias(args, refs)
    sliding._solta_memoria()
    return refs


def grava_tsv(caminho: Path, linhas) -> None:
    """Num temporario e depois os.replace: quem le no meio (a tabela) nunca ve
    um arquivo pela metade."""
    caminho.parent.mkdir(parents=True, exist_ok=True)
    tmp = caminho.with_name(f".{caminho.name}.{os.getpid()}.tmp")
    with tmp.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=CAMPOS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(linhas)
    os.replace(tmp, caminho)


def roda(args) -> int:
    import numpy as np

    nomes = confere(args)
    log("inicio", f"fasta={args.fasta} k={args.ksize} scaled={args.scaled} "
                  f"catalogos={','.join(nomes)}")
    sourmash = sliding.import_sourmash()
    refs = carrega_referencias(sourmash, args, nomes)
    sementes = {r.seed for r in refs if r.seed is not None}
    if len(sementes) > 1:
        raise PipelineError(f"os catalogos tem sementes diferentes: {sorted(sementes)}")
    semente = next(iter(sementes), None)
    # os pesos seguem a regra do sliding (contagens so se algum catalogo tem
    # abundancia); a contencao nao usa peso, mas o esboco fica o mesmo
    com_abundancia = any(r.uses_abundance for r in refs)
    sliding._mem_log(refs)

    hashes, contagens, info = esboco_do_fasta(sourmash, args.fasta, args.ksize,
                                              args.scaled, semente, args.hash_chunk_size)
    pesos = (contagens.astype(np.float64) if com_abundancia
             else np.ones(hashes.size, dtype=np.float64))
    catalogo = sliding.HashCatalog.de_ordenados(hashes, pesos)
    esboco = EsbocoCromossomo(hash_to_weight=catalogo, arrays=(hashes, pesos),
                              hash_count=int(hashes.size),
                              total_weight=catalogo.total_weight,
                              squared_weight_sum=catalogo.squared_weight_sum)
    log("esboco", f"{info['registros']} registro(s), {info['comprimento_pb']:,} pb, "
                  f"{info['kmers_validos']:,} k-mers validos -> {esboco.hash_count:,} "
                  f"hashes distintos (scaled={args.scaled}"
                  f"{', semente ' + str(semente) if semente is not None else ''})")
    if esboco.hash_count == 0:
        log("esboco", "ATENCAO: nenhum hash amostrado (cromossomo curto ou so N): "
                      "a contencao sai 0 em todos os catalogos")

    cromossomo = args.cromossomo or nome_do_fasta(args.fasta)
    linhas = []
    for r in refs:
        m = sliding.compute_metrics(esboco, r)
        cont = float(m["window_containment_in_reference"])
        linhas.append({
            "genoma": args.genoma or "principal",
            "cromossomo": cromossomo,
            "conjunto": args.conjunto,
            "k": args.ksize,
            "scaled": args.scaled,
            "especie": especie_de(r.name, args.especies),
            "catalogo": r.name,
            "contencao": f"{cont:.10f}",
            "hashes_em_comum": int(m["intersection_hash_count"]),
            "hashes_cromossomo": esboco.hash_count,
            "hashes_catalogo": int(r.hash_count),
            "registros": info["registros"],
            "comprimento_pb": info["comprimento_pb"],
            "kmers_validos": info["kmers_validos"],
            "fasta": str(args.fasta),
            "arquivo_catalogo": str(r.path),
        })
        log("contencao", f"{r.name}: {int(m['intersection_hash_count']):,} de "
                         f"{esboco.hash_count:,} hashes = {cont:.5f}")
    grava_tsv(args.output, linhas)
    log("fim", f"{len(linhas)} linha(s) em {args.output}; "
               f"pico de RSS {sliding._rss_mb():.0f} MB")
    return 0


def main(argv=None) -> int:
    args = parse_args(argv)
    if args.sem_cache:
        args.cache_dir = None
    sliding._LOGGER = _Log()
    try:
        return roda(args)
    except PipelineError as exc:
        log("inteiro", str(exc), "ERROR")
        return 1
    except KeyboardInterrupt:
        log("inteiro", "interrompido (usuario ou fila)", "ERROR")
        return 130
    except Exception as exc:                   # noqa: BLE001
        log("inesperado", f"{type(exc).__name__}: {exc}", "ERROR")
        traceback.print_exc()
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
