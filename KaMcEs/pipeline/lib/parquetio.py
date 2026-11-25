#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
parquetio.py - escrita incremental de Parquet com retomada, para o KaMcEs.

O PROBLEMA
----------
O optimized_sliding.py retoma um job interrompido abrindo o CSV em modo "a" e
anexando apenas as linhas que faltam. Parquet nao aceita isso: o arquivo tem um
rodape com metadados, escrito no fechamento, e nao se anexa row group a um
arquivo ja fechado.

A SOLUCAO
---------
Durante a execucao, grava PARTES numa pasta ao lado do destino:

    Chr01_Hap1/k31_s200.parquet.parts/part-00000.parquet
                                     /part-00001.parquet

Cada parte e um Parquet completo e valido. Retomar = abrir uma parte nova,
sem reescrever nada. Ao terminar com sucesso, as partes sao consolidadas em UM
    Chr01_Hap1/k31_s200.parquet
e a pasta de partes some. A nomenclatura final e identica a de um arquivo unico.

Uma parte e rotacionada a cada --part-windows janelas, e nao a cada checkpoint:
so depois de fechada ela tem rodape e pode ser lida. Rotacionar a cada
checkpoint (100 janelas) geraria dezenas de milhares de arquivinhos, o que
Lustre detesta; rotacionar raramente aumenta o retrabalho de um job morto.
O padrao equilibra os dois.

Uma parte cujo job morreu no meio fica sem rodape, ilegivel. Ela e descartada
na retomada: aquelas janelas sao recalculadas, que e exatamente o
comportamento seguro.
"""
from __future__ import annotations

import contextlib
import csv as _csv
import math
import os
import re
import shutil
from pathlib import Path

PARTS_SUFFIX = ".parts"
PART_GLOB = "part-*.parquet"
_PART_RE = re.compile(r"part-(\d+)\.parquet$")


def is_parquet(path) -> bool:
    return Path(path).suffix.lower() in (".parquet", ".pq")


def _require_pyarrow():
    try:
        import pyarrow  # noqa: F401
    except ImportError as exc:
        raise RuntimeError(
            "pyarrow e necessario para saida Parquet.\n"
            "  export PYTHONPATH=/Storage/data1/yuri.dantas/scripts/py_pkgs:$PYTHONPATH"
        ) from exc


# --------------------------------------------------------------------------
# Schema
# --------------------------------------------------------------------------

# Fonte unica de verdade sobre o tipo de cada coluna, usada TANTO na escrita
# do sliding quanto na das razoes. Ter duas listas foi exatamente o que
# produziu 'window_id: int' no ratios.py enquanto aqui ele era str.
STRING_COLUMNS = frozenset({
    # sliding
    "window_id", "record_id", "reference_name", "reference_file",
    # razoes
    "species_ratio", "numerator_species", "denominator_species", "source_file",
    # entropia
    "fonte", "cromossomo_id", "cromossomo", "haplotipo", "subgrupo", "escala",
    # ranking
    "metrica", "especie",
})
INT_COLUMNS = frozenset({
    "window_size", "step", "ksize", "start_1based", "end_1based",
    "reference_scaled_original", "common_scaled", "window_hash_count",
    "reference_hash_count", "intersection_hash_count", "union_hash_count",
    "k", "scaled",
    # ranking
    "janelas", "janelas_decididas", "vitorias", "janelas_descartadas",
    "empates",
})
BOOL_COLUMNS = frozenset({"uses_abundance"})
# Todo o resto e float64.


def column_kind(name: str) -> str:
    if name in STRING_COLUMNS:
        return "str"
    if name in INT_COLUMNS:
        return "int"
    if name in BOOL_COLUMNS:
        return "bool"
    return "float"


def arrow_schema(fieldnames):
    import pyarrow as pa
    kinds = {"str": pa.string(), "int": pa.int64(),
             "float": pa.float64(), "bool": pa.bool_()}
    return pa.schema([pa.field(n, kinds[column_kind(n)]) for n in fieldnames])


# --------------------------------------------------------------------------
# Escritor
# --------------------------------------------------------------------------

class RowWriter:
    """Imita csv.DictWriter, mas grava Parquet em partes (ou CSV, se o destino
    terminar em .csv). Expoe writerow / checkpoint / close / consolidate."""

    def __init__(self, final_path, fieldnames, *, part_rows=20_000,
                 buffer_rows=50_000, compression="zstd", compression_level=9,
                 float_format="%.10f"):
        self.final_path = Path(final_path)
        self.fieldnames = list(fieldnames)
        self.part_rows = max(1, int(part_rows))
        self.buffer_rows = max(1, int(buffer_rows))
        self.compression = compression
        self.compression_level = compression_level
        self.float_format = float_format
        self.parquet = is_parquet(self.final_path)
        self.rows_written = 0

        self._buf: list = []
        self._writer = None
        self._part_path = None
        self._rows_in_part = 0
        self._csv_handle = None
        self._csv_writer = None

        self.final_path.parent.mkdir(parents=True, exist_ok=True)

        if self.parquet:
            _require_pyarrow()
            self.parts_dir = self.final_path.with_name(self.final_path.name + PARTS_SUFFIX)
            self.parts_dir.mkdir(parents=True, exist_ok=True)
            self._schema = arrow_schema(self.fieldnames)
            self._next_seq = _next_part_seq(self.parts_dir)
        else:
            self.parts_dir = None
            new = not self.final_path.exists()
            self._csv_handle = self.final_path.open("a", newline="", encoding="utf-8")
            self._csv_writer = _csv.DictWriter(self._csv_handle,
                                               fieldnames=self.fieldnames,
                                               extrasaction="ignore")
            if new:
                self._csv_writer.writeheader()
                self._csv_handle.flush()

    # ---------------------------------------------------------------- parte --
    def _open_part(self):
        import pyarrow.parquet as pq
        self._part_path = self.parts_dir / ("part-%05d.parquet" % self._next_seq)
        self._next_seq += 1
        kw = dict(compression=self.compression, use_dictionary=True)
        if self.compression_level is not None and self.compression != "none":
            kw["compression_level"] = self.compression_level
        try:
            self._writer = pq.ParquetWriter(str(self._part_path), self._schema,
                                            version="2.6", **kw)
        except (TypeError, ValueError):
            self._writer = pq.ParquetWriter(str(self._part_path), self._schema, **kw)
        self._rows_in_part = 0

    def _flush_buffer(self):
        if not self._buf:
            return
        import pyarrow as pa
        if self._writer is None:
            self._open_part()
        cols = {}
        for field in self._schema:
            cols[field.name] = pa.array([r.get(field.name) for r in self._buf],
                                        type=field.type)
        self._writer.write_table(pa.table(cols, schema=self._schema))
        self._rows_in_part += len(self._buf)
        self._buf.clear()

    def _close_part(self):
        """Fecha a parte atual: so aqui o rodape e escrito e ela vira legivel."""
        self._flush_buffer()
        if self._writer is None:
            return
        self._writer.close()
        self._writer = None
        if self._part_path is not None:
            _fsync(self._part_path)
            _fsync_dir(self.parts_dir)
            self._part_path = None

    # -------------------------------------------------------------- publico --
    def writerow(self, row: dict) -> None:
        if self.parquet:
            self._buf.append(row)
            if len(self._buf) >= self.buffer_rows:
                self._flush_buffer()
            if self._rows_in_part + len(self._buf) >= self.part_rows:
                self._close_part()
        else:
            self._csv_writer.writerow({k: self._csv_cell(row.get(k))
                                       for k in self.fieldnames})
        self.rows_written += 1

    def _csv_cell(self, v):
        if v is None:
            return "NA"
        if isinstance(v, float):
            if math.isnan(v) or math.isinf(v):
                return "NA"
            return self.float_format % v
        return v

    def writeheader(self) -> None:
        """No Parquet o schema substitui o cabecalho; no CSV ja foi escrito."""
        return None

    def checkpoint(self) -> None:
        """Ponto duravel. No CSV e flush+fsync; no Parquet, fecha a parte se ela
        ja tiver linhas suficientes, senao apenas esvazia o buffer."""
        if self.parquet:
            self._flush_buffer()
            if self._rows_in_part >= self.part_rows:
                self._close_part()
        else:
            self._csv_handle.flush()
            with contextlib.suppress(OSError):
                os.fsync(self._csv_handle.fileno())

    def close(self) -> None:
        if self.parquet:
            with contextlib.suppress(Exception):
                self._close_part()
        elif self._csv_handle is not None:
            with contextlib.suppress(Exception):
                self._csv_handle.close()

    # ---------------------------------------------------------- consolidacao --
    def consolidate(self, reference_order=None, sort=True,
                    max_rows_in_memory=400_000) -> dict:
        """Junta as partes (mais um arquivo final preexistente, se houver) num
        unico Parquet e remove a pasta de partes.

        MEMORIA E O ASSUNTO AQUI. A versao anterior fazia
        read_table de tudo -> concat_tables -> sort_by -> write_table, ou seja,
        segurava a saida INTEIRA na memoria, duas vezes (o sort materializa uma
        copia). Com step=1000 isso passava; com step=100 sao 10x mais janelas -
        4,6 milhoes de linhas num cromossomo grande - e o job morria com
        "ArrowMemoryError: malloc of size N failed" em 100%, justamente no
        ultimo passo, depois de horas de trabalho.

        Agora existem dois caminhos:

        1. STREAMING (o normal). As partes sao escritas na ordem da varredura,
           entao cada uma ja esta ordenada e a proxima comeca depois da
           anterior. Quando isso se confirma, basta copiar as partes em ordem
           para o arquivo final, lote a lote. A memoria fica no tamanho de um
           lote, nao no do cromossomo.

        2. BALDES (raro). Se as chaves se sobrepoem - o que so acontece quando
           uma retomada nao encontrou prefixo contiguo e teve de revarrer com
           buracos - a saida e ordenada FORA da memoria: distribui as linhas em
           baldes por faixa de posicao, ordena um balde de cada vez e concatena
           os baldes em ordem. O pico e um balde.
        """
        if not self.parquet:
            return {"parts": 0, "rows": self.rows_written, "sorted": False}

        import pyarrow.parquet as pq

        self._close_part()
        sources = []
        if self.final_path.exists():
            sources.append(self.final_path)
        if self.parts_dir is not None:
            sources.extend(sorted(self.parts_dir.glob(PART_GLOB)))
        if not sources:
            return {"parts": 0, "rows": 0, "sorted": False}

        legiveis, chaves, total = [], [], 0
        for caminho in sources:
            info = _chaves_de(caminho)
            if info is None:
                continue                  # parte truncada: ja era descartavel
            legiveis.append(caminho)
            chaves.append(info)
            total += info["linhas"]
        if not legiveis:
            return {"parts": 0, "rows": 0, "sorted": False}

        esquema = pq.ParquetFile(str(legiveis[0])).schema_arrow

        ordenavel = _ordem_por_streaming(legiveis, chaves) if sort else \
            list(range(len(legiveis)))
        tmp = self.final_path.with_name("." + self.final_path.name + ".consolidating")

        if ordenavel is not None:
            try:
                linhas = self._stream_para(
                    [legiveis[k] for k in ordenavel], esquema, tmp)
                modo = "streaming"
            except Exception:
                # Nunca cair no caminho "tudo na memoria": ele e justamente o
                # que estourava. Os baldes tambem sao limitados em memoria.
                with contextlib.suppress(OSError):
                    os.unlink(tmp)
                ordenavel = None
        if ordenavel is None:
            linhas = self._baldes_para(legiveis, chaves, esquema, tmp,
                                       reference_order, max_rows_in_memory)
            modo = "baldes"

        _fsync(tmp)
        os.replace(str(tmp), str(self.final_path))
        _fsync_dir(self.final_path.parent)
        if self.parts_dir is not None:
            shutil.rmtree(self.parts_dir, ignore_errors=True)
        return {"parts": len(legiveis), "rows": linhas, "sorted": bool(sort),
                "modo": modo}

    # ------------------------------------------------------------- caminhos --
    def _abrir_saida(self, esquema, destino):
        import pyarrow.parquet as pq
        kw = dict(compression=self.compression, use_dictionary=True)
        if self.compression_level is not None and self.compression != "none":
            kw["compression_level"] = self.compression_level
        try:
            return pq.ParquetWriter(str(destino), esquema, version="2.6", **kw)
        except (TypeError, ValueError):
            return pq.ParquetWriter(str(destino), esquema, **kw)

    def _stream_para(self, caminhos, esquema, destino, lote=65536):
        """Copia os arquivos, em ordem, lote a lote. Pico = um lote."""
        import pyarrow as pa
        import pyarrow.parquet as pq
        escritor = self._abrir_saida(esquema, destino)
        linhas = 0
        try:
            for caminho in caminhos:
                pf = pq.ParquetFile(str(caminho))
                for b in pf.iter_batches(batch_size=lote):
                    t = pa.Table.from_batches([b])
                    if t.schema != esquema:
                        t = t.cast(esquema)
                    escritor.write_table(t)
                    linhas += t.num_rows
                    del t, b
                pf = None
        finally:
            escritor.close()
        return linhas

    def _baldes_para(self, caminhos, chaves, esquema, destino,
                     reference_order, max_rows_in_memory, lote=65536):
        """Ordenacao externa: espalha em baldes por faixa de posicao, ordena um
        balde de cada vez, escreve em ordem."""
        import pyarrow as pa
        import pyarrow.parquet as pq

        total = sum(c["linhas"] for c in chaves)
        n_baldes = max(1, min(32, -(-total // max(1, max_rows_in_memory))))
        registros = sorted({r for c in chaves for r in c["records"]})
        rank = {r: i for i, r in enumerate(registros)}
        lo = min(c["min_start"] for c in chaves)
        hi = max(c["max_start"] for c in chaves)
        largura = max(1, (hi - lo + 1))

        balde_dir = destino.with_name(destino.name + ".baldes")
        balde_dir.mkdir(parents=True, exist_ok=True)
        escritores, arquivos = {}, {}

        def indice(rec, start):
            # Chave global: registro primeiro, posicao depois - a mesma ordem
            # que o _sort_table usaria.
            frac = (start - lo) / largura
            return rank.get(rec, len(rank)) * n_baldes + \
                min(n_baldes - 1, int(frac * n_baldes))

        try:
            for caminho in caminhos:
                pf = pq.ParquetFile(str(caminho))
                for b in pf.iter_batches(batch_size=lote):
                    t = pa.Table.from_batches([b])
                    if t.schema != esquema:
                        t = t.cast(esquema)
                    recs = t.column("record_id").to_pylist() \
                        if "record_id" in esquema.names else [""] * t.num_rows
                    starts = t.column("start_1based").to_pylist() \
                        if "start_1based" in esquema.names else [0] * t.num_rows
                    grupos = {}
                    for n, (r, st) in enumerate(zip(recs, starts)):
                        grupos.setdefault(indice(r, st if st is not None else 0),
                                          []).append(n)
                    for g, idx in grupos.items():
                        if g not in escritores:
                            arquivos[g] = balde_dir / ("balde-%05d.parquet" % g)
                            escritores[g] = self._abrir_saida(esquema, arquivos[g])
                        escritores[g].write_table(t.take(pa.array(idx)))
                    del t, b, recs, starts, grupos
        finally:
            for w in escritores.values():
                with contextlib.suppress(Exception):
                    w.close()

        escritor = self._abrir_saida(esquema, destino)
        linhas = 0
        try:
            for g in sorted(arquivos):
                t = pq.read_table(str(arquivos[g]))
                if t.num_rows > 1:
                    t = _sort_table(t, reference_order)
                escritor.write_table(t)
                linhas += t.num_rows
                del t
        finally:
            escritor.close()
            shutil.rmtree(balde_dir, ignore_errors=True)
        return linhas


def _chaves_de(caminho):
    """(linhas, primeira/ultima chave, se e monotonico, records, min/max start).

    Le SO as duas colunas de chave. Numa parte de 20 mil linhas isso e nada;
    num arquivo final de 4,6 milhoes sao ~150 MB, contra os varios GB que a
    tabela inteira ocupava.
    """
    import pyarrow.parquet as pq
    try:
        pf = pq.ParquetFile(str(caminho))
        nomes = set(pf.schema_arrow.names)
        cols = [c for c in ("record_id", "start_1based") if c in nomes]
        if not cols:
            # Tabela sem chave de posicao (o ranking, por exemplo). Nao da para
            # ordenar, mas da para concatenar na ordem em que foi escrita - que
            # e a ordem certa. Devolver None aqui fazia a fonte ser DESCARTADA
            # e a consolidacao terminar sem escrever arquivo nenhum, em
            # silencio.
            return {"linhas": pf.metadata.num_rows, "primeira": None,
                    "ultima": None, "monotonico": True, "sem_chave": True,
                    "records": set(), "min_start": 0, "max_start": 0}
        t = pf.read(columns=cols)
        n = t.num_rows
        if n == 0:
            return {"linhas": 0, "primeira": None, "ultima": None,
                    "monotonico": True, "records": set(),
                    "min_start": 0, "max_start": 0}
        recs = t.column("record_id").to_pylist() if "record_id" in cols \
            else [""] * n
        starts = t.column("start_1based").to_pylist() if "start_1based" in cols \
            else [0] * n
        starts = [0 if v is None else v for v in starts]
        monot = True
        ant = (recs[0], starts[0])
        for i in range(1, n):
            atual = (recs[i], starts[i])
            if atual < ant:
                monot = False
                break
            ant = atual
        return {"linhas": n,
                "primeira": (recs[0], starts[0]),
                "ultima": (recs[-1], starts[-1]),
                "monotonico": monot,
                "records": set(recs),
                "min_start": min(starts), "max_start": max(starts)}
    except Exception:
        return None


def _ordem_por_streaming(caminhos, chaves):
    """Ordem dos arquivos se der para so concatenar; None se nao der.

    Da para concatenar quando cada arquivo esta ordenado por dentro E os
    intervalos de chave nao se sobrepoem. E o caso normal: as partes saem na
    ordem da varredura, e uma retomada com prefixo contiguo continua de onde
    parou.
    """
    if any(not c["monotonico"] for c in chaves):
        return None
    # Sem chave de posicao nao ha o que ordenar: concatena na ordem dos
    # arquivos, que e a ordem de escrita.
    if any(c.get("sem_chave") for c in chaves):
        return list(range(len(chaves)))
    idx = [i for i, c in enumerate(chaves) if c["linhas"] > 0]
    idx.sort(key=lambda i: chaves[i]["primeira"])
    # ">" e nao ">=": as linhas de UMA janela (uma por referencia) podem cair
    # em duas partes, quando a rotacao da parte acontece no meio dela. Nesse
    # caso a ultima chave de uma parte e igual a primeira da seguinte, e
    # concatenar continua certo - a ordem entre elas se mantem. So chave
    # ESTRITAMENTE maior indica sobreposicao de verdade.
    for a, b in zip(idx, idx[1:]):
        if chaves[a]["ultima"] > chaves[b]["primeira"]:
            return None
    return idx + [i for i, c in enumerate(chaves) if c["linhas"] == 0]


def _sort_table(table, reference_order=None):
    import pyarrow as pa
    import pyarrow.compute as pc
    names = set(table.schema.names)
    keys = []
    extra = None
    if "record_id" in names:
        keys.append(("record_id", "ascending"))
    if "start_1based" in names:
        keys.append(("start_1based", "ascending"))
    if reference_order and "reference_name" in names:
        rank = {n: i for i, n in enumerate(reference_order)}
        col = table.column("reference_name").to_pylist()
        extra = "__ref_rank__"
        table = table.append_column(
            extra, pa.array([rank.get(v, len(rank)) for v in col], pa.int32()))
        keys.append((extra, "ascending"))
    elif "reference_name" in names:
        keys.append(("reference_name", "ascending"))
    if not keys:
        return table
    try:
        table = table.sort_by(keys)
    except AttributeError:                    # pyarrow antigo
        idx = pc.sort_indices(table, sort_keys=keys)
        table = table.take(idx)
    if extra is not None:
        table = table.drop([extra])
    return table


def _next_part_seq(parts_dir: Path) -> int:
    seqs = [int(m.group(1)) for p in parts_dir.glob(PART_GLOB)
            for m in [_PART_RE.search(p.name)] if m]
    return (max(seqs) + 1) if seqs else 0


def _fsync(path: Path) -> None:
    with contextlib.suppress(OSError):
        fd = os.open(str(path), os.O_RDONLY)
        try:
            os.fsync(fd)
        finally:
            os.close(fd)


def _fsync_dir(path: Path) -> None:
    with contextlib.suppress(OSError):
        fd = os.open(str(path), os.O_RDONLY)
        try:
            os.fsync(fd)
        finally:
            os.close(fd)


# --------------------------------------------------------------------------
# Inspecao para retomada
# --------------------------------------------------------------------------

def inspect_existing(final_path, fieldnames, reference_names, expected_config,
                     log=None, refs_extras_ok=False):
    """Le o que ja foi escrito (arquivo final + partes).

    Devolve (parciais, completas, row_count):
      parciais  dict window_id -> set de referencias, SO para as janelas
                incompletas (as que faltam terminar)
      completas set de window_id com todas as referencias

    MEMORIA. A versao anterior morria com MemoryError logo no inicio de um job
    grande, e por tres motivos somados:
      - list(pf.iter_batches(...)) materializava o arquivo inteiro;
      - seen_pairs guardava uma tupla (window_id, reference_name) por LINHA -
        4,6 milhoes de tuplas so para detectar duplicata;
      - written guardava um set de strings por janela.
    Agora: os lotes sao consumidos em fluxo, a duplicata e detectada pelo
    proprio acumulador (nao precisa de segundo indice), as referencias viram
    uma MASCARA de bits, e as janelas completas saem do dicionario e viram um
    set simples. De ~2 GB para ~200 MB num cromossomo de 4,6 milhoes de linhas.
    """
    _require_pyarrow()
    import pyarrow.parquet as pq

    final_path = Path(final_path)
    parts_dir = final_path.with_name(final_path.name + PARTS_SUFFIX)

    sources = []
    if final_path.exists():
        sources.append(final_path)
    if parts_dir.is_dir():
        sources.extend(sorted(parts_dir.glob(PART_GLOB)))

    refs_ordenadas = sorted(reference_names)
    bit = {nome: 1 << i for i, nome in enumerate(refs_ordenadas)}
    cheia = (1 << len(refs_ordenadas)) - 1

    mascaras: dict = {}          # window_id -> mascara de bits
    completas: set = set()
    row_count = 0
    discarded = []

    cfg_cols = [c for c in expected_config if c in fieldnames]
    need = ["window_id", "reference_name"] + cfg_cols

    for path in sources:
        try:
            pf = pq.ParquetFile(str(path))
            if list(pf.schema_arrow.names) != list(fieldnames):
                raise ValueError(
                    "colunas divergem desta versao do script (%s)" % path.name)
            lotes = pf.iter_batches(batch_size=65536, columns=need)
        except Exception as exc:
            # Parte sem rodape (job morto no meio) ou incompativel.
            if path == final_path:
                raise RuntimeError(
                    "Nao consegui ler o arquivo final %s: %s" % (path, exc))
            discarded.append((path, str(exc)))
            continue

        try:
            for batch in lotes:
                cols = {n: batch.column(batch.schema.get_field_index(n)).to_pylist()
                        for n in need}
                wids = cols["window_id"]
                refs = cols["reference_name"]
                for c in cfg_cols:
                    esperado = int(expected_config[c])
                    for got in cols[c]:
                        if got is not None and int(got) != esperado:
                            raise RuntimeError(
                                "%s: %s=%r no arquivo, %r nesta execucao - a "
                                "configuracao mudou; use outro --output"
                                % (path.name, c, got, esperado))
                for i in range(batch.num_rows):
                    wid = wids[i]
                    ref = refs[i]
                    if not wid or not ref:
                        raise RuntimeError("%s: linha com window_id/"
                                           "reference_name vazio" % path.name)
                    b = bit.get(ref)
                    if b is None:
                        # PASSADA DE UM CATALOGO: referencia de outra passada,
                        # escrita nesta mesma saida antes desta. Conta como
                        # linha existente (para o relatorio) e nao entra na
                        # mascara - a completude desta passada olha so a
                        # referencia dela.
                        if refs_extras_ok:
                            row_count += 1   # e linha do arquivo: conta
                            continue
                        raise RuntimeError("%s: reference_name inesperado %r"
                                           % (path.name, ref))
                    if wid in completas:
                        raise RuntimeError("%s: par duplicado (%s, %s)"
                                           % (path.name, wid, ref))
                    m = mascaras.get(wid, 0)
                    if m & b:
                        raise RuntimeError("%s: par duplicado (%s, %s)"
                                           % (path.name, wid, ref))
                    m |= b
                    if m == cheia:
                        # Sai do dicionario: e o grosso das janelas, e um set de
                        # strings custa uma fracao de um dict de mascaras.
                        mascaras.pop(wid, None)
                        completas.add(wid)
                    else:
                        mascaras[wid] = m
                    row_count += 1
                del cols, wids, refs, batch
        finally:
            lotes = None
            pf = None

    for path, why in discarded:
        if log:
            log("resume", "parte descartada (sera recalculada): %s - %s"
                % (path.name, why))
        with contextlib.suppress(OSError):
            os.unlink(path)

    parciais = {wid: {refs_ordenadas[i] for i in range(len(refs_ordenadas))
                      if m & (1 << i)}
                for wid, m in mascaras.items()}
    return parciais, completas, row_count
