#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
tabio.py - camada fina de leitura/escrita tabular: CSV ou Parquet, escolhido
pela extensao do arquivo.

Existe por dois motivos:
  1. permite rodar o pipeline durante a transicao, com entrada CSV e saida
     Parquet (ou qualquer combinacao);
  2. isola o unico trecho que depende de pyarrow, de modo que toda a logica
     cientifica possa ser testada sem ele.

Ambos os leitores entregam a MESMA coisa: um iterador de dicionarios
{coluna: valor}, em ordem de linha. O leitor Parquet percorre por row group,
entao o consumo de memoria nao depende do tamanho do arquivo.
"""
from __future__ import annotations

import csv as _csv
import math
import os
from pathlib import Path

PARQUET_SUFFIXES = (".parquet", ".pq")
CSV_SUFFIXES = (".csv", ".tsv", ".txt")


def is_parquet(path) -> bool:
    return Path(path).suffix.lower() in PARQUET_SUFFIXES


def _require_pyarrow():
    try:
        import pyarrow  # noqa: F401
    except ImportError as exc:
        raise RuntimeError(
            "pyarrow e necessario para ler/escrever Parquet. No cluster:\n"
            "  export PYTHONPATH=/Storage/data1/yuri.dantas/scripts/py_pkgs:$PYTHONPATH"
        ) from exc


# ---------------------------------------------------------------- leitura ---

def read_schema(path) -> list:
    """Nomes de coluna, sem carregar dados."""
    path = Path(path)
    if is_parquet(path):
        _require_pyarrow()
        import pyarrow.parquet as pq
        return list(pq.ParquetFile(str(path)).schema_arrow.names)
    with path.open("r", encoding="utf-8", newline="") as fh:
        rdr = _csv.reader(fh, delimiter=sniff_delimiter(path))
        for row in rdr:
            if row:
                return [c.strip() for c in row]
    return []


def sniff_delimiter(path) -> str:
    with Path(path).open("r", encoding="utf-8", newline="") as fh:
        sample = fh.read(8192)
    if not sample:
        return ","
    try:
        return _csv.Sniffer().sniff(sample, delimiters=",;\t").delimiter
    except _csv.Error:
        return ","


def iter_rows(path, columns=None, batch_size: int = 65536):
    """Itera linhas como dicionarios, em ordem, com memoria limitada.

    columns: subconjunto a carregar (Parquet le so essas do disco; CSV filtra
    depois da leitura, que e o melhor que da para fazer em CSV).
    """
    path = Path(path)
    if is_parquet(path):
        _require_pyarrow()
        import pyarrow.parquet as pq
        pf = pq.ParquetFile(str(path))
        available = set(pf.schema_arrow.names)
        cols = [c for c in columns if c in available] if columns else None
        for batch in pf.iter_batches(batch_size=batch_size, columns=cols):
            # to_pylist() ja devolve dicionarios por linha, na ordem correta
            for row in batch.to_pylist():
                yield row
    else:
        delim = sniff_delimiter(path)
        with path.open("r", encoding="utf-8", newline="") as fh:
            rdr = _csv.DictReader(fh, delimiter=delim)
            for row in rdr:
                if columns is not None:
                    row = {k: v for k, v in row.items() if k in columns}
                yield row


# ---------------------------------------------------------------- escrita ---

class TableWriter:
    """Escritor com buffer. Aceita dicionarios e grava em CSV ou Parquet.

    'schema_hint' mapeia coluna -> 'str' | 'int' | 'float'. No Parquet isso
    vira o tipo real da coluna (float64 com null de verdade para NA, em vez da
    string 'NA'); no CSV vira texto, como antes.
    """

    def __init__(self, path, fieldnames, schema_hint=None, compression="zstd",
                 compression_level=9, buffer_rows=50_000, na_repr="NA"):
        self.path = Path(path)
        self.fieldnames = list(fieldnames)
        self.schema_hint = dict(schema_hint or {})
        self.compression = compression
        self.compression_level = compression_level
        self.buffer_rows = buffer_rows
        self.na_repr = na_repr
        self._buf = []
        self._writer = None
        self._fh = None
        self._csv = None
        self._schema = None
        self.rows_written = 0

        self.path.parent.mkdir(parents=True, exist_ok=True)
        if is_parquet(self.path):
            _require_pyarrow()
            self._tmp = self.path.with_name("." + self.path.name + ".tmp%d" % os.getpid())
        else:
            self._tmp = self.path.with_name("." + self.path.name + ".tmp%d" % os.getpid())
            self._fh = self._tmp.open("w", encoding="utf-8", newline="")
            self._csv = _csv.DictWriter(self._fh, fieldnames=self.fieldnames,
                                        extrasaction="ignore")
            self._csv.writeheader()

    # -- interno ------------------------------------------------------------
    def _build_schema(self):
        import pyarrow as pa
        kind = {"str": pa.string(), "int": pa.int64(), "float": pa.float64(),
                "bool": pa.bool_()}
        return pa.schema([pa.field(n, kind.get(self.schema_hint.get(n, "str"),
                                               pa.string()))
                          for n in self.fieldnames])

    def _flush_parquet(self):
        if not self._buf:
            return
        import pyarrow as pa
        import pyarrow.parquet as pq
        if self._schema is None:
            self._schema = self._build_schema()
            kw = dict(compression=self.compression, use_dictionary=True)
            if self.compression_level is not None and self.compression != "none":
                kw["compression_level"] = self.compression_level
            try:
                self._writer = pq.ParquetWriter(str(self._tmp), self._schema,
                                                version="2.6", **kw)
            except (TypeError, ValueError):
                self._writer = pq.ParquetWriter(str(self._tmp), self._schema, **kw)
        cols = {}
        for name, field in zip(self.fieldnames, self._schema):
            valores = [r.get(name) for r in self._buf]
            try:
                cols[name] = pa.array(valores, type=field.type)
            except Exception as exc:
                amostra = next((v for v in valores if v is not None), None)
                raise TypeError(
                    "coluna %r declarada como %s, mas os dados nao cabem nesse "
                    "tipo. Exemplo de valor: %r (%s). Erro do Arrow: %s"
                    % (name, field.type, amostra, type(amostra).__name__, exc)
                ) from exc
        self._writer.write_table(pa.table(cols, schema=self._schema))
        self._buf.clear()

    @staticmethod
    def _csv_cell(value, na_repr):
        if value is None:
            return na_repr
        if isinstance(value, float):
            if math.isnan(value) or math.isinf(value):
                return na_repr
            return "%.10f" % value
        return value

    # -- publico ------------------------------------------------------------
    def write_row(self, row: dict) -> None:
        if self._csv is not None:
            self._csv.writerow({k: self._csv_cell(row.get(k), self.na_repr)
                                for k in self.fieldnames})
        else:
            self._buf.append(row)
            if len(self._buf) >= self.buffer_rows:
                self._flush_parquet()
        self.rows_written += 1

    def close(self, keep: bool = True) -> None:
        # Se a escrita falhar aqui, o arquivo temporario esta truncado (sem
        # rodape) e NAO pode ser promovido: um Parquet sem rodape na arvore
        # final e pior que arquivo nenhum, porque parece pronto.
        sucesso = False
        try:
            if self._csv is not None:
                self._fh.close()
            else:
                self._flush_parquet()
                if self._writer is not None:
                    self._writer.close()
                elif keep:
                    # Nenhuma linha escrita: gera um Parquet vazio, mas valido,
                    # para o open_dataset() do R nao quebrar na pasta.
                    import pyarrow as pa
                    import pyarrow.parquet as pq
                    schema = self._build_schema()
                    pq.write_table(
                        pa.table({f.name: pa.array([], type=f.type) for f in schema},
                                 schema=schema),
                        str(self._tmp), compression=self.compression)
            sucesso = True
        finally:
            if keep and sucesso and self._tmp.exists():
                os.replace(str(self._tmp), str(self.path))
            elif self._tmp.exists():
                os.unlink(str(self._tmp))

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc, tb):
        self.close(keep=exc_type is None)
        return False


# ------------------------------------------------- leitura vetorizada -------

def iter_column_batches(path, columns, batch_size: int = 262144):
    """Itera blocos de colunas como arrays numpy: {coluna: np.ndarray}.

    Usado onde o processamento e vetorizado (entropia). Percorrer linha a
    linha em Python custaria ordens de grandeza a mais.
    """
    import numpy as np
    path = Path(path)
    if is_parquet(path):
        _require_pyarrow()
        import pyarrow.parquet as pq
        pf = pq.ParquetFile(str(path))
        available = set(pf.schema_arrow.names)
        cols = [c for c in columns if c in available]
        if not cols:
            return
        for batch in pf.iter_batches(batch_size=batch_size, columns=cols):
            out = {}
            for name in cols:
                arr = batch.column(batch.schema.get_field_index(name))
                try:
                    out[name] = arr.to_numpy(zero_copy_only=False)
                except (TypeError, ValueError):
                    out[name] = np.asarray(arr.to_pylist(), dtype=object)
            yield out
    else:
        import pandas as pd
        delim = sniff_delimiter(path)
        header = read_schema(path)
        cols = [c for c in columns if c in header]
        if not cols:
            return
        for chunk in pd.read_csv(path, sep=delim, usecols=cols,
                                 chunksize=batch_size):
            yield {c: chunk[c].to_numpy() for c in cols}


def list_tables(directory, recursive: bool = False) -> list:
    """Arquivos tabulares de uma pasta, em ordem estavel."""
    directory = Path(directory)
    if directory.is_file():
        return [directory]
    pattern = "**/*" if recursive else "*"
    todos = [p for p in sorted(directory.glob(pattern))
             if p.is_file() and p.suffix.lower() in PARQUET_SUFFIXES + CSV_SUFFIXES
             and not p.name.startswith(".")]
    # Se a pasta tem Parquet, ignoramos CSVs: numa arvore ja convertida, um
    # .csv remanescente e sobra de uma execucao anterior, nao dado novo.
    parquets = [p for p in todos if p.suffix.lower() in PARQUET_SUFFIXES]
    return parquets if parquets else todos
