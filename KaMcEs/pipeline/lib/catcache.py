#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
catcache.py - cache dos catalogos de referencia em .npy, para leitura por mmap.

O PROBLEMA QUE ISTO RESOLVE
---------------------------
Carregar um catalogo de especie pela API do sourmash custa, medido:

    pico     ~110 bytes por hash   (o dict que o sourmash entrega em .hashes)
    residente ~16 bytes por hash   (os arrays uint64 + float que sobram)

Em scaled=50 um catalogo tem ~300 milhoes de hashes, e o pico de UM catalogo
passa de 30 GB. Pior: cada tarefa do array paga esse pico de novo, e varias
tarefas no mesmo no pagam ao mesmo tempo - foi assim que os nos morreram.

A CACHE
-------
Cada (rotulo, k, scaled) e gravado uma vez como dois .npy ORDENADOS por hash,
mais um .json com o que nao esta nos dados (semente, moltype, somas). Dai em
diante a tarefa abre com `np.load(..., mmap_mode="r")`:

  - nao existe dict: o pico de carga desaparece;
  - nao existe copia: os arrays ficam no page cache do sistema operacional, e
    TODAS as tarefas do mesmo no enxergam as MESMAS paginas fisicas. Dez
    tarefas com o mesmo catalogo custam um catalogo, nao dez;
  - as somas (total_weight, squared_weight_sum) vem do .json, entao a tarefa
    nem le os dados para comecar - le so as paginas dos hashes que procura.

Medido: `np.load` normal de 20 milhoes de hashes = 305 MB privados; com
mmap_mode="r" = 0,1 MB, com resultado identico no `searchsorted`.

VALIDADE
--------
O .json guarda tamanho e mtime do .sig de origem. Se o .sig mudar, a cache
daquele rotulo e ignorada e refeita - a cache nao pode ser o motivo de um
numero errado. A versao do formato tambem entra na conta.

ESCRITA CONCORRENTE
-------------------
Duas tarefas podem decidir gravar a mesma cache ao mesmo tempo. Cada uma
escreve num temporario com o proprio pid e faz os.replace, que e atomico: no
pior caso o trabalho e feito duas vezes e o arquivo final e o de uma delas,
inteiro. Nunca um arquivo pela metade.
"""
from __future__ import annotations

import json
import os
from pathlib import Path

VERSAO = 1
SUFIXO_H = ".hashes.npy"
SUFIXO_W = ".weights.npy"
SUFIXO_META = ".meta.json"

# Abundancia acima disto nao e exata em float32. Nao acontece em catalogo de
# cana (um hash em 20 cultivares a 30x da abundancia na casa das centenas), mas
# se acontecer a cache guarda float64 e diz isso no .json - melhor um arquivo
# maior do que um numero diferente do que o sourmash daria.
LIMITE_FLOAT32 = 2 ** 24


def base(cache_dir, rotulo: str, ksize: int, scaled: int) -> Path:
    return Path(cache_dir) / f"{rotulo}_k{int(ksize)}_sc{int(scaled)}"


def caminhos(cache_dir, rotulo: str, ksize: int, scaled: int):
    b = base(cache_dir, rotulo, ksize, scaled)
    return (Path(str(b) + SUFIXO_H), Path(str(b) + SUFIXO_W),
            Path(str(b) + SUFIXO_META))


def _assinatura_do_sig(sig_path) -> dict:
    """Tamanho e mtime do .sig, para saber se a cache envelheceu."""
    st = Path(sig_path).stat()
    return {"sig": str(sig_path), "sig_bytes": st.st_size,
            "sig_mtime": int(st.st_mtime)}


def le_meta(cache_dir, rotulo: str, ksize: int, scaled: int, sig_path):
    """O .json da cache, se existir E continuar valendo. Senao None."""
    _h, _w, m = caminhos(cache_dir, rotulo, ksize, scaled)
    if not m.exists():
        return None
    try:
        meta = json.loads(m.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    if meta.get("versao") != VERSAO:
        return None
    if int(meta.get("ksize", -1)) != int(ksize) or \
       int(meta.get("scaled", -1)) != int(scaled):
        return None
    try:
        atual = _assinatura_do_sig(sig_path)
    except OSError:
        return None
    for campo in ("sig_bytes", "sig_mtime"):
        if int(meta.get(campo, -1)) != int(atual[campo]):
            return None          # o .sig mudou: refaz
    return meta


def le(cache_dir, rotulo: str, ksize: int, scaled: int, sig_path):
    """(hashes, pesos, meta) por mmap, ou None se nao houver cache valida.

    `pesos` e None quando o catalogo nao tem abundancia - nesse caso nem existe
    arquivo de pesos, e um peso 1.0 por hash e implicito."""
    meta = le_meta(cache_dir, rotulo, ksize, scaled, sig_path)
    if meta is None:
        return None
    h_path, w_path, _m = caminhos(cache_dir, rotulo, ksize, scaled)
    if not h_path.exists():
        return None
    if meta.get("uses_abundance") and not w_path.exists():
        return None
    import numpy as np
    try:
        h = np.load(h_path, mmap_mode="r")
        w = np.load(w_path, mmap_mode="r") if meta.get("uses_abundance") else None
    except (OSError, ValueError):
        return None
    if int(meta.get("n", -1)) != int(h.size):
        return None              # .json e .npy discordam: nao confia
    if w is not None and w.size != h.size:
        return None
    return h, w, meta


def grava(cache_dir, rotulo: str, ksize: int, scaled: int, sig_path,
          hashes, pesos, extras: dict) -> Path | None:
    """Grava a cache de forma atomica. Devolve o caminho dos hashes, ou None.

    `hashes` tem de vir ORDENADO - e a ordenacao que permite o searchsorted do
    outro lado. Nao reordena aqui de proposito: reordenar 300 milhoes de hashes
    e exatamente o custo que a cache existe para nao pagar de novo."""
    import numpy as np
    cache_dir = Path(cache_dir)
    try:
        cache_dir.mkdir(parents=True, exist_ok=True)
    except OSError:
        return None

    h = np.asarray(hashes, dtype=np.uint64)
    tem_peso = pesos is not None
    w = None
    if tem_peso:
        w = np.asarray(pesos)
        maximo = float(w.max()) if w.size else 0.0
        dtype_peso = np.float64 if maximo >= LIMITE_FLOAT32 else np.float32
        w = w.astype(dtype_peso, copy=False)

    meta = {
        "versao": VERSAO,
        "rotulo": rotulo,
        "ksize": int(ksize),
        "scaled": int(scaled),
        "n": int(h.size),
        "uses_abundance": bool(tem_peso),
        "peso_dtype": (str(w.dtype) if tem_peso else None),
        # as somas vao no .json para a tarefa nao precisar LER os dados so
        # para saber o total: em scaled=50 isso seriam 4,8 GB por catalogo
        "total_weight": float(extras.get("total_weight", 0.0)),
        "squared_weight_sum": float(extras.get("squared_weight_sum", 0.0)),
        "original_scaled": extras.get("original_scaled"),
        "seed": extras.get("seed"),
        "moltype": extras.get("moltype"),
    }
    meta.update(_assinatura_do_sig(sig_path))

    h_path, w_path, m_path = caminhos(cache_dir, rotulo, ksize, scaled)
    marca = f".{os.getpid()}.tmp"
    try:
        tmp_h = Path(str(h_path) + marca)
        np.save(tmp_h, h, allow_pickle=False)
        # np.save acrescenta .npy se o nome nao terminar nisso
        tmp_h = tmp_h if tmp_h.exists() else Path(str(tmp_h) + ".npy")
        if tem_peso:
            tmp_w = Path(str(w_path) + marca)
            np.save(tmp_w, w, allow_pickle=False)
            tmp_w = tmp_w if tmp_w.exists() else Path(str(tmp_w) + ".npy")
        tmp_m = Path(str(m_path) + marca)
        tmp_m.write_text(json.dumps(meta, indent=1), encoding="utf-8")

        # O .json e o ULTIMO a entrar: e ele que o outro lado consulta antes de
        # confiar nos .npy. Enquanto ele nao estiver la, a cache nao existe.
        os.replace(tmp_h, h_path)
        if tem_peso:
            os.replace(tmp_w, w_path)
        os.replace(tmp_m, m_path)
    except OSError:
        for p in (str(h_path) + marca, str(h_path) + marca + ".npy",
                  str(w_path) + marca, str(w_path) + marca + ".npy",
                  str(m_path) + marca):
            try:
                os.unlink(p)
            except OSError:
                pass
        return None
    return h_path


def tamanho_em_disco(cache_dir, rotulo: str, ksize: int, scaled: int) -> int:
    total = 0
    for p in caminhos(cache_dir, rotulo, ksize, scaled):
        try:
            total += p.stat().st_size
        except OSError:
            pass
    return total
