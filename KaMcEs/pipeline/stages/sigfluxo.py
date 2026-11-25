#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
sigfluxo.py - le e filtra um .sig do sourmash EM FLUXO, sem montar a assinatura.

POR QUE
-------
Carregar um catalogo pela API do sourmash custa 6 a 7 vezes o tamanho do .sig
em RAM: o JSON vira objetos de Python, ~110 bytes por hash. O k=50 scaled=100
do officinarum ja passa de 16 GB em disco - abri-lo estourou 64G no sliding.
Aqui o arquivo e lido aos pedacos e so as duas listas que importam sao
percorridas, "mins" (os hashes) e "abundances", em memoria constante: o pico
e um lote de 64 mil numeros, nao importa o tamanho do catalogo.

O FORMATO
---------
O sourmash grava o .sig como JSON compacto; os campos de cada sketch vem nesta
ordem: num, ksize, seed, max_hash, mins, md5sum, abundances, molecule. As duas
listas so tem numeros, entao o fim de cada uma e o primeiro ']' depois do '['.
O resto do arquivo (cabecalho, md5sum, molecule, version) tem poucos KB e e
lido inteiro. Um arquivo com mais de uma assinatura e recusado: os catalogos
do KaMcEs tem uma so (sig merge -k).

O MD5SUM
--------
Toda assinatura carrega o md5 dos proprios hashes, e o filtro muda os hashes -
entao o md5 e recalculado do jeito do sourmash:
    md5( str(ksize) + str(h1) + str(h2) + ... ),  hashes em ordem crescente,
sem separador. O numero ja esta escrito em decimal no JSON, entao o texto da
propria lista e o que entra no md5 - nenhum hash e convertido.

O filtrar_sig.py --confere-sourmash compara este filtro com o
`sourmash sig filter` de verdade antes de cada job: hashes, abundancias, nome
e md5 tem de sair identicos.
"""
from __future__ import annotations

import hashlib
import os
import re
from collections import Counter
from itertools import chain, compress, islice
from pathlib import Path

# Dois tamanhos de leitura. Procurar o fim de uma lista e um find() em C, sem
# criar objeto nenhum: blocos grandes. Ler os NUMEROS cria um objeto por
# numero, e 1 MB de abundancias sao ~400 mil numeros (~20 MB de objetos); com
# 16 MB eram 6 milhoes e o pico passava de 500 MB.
BLOCO_BUSCA = 16 << 20
BLOCO = 1 << 20
LOTE = 1 << 16              # numeros por lote no filtro
TEXTO_MAX = 64 << 20        # o que fica FORA das listas nunca passa disso

R_CHAVE = re.compile(rb'"(mins|abundances)"\s*:\s*\[')
R_MD5 = re.compile(rb'"md5sum"\s*:\s*"[0-9a-fA-F]*"')
R_KSIZE = re.compile(rb'"ksize"\s*:\s*(\d+)')
_BRANCO = b" \t\r\n"


class ErroSig(RuntimeError):
    """O arquivo nao e o .sig que o filtro sabe ler."""


def _acha_fecha(fh, ini: int, tam: int, bloco: int) -> int:
    """Posicao do ']' que fecha a lista que comeca em `ini`."""
    pos = ini
    while pos < tam:
        fh.seek(pos)
        dados = fh.read(bloco)
        if not dados:
            break
        j = dados.find(b"]")
        if j >= 0:
            return pos + j
        pos += len(dados)
    raise ErroSig("uma lista nao fecha (arquivo truncado?)")


def localiza(caminho, bloco: int = BLOCO_BUSCA):
    """({'mins': (ini, fim), 'abundances': (ini, fim)}, tamanho).

    ini/fim delimitam o CONTEUDO entre '[' e ']'. 'abundances' falta quando o
    sketch foi feito sem abund."""
    achados: dict = {}
    with open(caminho, "rb") as fh:
        tam = os.fstat(fh.fileno()).st_size
        if fh.read(2) == b"\x1f\x8b":
            raise ErroSig("arquivo comprimido (gzip): descomprima antes")
        pos, cauda = 0, b""
        while pos < tam:
            fh.seek(pos)
            dados = fh.read(bloco)
            if not dados:
                break
            janela = cauda + dados
            base = pos - len(cauda)
            busca = 0
            while True:
                m = R_CHAVE.search(janela, busca)
                # "mins" dentro de uma string viria escapado: \"mins\"
                if m is None or m.start() == 0 or janela[m.start() - 1:m.start()] != b"\\":
                    break
                busca = m.start() + 1
            if m is None:
                cauda = janela[-64:]          # chave cortada entre dois blocos
                pos += len(dados)
                continue
            nome = m.group(1).decode()
            if nome in achados:
                raise ErroSig("mais de uma assinatura no arquivo (o filtro trata uma so)")
            ini = base + m.end()
            fim = _acha_fecha(fh, ini, tam, bloco)
            achados[nome] = (ini, fim)
            pos, cauda = fim + 1, b""
    if "mins" not in achados:
        raise ErroSig("sem a lista 'mins' - nao parece um .sig do sourmash")
    return achados, tam


def blocos(fh, ini: int, fim: int, bloco: int = BLOCO):
    """Os numeros de uma lista, como bytes, em listas de ate um bloco."""
    pos, resto = ini, b""
    while pos < fim:
        fh.seek(pos)
        dados = fh.read(min(bloco, fim - pos))
        if not dados:
            raise ErroSig("o arquivo acabou no meio de uma lista")
        pos += len(dados)
        partes = (resto + dados.translate(None, _BRANCO)).split(b",")
        resto = partes.pop()                  # pode estar cortado ao meio
        if partes:
            yield partes
    if resto:
        yield [resto]


def ksize_de(caminho) -> int | None:
    """O ksize gravado no cabecalho (o trecho antes da primeira lista)."""
    with open(caminho, "rb") as fh:
        m = R_KSIZE.search(fh.read(1 << 16))
    return int(m.group(1)) if m else None


def conta_abundancias(caminho, bloco: int | None = None):
    """(Counter abundancia -> n de hashes, total de hashes), ou None se o
    sketch nao tem abundancia. So a lista de abundancias e lida."""
    achados, _tam = localiza(caminho, bloco or BLOCO_BUSCA)
    bloco = bloco or BLOCO
    if "abundances" not in achados:
        return None
    ini, fim = achados["abundances"]
    cont: Counter = Counter()
    n = 0
    with open(caminho, "rb") as fh:
        for partes in blocos(fh, ini, fim, bloco):
            valores = list(map(int, partes))
            n += len(valores)
            cont.update(valores)
    return cont, n


def _mantidos(hashes, abunds, minimo, maximo, lote):
    """Lotes (hashes mantidos, abundancias mantidas, n lidos), em lockstep."""
    while True:
        hs = list(islice(hashes, lote))
        ab = list(islice(abunds, lote))
        if len(hs) != len(ab):
            raise ErroSig("'mins' e 'abundances' tem tamanhos diferentes")
        if not hs:
            return
        valores = map(int, ab)
        if maximo is None:
            sel = [v >= minimo for v in valores]
        else:
            sel = [minimo <= v <= maximo for v in valores]
        yield list(compress(hs, sel)), list(compress(ab, sel)), len(hs)


def filtra(entrada, saida, minimo: int, maximo: int | None = None,
           bloco: int | None = None, lote: int = LOTE) -> dict:
    """Grava em `saida` o .sig de `entrada` so com os hashes de abundancia em
    [minimo, maximo] - o `sourmash sig filter -m minimo [-M maximo]`.

    Escreve num temporario ao lado (.{nome}.parcial) e troca no fim: um job
    que morre no meio nunca deixa um .sig pela metade com o nome final."""
    entrada, saida = Path(entrada), Path(saida)
    achados, tam = localiza(entrada, bloco or BLOCO_BUSCA)
    bloco = bloco or BLOCO
    if "abundances" not in achados:
        raise ErroSig("sem abundancias: o catalogo foi esbocado sem abund, nao ha o que filtrar")
    mi, mf = achados["mins"]
    ai, af = achados["abundances"]

    with open(entrada, "rb") as fh:
        def trecho(a, b):
            if b - a > TEXTO_MAX:
                raise ErroSig("trecho fora das listas grande demais: formato inesperado")
            fh.seek(a)
            return fh.read(b - a)
        if mi < ai:
            ordem = [("texto", trecho(0, mi)), ("mins", b""), ("texto", trecho(mf, ai)),
                     ("abund", b""), ("texto", trecho(af, tam))]
        else:
            ordem = [("texto", trecho(0, ai)), ("abund", b""), ("texto", trecho(af, mi)),
                     ("mins", b""), ("texto", trecho(mf, tam))]

    com_md5 = [i for i, (tipo, txt) in enumerate(ordem)
               if tipo == "texto" and R_MD5.search(txt)]
    if len(com_md5) != 1:
        raise ErroSig("campo md5sum ausente ou repetido: formato inesperado")
    ks = [R_KSIZE.search(txt) for tipo, txt in ordem if tipo == "texto"]
    ks = [int(m.group(1)) for m in ks if m]
    if len(ks) != 1:
        raise ErroSig("campo ksize ausente ou repetido: formato inesperado")
    ksize = ks[0]
    i_mins = next(i for i, (tipo, _t) in enumerate(ordem) if tipo == "mins")

    def pares(fa, fb):
        return _mantidos(chain.from_iterable(blocos(fa, mi, mf, bloco)),
                         chain.from_iterable(blocos(fb, ai, af, bloco)),
                         minimo, maximo, lote)

    md5 = hashlib.md5(str(ksize).encode())
    md5_pronto = None
    if com_md5[0] < i_mins:
        # O md5 viria escrito ANTES da lista de hashes: uma passada a mais so
        # para calcula-lo. Com o sourmash de hoje isto nao acontece (o md5sum
        # vem depois de mins), mas o filtro nao depende disso.
        with open(entrada, "rb") as fa, open(entrada, "rb") as fb:
            for hs, _ab, _n in pares(fa, fb):
                md5.update(b"".join(hs))
        md5_pronto = md5.hexdigest()

    tmp = saida.with_name("." + saida.name + ".parcial")
    n_total = n_hashes = n_abunds = 0
    try:
        with open(tmp, "wb") as out, open(entrada, "rb") as fa, open(entrada, "rb") as fb:
            for tipo, txt in ordem:
                if tipo == "texto":
                    if R_MD5.search(txt):
                        if md5_pronto is None:
                            md5_pronto = md5.hexdigest()
                        novo = b'"md5sum":"' + md5_pronto.encode() + b'"'
                        txt = R_MD5.sub(lambda _m: novo, txt, count=1)
                    out.write(txt)
                elif tipo == "mins":
                    sep = b""
                    for hs, _ab, n in pares(fa, fb):
                        n_total += n
                        if not hs:
                            continue
                        n_hashes += len(hs)
                        if com_md5[0] > i_mins:
                            md5.update(b"".join(hs))
                        out.write(sep + b",".join(hs))
                        sep = b","
                else:
                    # As abundancias se filtram pelo proprio valor: nao
                    # precisam dos hashes ao lado. Releitura so desta lista.
                    sep = b""
                    for partes in blocos(fb, ai, af, bloco):
                        valores = map(int, partes)
                        if maximo is None:
                            sel = [v >= minimo for v in valores]
                        else:
                            sel = [minimo <= v <= maximo for v in valores]
                        manter = list(compress(partes, sel))
                        if not manter:
                            continue
                        n_abunds += len(manter)
                        out.write(sep + b",".join(manter))
                        sep = b","
            out.flush()
            os.fsync(out.fileno())
        if n_hashes != n_abunds:
            raise ErroSig(f"filtro inconsistente: {n_hashes} hashes e {n_abunds} abundancias")
        os.replace(tmp, saida)
    except BaseException:
        try:
            tmp.unlink()
        except OSError:
            pass
        raise
    return {"total": n_total, "mantidos": n_hashes, "md5": md5_pronto, "ksize": ksize}
