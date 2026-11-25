#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
rolling_mode.py - a MODA MOVEL das vencedoras: cada janela maior fica com a
especie mais frequente entre as w janelas do pre-rolling-mode que ela cobre.

Entrada: os CSV do ./kamces pre-rolling-mode (uma janela por linha, com a
especie vencedora): record_id, window_size, step, ksize, scaled, start, end,
window_containment_in_reference, species.

A JANELA MAIOR anda pela tabela de UM registro do FASTA (nunca passa de um
haplotipo para o outro), com w janelas de largura e passo d = 1: uma janela
maior comecando em cada janela da tabela, enquanto couberem w. A primeira
comeca na primeira janela e a ultima termina na ultima, entao nenhum trecho do
registro fica sem pintura (decisao de 29/10).

  w   numero de janelas da tabela, impar. Com --porcentagem, o valor e a
      porcentagem das janelas DO REGISTRO: w = o impar mais proximo de p% de n
      (no meio do caminho, o menor). Registros de tamanhos diferentes ficam
      com w diferentes; o w usado vai numa coluna.
  d   1 (o padrao): as janelas maiores vizinhas dividem w - 1 janelas.

SEM PASSO (--sem-passo, pedido de 29/10): em vez de andar de 1 em 1, a tabela
e cortada em BLOCOS de w janelas, lado a lado, sem sobreposicao (d = w). Cada
janela da tabela entra em um bloco so. Quase nunca n e multiplo de w, e o que
sobra no fim (o resto, menos de w janelas) segue duas regras (decisoes de
29/10):
  - resto com MENOS de w/2 janelas entra no ultimo bloco: um pedacinho de 2
    janelas na ponta sairia com uma cor de ruido;
  - resto com PELO MENOS w/2 janelas vira um bloco proprio. Com --porcentagem
    o w e arredondado para impar e o resto costuma ser quase um bloco
    inteiro: junta-lo dobraria o ultimo bloco em metade dos registros, e a 50%
    alguns registros virariam um bloco so.
Assim todo bloco tem de w/2 a 1,5w janelas. Um registro com menos de w janelas
nao gera bloco.

QUEM VOTA E QUEM VENCE (os dois modos)
  - votam as janelas com especie; "empate" e NA (sem hash) nao votam;
  - vence a especie com mais votos;
  - EMPATE NA MODA. O w impar so evita empate quando ha dois rotulos; com
    quatro especies, [A, A, B, B, C] empata. Vence a especie da janela do
    CENTRO (o w impar garante que ela existe; num ultimo bloco de tamanho
    par, a primeira das duas do meio), se ela estiver entre as empatadas; se
    nao estiver, "empate";
  - nenhum voto: "empate" se houver janela empatada no trecho, NA se todas
    forem sem hash. Assim w = 1 devolve a tabela de entrada.

Saida: um CSV por w, em <saida>/w{W}_d{D}/ - W e D sao a janela do sliding
(pb), lida do proprio CSV -, com o nome do CSV de entrada sem o _w{W}_d{D} e
com _rolling_mode_w{w}_d1 (com --porcentagem, _rolling_mode_w{p}pct_d1). Sem
passo, o d e o proprio w: _rolling_mode_w{w}_d{w} e _rolling_mode_w{p}pct_d{p}pct.

  AP85_AP85-441_Chr1A_k19_sc500_rolling_mode_w5pct_d1.csv
  AP85_AP85-441_Chr1A_k19_sc500_rolling_mode_w5pct_d5pct.csv   (sem passo)

Colunas: window_id (record_id_start_end), record_id, ksize, scaled, w (quantas
janelas da tabela a janela maior junta: sem passo, o ultimo bloco pode ter de
w/2 a 1,5w), d (o passo, em janelas: 1, ou o w do registro sem passo), start, end,
species e vote_fraction (a fracao dos votos que foi para a especie mais
votada; NA quando ninguem votou). start e end sao o inicio da primeira janela
da tabela e o fim da ultima: as posicoes em pb servem a pintura.

AS PROPORCOES (pedido do Yuri, 24/11): depois do vote_fraction, uma coluna por
especie, prop_<especie> = a fracao dos votos do trecho que foi para ela, com o
mesmo denominador do vote_fraction (so as janelas que votaram; empate e NA
ficam fora). Somam 1; NA quando ninguem votou. A ordem: prop_spontaneum e
prop_officinarum primeiro (as duas que a pintura usa), depois as outras do
--especies (o SPECIES do config) e, se houver, uma especie da tabela que nao
esta nele. A pintura --modo moda pinta cada trecho com a MAIOR entre
prop_spontaneum e prop_officinarum.

Uso (o rolling_mode.job monta a linha a partir do manifesto):

  python3 rolling_mode.py --pasta PRE_ROLLING_DIR/<conjunto>/Chr01_Hap1 \\
      --saida ROLLING_DIR/<conjunto>/Chr01_Hap1 --w 5 10 20 30 50 --porcentagem \\
      [--sem-passo] [--ks 19 31] [--scaleds 500] [--especies officinarum ...]

--pasta tambem aceita um CSV so. Cada CSV e escrito num temporario e
renomeado no fim: um CSV pela metade nunca fica com o nome final.
"""
from __future__ import annotations

import argparse
import csv
import math
import os
import re
import sys
import traceback
from pathlib import Path

COLUNAS = ["window_id", "record_id", "ksize", "scaled", "w", "d", "start", "end",
           "species", "vote_fraction"]
# as proporcoes vem depois, prop_<especie>; estas duas primeiro (a pintura usa)
PRIMEIRAS = ("spontaneum", "officinarum")
ESPECIES_PADRAO = ["officinarum", "robustum", "spontaneum", "barberi"]
NECESSARIAS = ("record_id", "window_size", "step", "ksize", "scaled", "start", "end", "species")
CONSTANTES = ("window_size", "step", "ksize", "scaled")    # um valor por arquivo
EMPATE = "empate"
SEM_DADO = ("", "NA")                                     # como o pre-rolling-mode escreve
# o nome dos CSV do pre-rolling-mode: <cromossomo>_k<k>_sc<N>_w<W>_d<D>.csv
NOME = re.compile(r"^(?P<base>.+_k(?P<k>\d+)_sc(?P<sc>\d+))_w(?P<W>\d+)_d(?P<D>\d+)\.csv$")


class Recusado(Exception):
    """Um arquivo que nao da para usar; os outros da pasta continuam."""


def log(etapa: str, msg: str, nivel: str = "INFO") -> None:
    # o formato do resto do KaMcEs ('INFO [etapa] ...'), que o monitorar le
    print(f"{nivel} [{etapa}] {msg}", flush=True)


def parse_args(argv=None):
    p = argparse.ArgumentParser(
        description="Moda movel das especies vencedoras do pre-rolling-mode (CSV).")
    p.add_argument("--pasta", required=True,
                   help="pasta de um cromossomo na arvore do pre-rolling-mode, ou um CSV dele")
    p.add_argument("--saida", required=True,
                   help="pasta do cromossomo na arvore da moda (os CSV vao para w<W>_d<D>/)")
    p.add_argument("--w", type=int, nargs="+", required=True,
                   help="larguras da moda, em janelas (impares); com --porcentagem, em %% do registro")
    p.add_argument("--porcentagem", action="store_true",
                   help="o --w e a porcentagem das janelas de cada registro")
    p.add_argument("--sem-passo", action="store_true",
                   help="blocos de w janelas lado a lado, sem sobreposicao (d = w); o resto "
                        "do registro vira bloco se tiver w/2 janelas ou mais, senao entra no ultimo")
    p.add_argument("--ks", type=int, nargs="+", help="so estes k (padrao: todos)")
    p.add_argument("--scaleds", type=int, nargs="+", help="so estes scaled (padrao: todos)")
    p.add_argument("--especies", nargs="+", default=ESPECIES_PADRAO,
                   help="as especies (o SPECIES do config): uma coluna prop_<especie> para "
                        "cada, spontaneum e officinarum primeiro")
    args = p.parse_args(argv)
    for w in args.w:
        if args.porcentagem and not 1 <= w <= 100:
            p.error(f"--porcentagem: {w} fora de 1 a 100")
        if not args.porcentagem and (w < 1 or w % 2 == 0):
            p.error(f"--w {w}: a largura da moda e um numero IMPAR de janelas (1, 3, 5, ...)")
    return args


def impar_mais_proximo(x: float) -> int:
    """O impar mais proximo de x; no meio do caminho, o menor."""
    a = 2 * math.floor((x - 1) / 2) + 1
    return a if x - a <= a + 2 - x else a + 2


def largura(w: int, porcentagem: bool, n: int) -> int:
    """Quantas janelas da tabela a janela maior cobre neste registro."""
    if not porcentagem:
        return w
    alvo = impar_mais_proximo(w / 100 * n)
    teto = n if n % 2 == 1 else n - 1                    # w impar e no maximo n
    return max(1, min(alvo, teto))


def nome_saida(base: str, w: int, porcentagem: bool, sem_passo: bool = False) -> str:
    """O nome do CSV de saida: d = 1, ou o proprio w sem passo."""
    sufixo = "pct" if porcentagem else ""
    d = f"{w}{sufixo}" if sem_passo else "1"
    return f"{base}_rolling_mode_w{w}{sufixo}_d{d}.csv"


def arquivos_de(args) -> list:
    """Os CSV do pre-rolling-mode pedidos; o k e o scaled pelo nome."""
    pasta = Path(args.pasta)
    if pasta.is_file():
        if NOME.match(pasta.name) is None:
            raise Recusado(f"{pasta.name} nao tem o nome de um CSV do pre-rolling-mode "
                           "(<cromossomo>_k<k>_sc<N>_w<W>_d<D>.csv)")
        return [pasta]
    if not pasta.is_dir():
        raise Recusado(f"{pasta} nao existe")
    todos = sorted(p for p in pasta.glob("*.csv") if not p.name.startswith("."))
    escolhidos = []
    for p in todos:
        m = NOME.match(p.name)
        if m is None or "_rolling_mode_" in p.name:
            continue
        if args.ks and int(m["k"]) not in args.ks:
            continue
        if args.scaleds and int(m["sc"]) not in args.scaleds:
            continue
        escolhidos.append(p)
    if not escolhidos:
        filtro = []
        if args.ks:
            filtro.append("k " + ",".join(map(str, args.ks)))
        if args.scaleds:
            filtro.append("scaled " + ",".join(map(str, args.scaleds)))
        raise Recusado(f"nenhum CSV do pre-rolling-mode{' de ' + ', '.join(filtro) if filtro else ''} "
                       f"em {pasta} ({len(todos)} CSV na pasta)")
    return escolhidos


def le_tabela(caminho: Path) -> dict:
    """A tabela do pre-rolling-mode, registro a registro, na ordem do arquivo."""
    import numpy as np

    with caminho.open(encoding="utf-8", newline="") as fh:
        leitor = csv.reader(fh)
        cabecalho = next(leitor, None)
        if cabecalho is None:
            raise Recusado("arquivo vazio")
        col = {c: i for i, c in enumerate(cabecalho)}
        falta = [c for c in NECESSARIAS if c not in col]
        if falta:
            raise Recusado(f"faltam as colunas {', '.join(falta)} (e um CSV do pre-rolling-mode?)")
        i_rec, i_ini, i_fim, i_esp = col["record_id"], col["start"], col["end"], col["species"]
        i_const = [col[c] for c in CONSTANTES]
        registros, primeiro = [], None
        rec_atual, ini, fim, esp = None, [], [], []
        vistos = set()

        def fecha():
            if rec_atual is not None:
                registros.append((rec_atual, np.array(ini, dtype=np.int64),
                                  np.array(fim, dtype=np.int64), esp))

        for linha in leitor:
            if not linha:
                continue
            constantes = [linha[i] for i in i_const]
            if primeiro is None:
                primeiro = constantes
            elif constantes != primeiro:
                raise Recusado(f"{'/'.join(CONSTANTES)} variam dentro do arquivo "
                               f"({'/'.join(primeiro)} e {'/'.join(constantes)})")
            rec = linha[i_rec]
            if rec != rec_atual:
                if rec in vistos:
                    raise Recusado(f"o registro {rec} aparece em dois trechos do arquivo")
                fecha()
                vistos.add(rec)
                rec_atual, ini, fim, esp = rec, [], [], []
            ini.append(int(linha[i_ini]))
            fim.append(int(linha[i_fim]))
            esp.append(linha[i_esp])
        fecha()
    if not registros:
        raise Recusado("o arquivo nao tem janelas")
    for rec, a, _f, _e in registros:
        if len(a) > 1 and (np.diff(a) <= 0).any():
            raise Recusado(f"as janelas do registro {rec} nao estao em ordem de inicio")
    return {"registros": registros, **dict(zip(CONSTANTES, map(int, primeiro)))}


def trechos(n: int, w: int, sem_passo: bool = False):
    """Os trechos [a, b] (indices da tabela, inclusivos) das janelas maiores de
    um registro com n janelas.

    d = 1: uma janela maior comecando em cada janela, enquanto couberem w.
    Sem passo: blocos de w lado a lado; o resto do fim vira um bloco proprio se
    tiver pelo menos w/2 janelas, e entra no ultimo bloco se tiver menos.
    Com menos de w janelas, nenhum trecho."""
    import numpy as np

    if w > n:
        return np.empty(0, np.int64), np.empty(0, np.int64)
    if not sem_passo:
        a = np.arange(n - w + 1, dtype=np.int64)
        return a, a + w - 1
    k, resto = divmod(n, w)
    a = np.arange(k, dtype=np.int64) * w
    b = a + w - 1
    if resto and 2 * resto >= w:                         # quase um bloco: bloco proprio
        a = np.append(a, k * w)
        b = np.append(b, n - 1)
    elif resto:                                          # um pedacinho: entra no ultimo
        b[-1] = n - 1
    return a, b


def colunas_prop(especies, presentes) -> list:
    """As especies das colunas prop_: spontaneum e officinarum primeiro, depois
    as outras do --especies na ordem dele, e por ultimo (em ordem alfabetica)
    alguma da tabela que nao esta no --especies."""
    ordem = [e for e in PRIMEIRAS if e in especies or e in presentes]
    ordem += [e for e in especies if e not in ordem]
    ordem += sorted(e for e in presentes if e not in ordem)
    return ordem


def decide(codigos, a, b, n_esp: int, com_votos: bool = False):
    """(rotulo, fracao dos votos) de cada trecho [a, b] da tabela de um registro;
    com com_votos, tambem (votos por especie, total de votos), para as
    proporcoes.

    codigos: 0..n_esp-1 = especie; n_esp = "empate"; n_esp + 1 = NA. As contagens
    de cada trecho saem de somas acumuladas: o custo nao depende do tamanho."""
    import numpy as np

    m = len(a)
    if m == 0:
        if com_votos:
            return (np.empty(0, np.int64), np.empty(0, np.float64),
                    np.zeros((0, n_esp), np.int64), np.zeros(0, np.int64))
        return np.empty(0, np.int64), np.empty(0, np.float64)

    def contagem(alvo):
        acum = np.concatenate(([0], np.cumsum(codigos == alvo)))
        return acum[b + 1] - acum[a]

    empates = contagem(n_esp)
    if n_esp == 0:                                       # nenhuma especie no arquivo
        rotulo = np.where(empates > 0, n_esp, n_esp + 1)
        if com_votos:
            return (rotulo, np.full(m, np.nan), np.zeros((m, 0), np.int64),
                    np.zeros(m, np.int64))
        return rotulo, np.full(m, np.nan)
    votos = np.column_stack([contagem(s) for s in range(n_esp)])
    topo = votos.max(axis=1)
    total = votos.sum(axis=1)
    no_topo = (votos == topo[:, None]) & (topo[:, None] > 0)
    n_topo = no_topo.sum(axis=1)
    # a janela do meio de cada trecho (num trecho par, a primeira das duas do meio)
    centro = codigos[a + (b - a) // 2]
    centro_vota = centro < n_esp
    centro_no_topo = centro_vota & no_topo[np.arange(m), np.where(centro_vota, centro, 0)]
    rotulo = np.where(n_topo > 1, np.where(centro_no_topo, centro, n_esp), votos.argmax(axis=1))
    rotulo = np.where(total == 0, np.where(empates > 0, n_esp, n_esp + 1), rotulo)
    fracao = np.where(total > 0, topo / np.maximum(total, 1), np.nan)
    if com_votos:
        return rotulo, fracao, votos, total
    return rotulo, fracao


def moda(codigos, w: int, n_esp: int, sem_passo: bool = False):
    """A moda de um registro: (rotulo, fracao dos votos) por janela maior."""
    a, b = trechos(len(codigos), w, sem_passo)
    return decide(codigos, a, b, n_esp)


def processa(arq: Path, saida: Path, ws, porcentagem: bool, sem_passo: bool = False,
             especies_cfg=None) -> list:
    """Todos os w de um CSV do pre-rolling-mode; devolve as linhas do log."""
    import numpy as np

    m = NOME.match(arq.name)
    tab = le_tabela(arq)
    especies = sorted({e for _r, _a, _f, esp in tab["registros"] for e in esp}
                      - {EMPATE, *SEM_DADO})
    nomes = np.array(especies + [EMPATE, "NA"], dtype=object)
    # as colunas prop_: a posicao de cada uma entre as especies da tabela
    # (-1 = a especie nao aparece neste arquivo: proporcao 0)
    props = colunas_prop(list(especies_cfg or ESPECIES_PADRAO), especies)
    i_prop = [especies.index(e) if e in especies else -1 for e in props]
    cabecalho = COLUNAS + [f"prop_{e}" for e in props]
    codigo = {e: i for i, e in enumerate(especies)}
    codigo[EMPATE] = len(especies)
    registros = [(rec, ini, fim, np.array([codigo.get(e, len(especies) + 1) for e in esp],
                                          dtype=np.int64))
                 for rec, ini, fim, esp in tab["registros"]]
    pasta = saida / f"w{tab['window_size']}_d{tab['step']}"
    pasta.mkdir(parents=True, exist_ok=True)
    resumo = []
    unidade = "blocos" if sem_passo else "janelas maiores"
    for w_pedido in ws:
        destino = pasta / nome_saida(m["base"], w_pedido, porcentagem, sem_passo)
        tmp = destino.with_name(f".{destino.name}.{os.getpid()}.tmp")
        contas = np.zeros(len(nomes), dtype=np.int64)
        fracoes, larguras = [], []
        soma_prop, n_prop = np.zeros(len(props)), 0
        try:
            with tmp.open("w", encoding="utf-8", newline="") as fh:
                escrita = csv.writer(fh, lineterminator="\n")
                escrita.writerow(cabecalho)
                for rec, ini, fim, cod in registros:
                    w = largura(w_pedido, porcentagem, len(cod))
                    a, b = trechos(len(cod), w, sem_passo)
                    if len(a) == 0:
                        log(arq.name, f"{rec}: {len(cod)} janelas, menos que w = {w}: "
                                      + ("nenhum bloco" if sem_passo else "nenhuma janela maior"),
                            "WARN")
                        continue
                    rotulo, fracao, votos, total_v = decide(cod, a, b, len(especies),
                                                            com_votos=True)
                    # as proporcoes: votos de cada especie / votos do trecho
                    prop = np.zeros((len(a), len(props)))
                    for j, i in enumerate(i_prop):
                        if i >= 0:
                            prop[:, j] = votos[:, i]
                    votou = total_v > 0
                    prop[votou] /= total_v[votou, None]
                    prop[~votou] = np.nan
                    soma_prop += prop[votou].sum(axis=0)
                    n_prop += int(votou.sum())
                    larguras.append(w)
                    contas += np.bincount(rotulo, minlength=len(nomes))
                    fracoes.append(fracao)
                    # w: quantas janelas o trecho junta (sem passo, o ultimo
                    # bloco pode ter mais); d: o passo, em janelas
                    passo = w if sem_passo else 1
                    for x0, x1, t, r, f, pr in zip(ini[a].tolist(), fim[b].tolist(),
                                                   (b - a + 1).tolist(), nomes[rotulo].tolist(),
                                                   fracao.tolist(), prop.tolist()):
                        escrita.writerow((f"{rec}_{x0}_{x1}", rec, tab["ksize"], tab["scaled"],
                                          t, passo, x0, x1, r, "NA" if f != f else repr(f),
                                          *("NA" if v != v else repr(v) for v in pr)))
            os.replace(tmp, destino)
        except BaseException:
            tmp.unlink(missing_ok=True)
            raise
        total = int(contas.sum())
        rotulo_w = (f"{w_pedido}%" if porcentagem else str(w_pedido)) + (" sem passo" if sem_passo else "")
        if total == 0:
            # todo registro e mais curto que w: o CSV sai so com o cabecalho
            resumo.append(f"w={rotulo_w}: nenhum trecho (todo registro tem menos "
                          f"de w janelas) -> {destino}")
            continue
        partes = ", ".join(f"{n} {100 * c / total:.1f}%"
                           for n, c in zip(nomes.tolist(), contas.tolist()) if c)
        todas = np.concatenate(fracoes)
        # sem voto nenhum (so empate e NA) nao ha fracao: "?" em vez de "nan%"
        mediana = (f"{100 * np.nanmedian(todas):.0f}%" if np.isfinite(todas).any()
                   else "?")
        media = (", ".join(f"{e} {100 * v / n_prop:.1f}%" for e, v in zip(props, soma_prop))
                 if n_prop else "?")
        resumo.append(f"w={rotulo_w} (w usado: {', '.join(map(str, sorted(set(larguras))))}): "
                      f"{total:,} {unidade}; {partes}; votos da vencedora (mediana) "
                      f"{mediana}; proporcao media: {media} -> {destino}")
    return resumo


def roda(args) -> int:
    saida = Path(args.saida)
    arquivos = arquivos_de(args)
    unidade = "% de cada registro" if args.porcentagem else "janelas"
    passo = "d = w (sem passo: blocos lado a lado)" if args.sem_passo else "d = 1"
    log("inicio", f"{len(arquivos)} arquivo(s) de {args.pasta}; w = "
                  f"{' '.join(map(str, args.w))} ({unidade}), {passo} -> {saida}")
    falhas = 0
    for arq in arquivos:
        try:
            for linha in processa(arq, saida, args.w, args.porcentagem, args.sem_passo,
                                  args.especies):
                log(arq.name, linha)
        except Recusado as exc:
            falhas += 1
            log(arq.name, f"RECUSADO: {exc}", "ERROR")
        except (OSError, ValueError, IndexError) as exc:   # CSV ilegivel
            falhas += 1
            log(arq.name, f"RECUSADO: nao deu para ler ({type(exc).__name__}: {exc})", "ERROR")
    if falhas:
        log("fim", f"{falhas} de {len(arquivos)} arquivo(s) recusado(s) (veja acima)", "ERROR")
        return 1
    log("fim", f"{len(arquivos)} arquivo(s) x {len(args.w)} largura(s) em {saida}")
    return 0


def main(argv=None) -> int:
    args = parse_args(argv)
    try:
        return roda(args)
    except Recusado as exc:
        log("rolling-mode", str(exc), "ERROR")
        return 1
    except KeyboardInterrupt:
        log("rolling-mode", "interrompido (usuario ou fila)", "ERROR")
        return 130
    except Exception as exc:                   # noqa: BLE001
        log("inesperado", f"{type(exc).__name__}: {exc}", "ERROR")
        traceback.print_exc()
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
