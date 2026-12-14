#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
pintura_chromdraw.py - a pintura da MODA MOVEL no chromDraw
(./kamces pintura --modo moda).

  python3 pintura_chromdraw.py <pasta_do_cromossomo> <saida>
          [--centromeros <arquivo>] [--telomeros <arquivo>] [--telomeros-min 100]
  python3 pintura_chromdraw.py --centromeros <arquivo> --conferir [--lista <manifesto>]
          (so le o arquivo; com {cromossomo} no caminho, um por cromossomo da lista)

<pasta_do_cromossomo> e a pasta dele na arvore do ./kamces rolling-mode
(ROLLING_DIR/<conjunto>/<cromossomo>), com uma subpasta por janela do sliding
(w<W>_d<D>). Para cada janela do sliding x registro do FASTA x k x scaled x
tipo de passo sai UMA FIGURA, com uma barra (um "cromossomo" do chromDraw) por
largura da moda, ate 5 por figura; mais larguras viram mais figuras (_2, _3).
As larguras em janelas vem antes das larguras em %, cada grupo em ordem
crescente. As figuras de d = 1 e as de sem passo saem separadas.

QUEM DESENHA E O chromDraw (Bioconductor; Janecka e Lysak), pelo chromdraw.R:
este script so monta a entrada dele (o formato de texto KARYOTYPE/CHR/BLOCK do
pacote) e acaba o SVG que ele grava.

QUEM RECEBE CADA JANELA MAIOR (pedido do Yuri, 24/11)
  - a MAIOR entre prop_spontaneum e prop_officinarum, as colunas do
    rolling-mode (a fracao dos votos do trecho que foi para cada uma). O
    robustum e o barberi nao pintam: um trecho com 50% robustum, 30%
    spontaneum e 20% officinarum vai para o spontaneum;
  - as duas iguais (inclusive as duas em zero, quando so robustum ou barberi
    votaram): "empate", cinza;
  - ninguem votou (as proporcoes em NA): cinza se o trecho tinha janela
    empatada, branco se so NA - como antes.
  O CSV do rolling-mode precisa ter as colunas prop_: um de antes de 24/11 e
  recusado (rode o rolling-mode de novo).

COMO CADA BARRA E PINTADA
  - d = 1 (pedido do Yuri, 29/10): as janelas maiores se sobrepoem, e cada
    ponto da barra e coberto por varias. O ponto e dividido NA LARGURA da
    barra pela proporcao das ESPECIES entre as janelas maiores que passam por
    ele: 60% spontaneum e 40% officinarum = 60% da largura roxa e 40% verde, na
    ordem da legenda, da esquerda para a direita. Bloco limpo sai com uma cor
    so, e a transicao vira uma diagonal do tamanho da janela maior - fica
    claro onde ela esta. "empate" e NA nao entram na proporcao (como no voto
    da moda): um ponto sem nenhuma especie fica cinza se alguma janela maior
    nele e empate, e branco se todas sao NA. A proporcao e a de cada passo do
    sliding, sem agrupar; entre dois passos a divisao e ligada por uma reta
    (os pontos que caem na reta saem do desenho, sem mudar nada nele). Esta
    divisao e desenhada no SVG, dentro da barra que o chromDraw desenhou (a
    escolha do Yuri: o chromDraw so pinta blocos de cor solida).
  - sem passo: os blocos nao se sobrepoem; cada um pinta o proprio trecho, do
    centro da sua primeira janela do sliding (menos meio passo) ao centro da
    ultima (mais meio passo). Quem pinta e o chromDraw. As pontas levam a cor
    do primeiro e do ultimo bloco.
  - a barra vai de 0 ao fim da ultima janela do registro. Branco = NA.

O ACABAMENTO DO SVG (decisao de 29/10)
  - o chromDraw contorna cada bloco de preto; com w pequeno sao centenas de
    blocos, e as linhas viravam listras pretas que escondiam o dado. Ficam as
    pontas pretas, o contorno de cada barra e os nomes; sai so a linha entre
    blocos vizinhos, que e redundante (blocos vizinhos tem cores diferentes);
  - o chromDraw nao desenha titulo, legenda nem eixo: entram aqui - o eixo y
    com a posicao em Mb (pedido do Yuri, 29/10) e o w de cada barra em
    janelas e em Mb embaixo dela.
  - TODO trecho e desenhado, sem agrupar (pedido do Yuri, 29/10): so blocos
    vizinhos com exatamente a mesma cor viram um retangulo so, e so saem da
    divisao do d = 1 os pontos que caem exatamente na reta - o desenho e o
    mesmo. O preco e o tempo: o chromDraw ordena os blocos em tempo
    quadratico (medido aqui: 20 mil blocos numa barra, ~13 s por barra; 100
    mil, ~5 min), e o SVG cresce com os blocos e os vertices.
  - PNG: so se o pacote rsvg estiver no R_ENV_DIR (o SVG sai sempre).

O CENTROMERO (pedido do Yuri, 30/10: o estilo "colchete" das quatro opcoes)
  - o intervalo do CentIER (github.com/simon19891216/CentIER) vira um
    colchete fino a direita de cada barra, do inicio ao fim do intervalo, FORA
    da barra (a ~4 unidades da borda): a pintura da ancestralidade fica
    inteira. Mais um item na legenda e uma frase no rodape.
  - o arquivo e o <genoma>_centromere_range.txt do CentIER: sem cabecalho, uma
    linha por intervalo, cromossomo inicio fim (pb). O nome do cromossomo e o
    record_id dos CSV (o Yuri confirmou que sao iguais). Todas as linhas de um
    registro viram colchete (com --mul_cents o CentIER da mais de uma);
    registro sem linha fica sem marca, com aviso; o que passa do fim da barra
    e cortado nela, com aviso. Contar de 0 ou de 1 nao muda nada nesta escala.
  - so o intervalo: o nucleo de satelite (_monomer_in_centromere.txt) fica de
    fora, como o Yuri escolheu.

O TELOMERO (pedido do Yuri, 30/10: o estilo "triangulos a esquerda")
  - a saida do `tidk search` (um TSV: id, window, forward_repeat_number,
    reverse_repeat_number; window = o FIM da janela) vira um triangulo preto a
    esquerda de cada barra, apontando para ela, em cada janela com
    TELOMEROS_MIN (padrao 100, a escolha do Yuri) ou mais repeticoes, somando
    as duas fitas (TTTAGGG + CCCTAAA): nas pontas, o telomero; no meio, uma
    repeticao telomerica interna (ITS). Fora da barra (a ponta do triangulo a
    ~4 unidades da borda). As pontas pretas do chromDraw continuam so desenho.
  - o nome no TSV e o record_id dos CSV, como no CentIER. Registro sem linha:
    sem marca, com aviso; registro sem janela acima do corte: o rodape diz.

UM ARQUIVO POR CROMOSSOMO (pedidos do Yuri, 30/10 e 03/11)
  - CENTROMEROS e TELOMEROS aceitam, no caminho:
      {cromossomo}   o nome do FASTA do cromossomo, sem a extensao e SEM o
                     rotulo da validacao (Chr01_Hap1, Chr01_of, Chr01_npXsp,
                     AP85-441_Chr1A); sem o FASTA, o nome da pasta
      {pasta_fasta}  a pasta do FASTA (chr_SP, chr_valid): um caminho so para
                     o principal e a validacao
      * ? [          o arquivo que casar (um so; mais de um e erro): o CentIER
                     poe o nome do FASTA inteiro, com a extensao, no nome
      {pasta_fasta}/Centier/{cromossomo}/*_centromere_range.txt
      {pasta_fasta}/tidk/{cromossomo}/{cromossomo}_telomeric_repeat_windows.tsv
    O FASTA de cada cromossomo vem na 3a coluna do manifesto (--fasta), posto
    pelo ./kamces a partir das pastas do config. Cromossomo sem arquivo, ou
    sem FASTA (um nome antigo), fica sem a marca, com aviso. Sem
    {cromossomo}/{pasta_fasta}, um arquivo so vale para todos.
  - as duas marcas vao numa segunda linha da legenda, embaixo das cores.

Os CSV sao lidos em fluxo, um registro por vez, e os trechos de composicao do
d = 1 ficam em arrays: 5 barras de 1 milhao de linhas cabem em ~600 MB (no
pior caso, um dado sorteado).

Ambiente: KAMCES_W e KAMCES_D (a janela do sliding; vazios = todas),
KAMCES_SCALEDS (so esses scaled), KAMCES_CENTROMEROS e KAMCES_TELOMEROS (os
arquivos do CentIER e do tidk, padrao do --centromeros e do --telomeros; vazio
= sem marca), KAMCES_TELOMEROS_MIN (o corte do tidk, padrao 100), R_ENV_DIR
(onde esta o chromDraw).
"""
from __future__ import annotations

import argparse
import array
import csv
import glob
import heapq
import html
import math
import os
import re
import shutil
import statistics
import subprocess
import sys
import tempfile
from pathlib import Path

POR_FIGURA = 5
# as mesmas cores da pintura.R (a raiz do nome da especie)
PALETA = {"barberi": (190, 71, 67), "officinarum": (107, 202, 112),
          "robustum": (0, 89, 160), "spontaneum": (198, 107, 191)}
COR_EMPATE = (201, 201, 206)
COR_OUTRA = (85, 85, 85)                 # uma especie fora da paleta
EMPATE = "empate"
SEM_DADO = ("", "NA")
# as colunas do rolling_mode.py, nesta ordem; depois delas, as prop_<especie>
COLS = ["window_id", "record_id", "ksize", "scaled", "w", "d", "start", "end",
        "species", "vote_fraction"]
# a pintura: cada janela maior vai para a maior destas duas proporcoes
DISPUTA = ("spontaneum", "officinarum")


def colunas_disputa(cab) -> tuple:
    """Os indices de prop_spontaneum e prop_officinarum no cabecalho, ou
    ValueError dizendo o que falta."""
    if cab is None or list(cab[:len(COLS)]) != COLS:
        raise ValueError(f"as colunas nao sao as do rolling-mode ({cab})")
    falta = [f"prop_{e}" for e in DISPUTA if f"prop_{e}" not in cab]
    if falta:
        raise ValueError(f"sem as colunas {', '.join(falta)}: CSV do rolling-mode de antes "
                         "de 24/11 - rode o ./kamces rolling-mode de novo")
    return tuple(cab.index(f"prop_{e}") for e in DISPUTA)


def vence_disputa(c, i_sp: int, i_of: int) -> tuple:
    """(rotulo, proporcao da vencedora) de uma linha do rolling-mode: a maior
    entre spontaneum e officinarum; iguais = empate; sem voto = o species da
    linha (empate ou NA)."""
    a, b = c[i_sp], c[i_of]
    if a in SEM_DADO or b in SEM_DADO:
        return (EMPATE if c[8] == EMPATE else None), float("nan")
    a, b = float(a), float(b)
    if a > b:
        return DISPUTA[0], a
    if b > a:
        return DISPUTA[1], b
    return EMPATE, a
SUBPASTA = re.compile(r"^w(\d+)_d(\d+)$")
# <cromossomo>_k<k>_sc<N>_rolling_mode_w<w>[pct]_d<d>[pct].csv
PADRAO = re.compile(r"^(?P<base>.+)_k(?P<k>\d+)_sc(?P<sc>\d+)_rolling_mode_"
                    r"w(?P<w>\d+)(?P<wp>pct)?_d(?P<d>\d+)(?P<dp>pct)?\.csv$")
R_SCRIPT = Path(__file__).resolve().parent / "chromdraw.R"
LARGURA_BARRA = 60                       # CHROMOSOMEWIDTH do chromDraw (canvas.h)
FONTE = "Helvetica, Arial, sans-serif"
TINTA_CEN = "#111"                       # o colchete do centromero e o triangulo do telomero
ROTULO_CEN = "centr\u00f4mero (CentIER)"
MARCADOR = "{cromossomo}"                # no caminho: um arquivo por cromossomo
MARCADOR_PASTA = "{pasta_fasta}"         # a pasta do FASTA do cromossomo (chr_SP, chr_valid)
TIDK_COLS = ("id", "window", "forward_repeat_number", "reverse_repeat_number")
_AVISOS: set = set()                     # um aviso igual so uma vez por execucao


def log(etapa: str, msg: str, nivel: str = "INFO") -> None:
    # o formato do resto do KaMcEs ('INFO [etapa] ...'), que o monitorar le
    print(f"{nivel} [{etapa}] {msg}", flush=True)


# ------------------------------------------------------------------ textos --
def legivel_pb(x: int) -> str:
    if x >= 1_000_000 and x % 1_000_000 == 0:
        return f"{x // 1_000_000} Mb"
    if x >= 1_000 and x % 1_000 == 0:
        return f"{x // 1_000} kb"
    return f"{x} pb"


def virgula(x: float, casas: int = 1) -> str:
    return f"{x:.{casas}f}".replace(".", ",")


def milhar(x: int) -> str:
    return f"{x:,}".replace(",", ".")


def tamanho(pb: float) -> str:
    """O tamanho de um trecho para a legenda da barra: Mb, kb ou pb."""
    if pb >= 1e6:
        return f"{virgula(pb / 1e6)} Mb"
    if pb >= 1e3:
        return f"{virgula(pb / 1e3)} kb"
    return f"{int(round(pb))} pb"


def raiz_especie(nome: str) -> str:
    for r in PALETA:
        if nome.startswith(r):
            return r
    return nome


def ordem_cat(c) -> tuple:
    """A ordem das categorias na legenda e na divisao da barra (da esquerda
    para a direita): as especies da paleta, as outras em ordem alfabetica, o
    empate e, por ultimo, o sem dado."""
    if c is None:
        return (3, 0, "")
    if c == EMPATE:
        return (2, 0, "")
    r = raiz_especie(c)
    return (0, list(PALETA).index(r), c) if r in PALETA else (1, 0, c)


def rotulo_categoria(cat: str) -> str:
    if cat == EMPATE:
        return "empate (sem vencedora)"
    if cat is None:
        return "sem dado (trecho sem hash)"
    return f"S. {raiz_especie(cat)}"


def avisa(etapa: str, msg: str) -> None:
    """WARN uma vez so: o mesmo registro entra em varias figuras (k, scaled,
    passo), e o aviso dele nao precisa se repetir em todas."""
    if (etapa, msg) not in _AVISOS:
        _AVISOS.add((etapa, msg))
        log(etapa, msg, "WARN")


# ------------------------------------------------------------- centromero --
def le_centromeros(arq: str) -> dict:
    """O <genoma>_centromere_range.txt do CentIER: sem cabecalho, uma linha por
    intervalo, cromossomo inicio fim (pb), separados por TAB (o centIER.py
    grava assim). Linhas vazias ou com # sao puladas; colunas a mais, ignoradas.
    Devolve {cromossomo: [(inicio, fim), ...]}, na ordem do arquivo. Inicio
    maior que o fim e o mesmo intervalo: sai virado, com aviso."""
    cen: dict = {}
    with open(arq, encoding="utf-8") as fh:
        for n, linha in enumerate(fh, 1):
            c = linha.split()
            if not c or c[0].startswith("#"):
                continue
            if len(c) < 3:
                raise ValueError(f"linha {n}: esperava 3 colunas (cromossomo, inicio, fim) "
                                 f"e achei {len(c)}")
            try:
                a, b = int(c[1]), int(c[2])
            except ValueError:
                raise ValueError(f"linha {n}: inicio e fim tem que ser inteiros, em pb "
                                 f"(achei {c[1]!r} e {c[2]!r})") from None
            if a < 0 or b < 0:
                raise ValueError(f"linha {n}: posicao negativa ({a}, {b})")
            if a > b:
                avisa("centromero", f"linha {n}: {c[0]} com o inicio ({a}) depois do fim ({b}); "
                                    "uso o intervalo virado")
                a, b = b, a
            cen.setdefault(c[0], []).append((a, b))
    if not cen:
        raise ValueError("nenhum intervalo no arquivo")
    return cen


def mb_intervalo(a: float, b: float, traco: str = "-") -> str:
    """'41,20-44,00 Mb'. O log fica em ASCII (o monitorar le); o rodape da
    figura usa o traco de intervalo (meia-risca)."""
    return f"{virgula(a / 1e6, 2)}{traco}{virgula(b / 1e6, 2)} Mb"


def centromeros_da_barra(rotulo: str, intervalos: list, L: int) -> list:
    """Os intervalos de um registro, dentro de 0..L (L = o fim da barra, o fim
    da ultima janela): o que passa do fim e cortado nele, com aviso; o que
    comeca depois do fim fica sem marca, com aviso."""
    dentro = []
    for a, b in intervalos:
        if a >= L:
            avisa(rotulo, f"centromero {mb_intervalo(a, b)} comeca depois do fim da barra "
                          f"({virgula(L / 1e6, 2)} Mb): sem marca")
            continue
        if b > L:
            avisa(rotulo, f"centromero {mb_intervalo(a, b)} passa do fim da barra "
                          f"({virgula(L / 1e6, 2)} Mb): o colchete para nele")
            b = L
        dentro.append((a, b))
    return dentro


# ---------------------------------------------------------------- telomero --
def le_telomeros(arq: str, minimo: int) -> dict:
    """O TSV do `tidk search`: cabecalho com id, window, forward_repeat_number
    e reverse_repeat_number (e telomeric_repeat), uma linha por janela. window
    e o FIM da janela: o tidk anda de janela em janela, e a ultima termina no
    fim do registro. TAB (ou virgula, nas versoes antigas). Devolve
    {registro: {"marcas": [(inicio, fim, n)], "janela": tamanho, "fim": fim da
    ultima janela, "rep": a repeticao}}, com as janelas de `minimo` ou mais
    repeticoes, somando as duas fitas (forward + reverse)."""
    with open(arq, encoding="utf-8") as fh:
        cab = fh.readline()
        sep = "\t" if "\t" in cab else ","
        nomes = [c.strip() for c in cab.rstrip("\r\n").split(sep)]
        if any(c not in nomes for c in TIDK_COLS):
            raise ValueError("o cabecalho nao e o do tidk search (esperava as colunas "
                             + ", ".join(TIDK_COLS) + "; achei " + ", ".join(nomes)[:120] + ")")
        i_id, i_jan, i_f, i_r = (nomes.index(c) for c in TIDK_COLS)
        i_rep = nomes.index("telomeric_repeat") if "telomeric_repeat" in nomes else None
        por_reg: dict = {}
        rep = ""
        for n, linha in enumerate(fh, 2):
            if not linha.strip():
                continue
            c = linha.rstrip("\r\n").split(sep)
            try:
                fim, f, r = int(c[i_jan]), int(c[i_f]), int(c[i_r])
            except (ValueError, IndexError):
                raise ValueError(f"linha {n}: window e as duas contagens tem que ser inteiros") from None
            if i_rep is not None and not rep and len(c) > i_rep:
                rep = c[i_rep].strip()
            por_reg.setdefault(c[i_id], []).append((fim, f + r))
    if not por_reg:
        raise ValueError("nenhuma janela no arquivo")
    tel = {}
    for reg, jans in por_reg.items():
        jans.sort()
        marcas, tamanhos, ini = [], {}, 0
        for fim, n in jans:
            tamanhos[fim - ini] = tamanhos.get(fim - ini, 0) + 1
            if n >= minimo:
                marcas.append((ini, fim, n))
            ini = fim
        tel[reg] = {"marcas": marcas, "janela": max(tamanhos, key=tamanhos.get),
                    "fim": jans[-1][0], "rep": rep}
    return tel


def complemento_reverso(s: str) -> str:
    return s.upper().translate(str.maketrans("ACGT", "TGCA"))[::-1]


def telomeros_da_barra(info: dict, L: int) -> tuple:
    """As janelas acima do corte no desenho: o meio de cada uma, dentro de 0..L
    (a ultima janela do tidk termina no fim do registro, que pode passar um
    pouco do fim da barra: ai o triangulo fica na ponta). Devolve (posicoes,
    resumo para o log)."""
    marcas = info["marcas"]
    pos = [min(max((a + b) / 2, 0), L) for a, b, _n in marcas]
    inicio = bool(marcas) and marcas[0][0] == 0
    fim = bool(marcas) and marcas[-1][1] == info["fim"]
    internas = len(marcas) - int(inicio) - int(fim and not (inicio and len(marcas) == 1))
    resumo = (f"inicio {'sim' if inicio else 'nao'}, fim {'sim' if fim else 'nao'}, "
              f"{internas} janela(s) interna(s)")
    return pos, resumo


def nome_do_fasta(fasta: str) -> str:
    """O nome do cromossomo pelo FASTA, como o sliding faz, mas SEM o rotulo
    da validacao: sem .gz e sem a ultima extensao (Chr01_of.fa -> Chr01_of,
    AP85-441_Chr1A.fasta -> AP85-441_Chr1A)."""
    b = os.path.basename(fasta)
    if b.endswith(".gz"):
        b = b[:-3]
    return b.rsplit(".", 1)[0] if "." in b else b


def por_cromossomo(padrao: str) -> bool:
    """Um arquivo por cromossomo (o caminho tem {cromossomo} ou {pasta_fasta})."""
    return MARCADOR in padrao or MARCADOR_PASTA in padrao


def caminho_de(padrao: str, nome_chr: str, fasta: str = "") -> str:
    """{cromossomo} vira o nome do FASTA do cromossomo, sem a extensao e sem o
    rotulo da validacao (Chr01_Hap1, Chr01_of, AP85-441_Chr1A) - sem o FASTA,
    o nome da pasta do cromossomo; {pasta_fasta} vira a pasta do FASTA
    (LookupError se o caminho pede a pasta e o FASTA nao e conhecido)."""
    c = padrao.replace(MARCADOR, nome_do_fasta(fasta) if fasta else nome_chr)
    if MARCADOR_PASTA in c:
        if not fasta:
            raise LookupError(nome_chr)
        c = c.replace(MARCADOR_PASTA, os.path.dirname(os.path.abspath(fasta)))
    return c


def arquivo_de(caminho: str):
    """O arquivo do caminho; com * ? [ no caminho, o UNICO que casa (ValueError
    se casam varios: o caminho tem que ser mais preciso). None se nao ha."""
    if not any(ch in caminho for ch in "*?["):
        return caminho if os.path.isfile(caminho) else None
    achados = sorted(p for p in glob.glob(caminho) if os.path.isfile(p))
    if len(achados) > 1:
        raise ValueError(f"casa {len(achados)} arquivos ("
                         + ", ".join(os.path.basename(a) for a in achados[:4])
                         + "): deixe o caminho mais preciso")
    return achados[0] if achados else None


# ----------------------------------------------------------------- entrada --
def composicao(cont: dict):
    """A proporcao das especies num ponto, como chave exata: ((especie, peso),
    ...) com os pesos divididos pelo mdc (600:400 e 3:2 sao a mesma chave).
    Sem especie: (("empate", 1),) se ha janela empatada, ((None, 1),) se so NA."""
    esp = sorted((e, c) for e, c in cont.items() if c > 0 and e is not None and e != EMPATE)
    if esp:
        g = 0
        for _e, c in esp:
            g = math.gcd(g, c)
        return tuple((e, c // g) for e, c in esp)
    return ((EMPATE, 1),) if cont.get(EMPATE, 0) > 0 else ((None, 1),)


def le_resumo(arq: Path, sem_passo: bool, W: int) -> dict:
    """Um CSV do rolling-mode, lido em fluxo: por registro, o que a barra
    precisa (ver o cabecalho) e o resumo para o log, sem guardar as linhas.

    {registro: {"L": fim da ultima janela, "n": linhas, "w": w da 1a linha,
                "cont": {rotulo: linhas}, "vao": array dos comprimentos,
                "vfs": array das fracoes de voto,
                "blocos": [(x0, x1, rotulo)]          sem passo
                "trechos": [(x0, x1, composicao)]}}   d = 1
    rotulo None = NA. Sem passo, os blocos cobrem 0..L sem buraco (o limite
    entre dois vizinhos e o meio do caminho entre eles). Com d = 1, os trechos
    sao os pedacos de composicao constante: cada janela maior entra no seu
    inicio e sai depois do seu fim, e a composicao muda so ali."""
    def centros(a, b):                    # sem passo: o centro da 1a e o da ultima janela do sliding
        return a + (W - 1) / 2, b - (W - 1) / 2

    out: dict = {}
    with arq.open(encoding="utf-8", newline="") as fh:
        leitor = csv.reader(fh)
        cab = next(leitor, None)
        i_sp, i_of = colunas_disputa(cab)
        rec = res = ant = None
        x_ini = 0
        # d = 1: as janelas maiores que cobrem o ponto atual
        ativas: list = []                                 # heap de (fim + 1, ordem, rotulo)
        cont: dict = {}                                   # rotulo -> quantas cobrem o ponto
        ordem = 0

        def poe(x0, x1, esp):
            if x1 <= x0:
                return
            bl = res["blocos"]
            if bl and bl[-1][2] == esp and bl[-1][1] == x0:
                bl[-1] = (bl[-1][0], x1, esp)             # mesma cor: um bloco so
            else:
                bl.append((x0, x1, esp))

        chaves: list = []                                 # d = 1: as composicoes do registro
        tabela: dict = {}                                 # composicao -> indice em chaves

        def trecho(x0, x1):
            """Fecha o trecho [x0, x1) com a composicao atual (d = 1). Os trechos
            ficam em dois arrays (o inicio e o indice da composicao): um milhao
            de trechos cabe em ~12 MB."""
            if x1 <= x0 or not any(cont.values()):
                return
            chave = composicao(cont)
            i = tabela.get(chave)
            if i is None:
                i = tabela[chave] = len(chaves)
                chaves.append(chave)
            if res["ids"] and res["ids"][-1] == i and res["fim"] == x0:
                res["fim"] = x1                           # mesma proporcao: um trecho so
            else:
                res["xs"].append(x0)
                res["ids"].append(i)
                res["fim"] = x1

        def sai_ate(x):
            """Tira as janelas maiores que acabam antes de x, fechando um trecho
            a cada posicao em que a composicao muda."""
            nonlocal x_ini
            while ativas and ativas[0][0] < x:
                pos = ativas[0][0]
                trecho(x_ini, pos)
                while ativas and ativas[0][0] == pos:
                    _p, _o, rot = heapq.heappop(ativas)
                    cont[rot] -= 1
                x_ini = pos

        def fecha():
            nonlocal x_ini
            if res is None:
                return
            res["L"] = ant[1]
            if sem_passo:
                poe(x_ini, ant[1], ant[3])                # o ultimo vai ate o fim (a ponta)
            else:
                sai_ate(ant[1] + 2)                       # todas saem; o ultimo trecho fecha em L + 1
                # a divisao da barra sai aqui, e os trechos vao embora
                res["n_trechos"] = len(res["xs"])
                res["cats"] = {e for ch in chaves for e, _p in ch}
                res["mistura"] = mistura(res["xs"], res["fim"], res["ids"], chaves, res["L"])
                del res["xs"], res["ids"]

        for c in leitor:
            if not c:
                continue
            a, b, w = int(c[6]), int(c[7]), int(c[4])
            # a regiao vai para a maior entre spontaneum e officinarum (24/11)
            esp, vf = vence_disputa(c, i_sp, i_of)
            if c[1] != rec:
                fecha()
                if c[1] in out:
                    raise ValueError(f"o registro {c[1]} aparece em dois trechos do arquivo")
                rec, x_ini = c[1], 0                      # a primeira vem do 0 (a ponta)
                res = out[rec] = {"blocos": [], "xs": array.array("q"), "ids": array.array("i"),
                                  "fim": 0, "L": 0, "n": 0, "w": w, "cont": {},
                                  "vao": array.array("d"), "vfs": array.array("d")}
                ativas.clear()
                cont.clear()
                chaves.clear()
                tabela.clear()
                if not sem_passo:
                    x_ini = a
            elif sem_passo:
                lim = int(math.floor((centros(ant[0], ant[1])[1] + centros(a, b)[0]) / 2 + 0.5))
                poe(x_ini, lim, ant[3])
                x_ini = max(x_ini, lim)
            if not sem_passo:
                # as que acabaram antes de a saem; no proprio a, saem as que
                # acabam ali e entra esta, e so entao o trecho muda
                sai_ate(a)
                trecho(x_ini, a)
                while ativas and ativas[0][0] == a:
                    _p, _o, rot = heapq.heappop(ativas)
                    cont[rot] -= 1
                ordem += 1
                heapq.heappush(ativas, (b + 1, ordem, esp))
                cont[esp] = cont.get(esp, 0) + 1
                x_ini = a
            ant = (a, b, w, esp)
            res["n"] += 1
            res["cont"][esp or "NA"] = res["cont"].get(esp or "NA", 0) + 1
            res["vao"].append(b - a + 1)
            if vf == vf:
                res["vfs"].append(vf)
        fecha()
    return out


def registros_de(arq: Path) -> list:
    """Os registros de um CSV do rolling-mode, na ordem, so pela 2a coluna."""
    vistos: dict = {}
    with arq.open(encoding="utf-8", newline="") as fh:
        leitor = csv.reader(fh)
        cab = next(leitor, None)
        if cab is None or list(cab[:len(COLS)]) != COLS:   # o le_resumo diz o que esta errado
            return []
        for c in leitor:
            if len(c) > 1:
                vistos.setdefault(c[1], None)
    return list(vistos)


def trilhas_da_janela(sub: Path, scaleds: set) -> list:
    """As trilhas (um CSV do rolling-mode cada) de uma subpasta w<W>_d<D>."""
    trilhas = []
    for arq in sorted(sub.glob("*.csv")):
        if arq.name.startswith("."):
            continue
        m = PADRAO.match(arq.name)
        if m is None:
            continue
        pct = m["wp"] is not None
        if m["d"] == "1" and m["dp"] is None:
            sem_passo = False
        elif m["d"] == m["w"] and (m["dp"] is not None) == pct:
            sem_passo = True
        else:
            log(sub.name, f"{arq.name}: passo desconhecido (nem d1 nem d = w) - pulando", "WARN")
            continue
        if scaleds and m["sc"] not in scaleds:
            continue
        trilhas.append({"arq": arq, "k": int(m["k"]), "sc": int(m["sc"]), "wv": int(m["w"]),
                        "pct": pct, "sem_passo": sem_passo})
    return trilhas


# ------------------------------------------------------------- a mistura --
def _poe_ponto(ys, fs, y: float, f: float, tol: float = 1e-9) -> None:
    """Acrescenta (y, f) a uma borda, tirando antes o ponto do meio quando ele
    cai na reta entre o anterior e o novo (desvio de no maximo tol da largura
    da barra): o desenho nao muda."""
    while len(ys) >= 2:
        y0, f0, y1, f1 = ys[-2], fs[-2], ys[-1], fs[-1]
        if abs((y1 - y0) * (f - f0) - (y - y0) * (f1 - f0)) <= tol * max(abs(y - y0), 1.0):
            ys.pop()
            fs.pop()
        else:
            break
    ys.append(y)
    fs.append(f)


def mistura(xs, fim: int, ids, chaves: list, L: int) -> list:
    """A divisao "meio a meio" de uma barra (d = 1): para cada categoria
    presente, na ordem da legenda (ordem_cat), a sua borda esquerda ao longo
    da barra, como dois arrays (posicao, fracao da largura). A categoria ocupa
    da sua borda ate a direita da barra, e a seguinte e desenhada por cima, a
    partir da borda dela: o que fica a mostra de cada uma e exatamente a sua
    proporcao.

    Cada trecho de composicao constante entra pelo seu meio (xs[k] ate o
    inicio do seguinte, ou fim), e as pontas 0 e L com a composicao do
    primeiro e do ultimo trecho."""
    if not len(xs):
        return []
    cats = sorted({e for ch in chaves for e, _p in ch}, key=ordem_cat)
    idx = {c: i for i, c in enumerate(cats)}
    # por composicao: a borda esquerda de cada categoria (a soma das anteriores)
    acum = []
    for ch in chaves:
        tot = sum(p for _e, p in ch)
        v = [0.0] * len(cats)
        for e, p in ch:
            v[idx[e]] = p / tot
        a, soma = [], 0.0
        for x in v:
            a.append(soma)
            soma += x
        acum.append(a)
    presentes = range(len(cats))                      # cats ja so tem as que aparecem
    bordas = {i: (array.array("d"), array.array("d")) for i in presentes}

    def poe(y, a):
        for i in presentes:
            _poe_ponto(bordas[i][0], bordas[i][1], y, a[i])

    n = len(xs)
    poe(0.0, acum[ids[0]])
    for k in range(n):
        x1 = xs[k + 1] if k + 1 < n else fim
        y = (xs[k] + min(x1, L + 1)) / 2
        poe(min(max(y, 0.0), float(L)), acum[ids[k]])
    poe(float(L), acum[ids[n - 1]])
    return [(cats[i], bordas[i][0], bordas[i][1]) for i in presentes]


# ------------------------------------------------------- entrada do chromDraw --
def escreve_entrada(pasta: Path, barras: list, L: int, cores: dict) -> None:
    """dados.txt e cores.txt no formato de texto do chromDraw (o da vinheta):
    um cariotipo, um CHR por barra, um BLOCK por trecho de uma cor so. Uma
    barra de d = 1 vai sem BLOCK: o chromDraw desenha a barra (vazia, branca),
    e a divisao e pintada dentro dela no acabamento."""
    with (pasta / "cores.txt").open("w", encoding="ascii") as fh:
        fh.write("# cores da pintura do KaMcEs\n")
        fh.write("COLOR white 255 255 255\nCOLOR black 0 0 0\n")   # o chromDraw usa white nos vazios
        for nome, (r, g, b) in cores.values():
            fh.write(f"COLOR {nome} {r} {g} {b}\n")
    with (pasta / "dados.txt").open("w", encoding="ascii") as fh:
        fh.write("KARYOTYPE kamces k1 BEGIN\n")
        for i, b in enumerate(barras, 1):
            fh.write(f"CHR {b['nome']} t{i} 0 {L}\n")
        for i, b in enumerate(barras, 1):
            for j, (x0, x1, esp) in enumerate(b["blocos"], 1):
                if esp is None:                    # NA: fica vazio (o chromDraw poe branco)
                    continue
                # "" = bloco sem nome (o EMPTYSTRING do chromDraw)
                fh.write(f'BLOCK "" t{i}b{j} t{i} {x0} {x1} {cores[esp][0]}\n')
        fh.write("KARYOTYPE END\n")


def roda_r(modo: str, lista: Path) -> int:
    cmd = ["Rscript", "--vanilla", str(R_SCRIPT), modo, str(lista)]
    r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    for linha in r.stdout.splitlines():
        if linha.strip():
            print(f"  [R] {linha}", flush=True)
    return r.returncode


# ------------------------------------------------------------ o acabamento --
RECT = re.compile(r"<rect\b[^>]*/>")
NUM = r'="([-\d.eE+]+)"'


def _attr(tag: str, nome: str):
    m = re.search(rf'\s{nome}{NUM}', tag)
    return float(m.group(1)) if m else None


def passo_eixo(L: float) -> float:
    """O intervalo entre as marcas do eixo (pb): 1, 2 ou 5 vezes uma potencia
    de 10, para dar umas 5 a 10 marcas (10 Mb num cromossomo de 100 Mb)."""
    alvo = max(L, 1) / 10
    e = 10 ** math.floor(math.log10(alvo))
    for m in (1, 2, 5, 10):
        if m * e >= alvo:
            return m * e
    return 10 * e


def rotulo_mb(pb: float, passo: float) -> str:
    casas = max(0, -math.floor(math.log10(passo / 1e6) + 1e-9)) if passo < 1e6 else 0
    return virgula(pb / 1e6, casas) if casas else f"{pb / 1e6:.0f}"


def acaba_svg(svg_cd: Path, destino: Path, titulo: str, subtitulo: str, legenda: list,
              rodape: list, sob_barras: list, L: int = 0, misturas: list = None,
              cores_rgb: dict = None, centromeros: list = None, telomeros: list = None,
              rotulo_tel: str = "") -> float:
    """O SVG do chromDraw sem as linhas entre blocos, com titulo, legenda, o
    eixo y em Mb, o w de cada barra embaixo dela, nas barras de d = 1 a
    divisao pela proporcao das especies e, se houver, o colchete do
    centromero a direita e os triangulos do telomero a esquerda de cada
    barra. Devolve a largura (unidades do SVG)."""
    t = svg_cd.read_text(encoding="latin-1")
    vb = re.search(r'viewBox="([-\d.]+) ([-\d.]+) ([\d.]+) ([\d.]+)"', t)
    if vb is None:
        raise ValueError(f"{svg_cd}: SVG sem viewBox")
    x0v, y0v, W, H = map(float, vb.groups())
    ini = t.find("</desc>")
    ini = ini + len("</desc>") if ini >= 0 else t.index(">", t.index("<svg")) + 1
    corpo = t[ini:t.rindex("</svg>")]

    barras: dict = {}

    def sem_linha(m):
        tag = m.group(0)
        if _attr(tag, "width") != LARGURA_BARRA:
            return tag
        x, y, h = _attr(tag, "x"), _attr(tag, "y"), _attr(tag, "height")
        b = barras.setdefault(round(x, 2), [y, y + h])
        b[0], b[1] = min(b[0], y), max(b[1], y + h)
        cor = re.search(r'fill="([^"]+)"', tag)
        if cor:   # o contorno da cor do proprio bloco: sem linha e sem fresta entre blocos
            tag = re.sub(r'stroke="[^"]*"', f'stroke="{cor.group(1)}"', tag)
            tag = re.sub(r'stroke-width="[^"]*"', 'stroke-width="0.6"', tag)
        return tag

    corpo = RECT.sub(sem_linha, corpo)
    xs = sorted(barras)
    # d = 1: a divisao pela proporcao, dentro da barra que o chromDraw desenhou
    divisoes = []
    for x, mist in zip(xs, misturas or []):
        if not mist or L <= 0:
            continue
        y0, y1 = barras[x]
        def Y(pos, y0=y0, y1=y1):
            return y0 + pos / L * (y1 - y0)
        for cat, ys_b, fs_b in mist:
            r, g, b = cores_rgb[cat]
            pts = " ".join(f"{x + LARGURA_BARRA * f:.3f},{Y(pos):.3f}" for pos, f in zip(ys_b, fs_b))
            pts += f" {x + LARGURA_BARRA:.3f},{y1:.3f} {x + LARGURA_BARRA:.3f},{y0:.3f}"
            divisoes.append(f'<polygon points="{pts}" fill="rgb({r},{g},{b})" stroke="none"/>\n')
    # o eixo y: a posicao em Mb, ao lado da primeira barra
    eixo = []
    x_titulo = (min(xs) if xs else x0v) - 120
    if xs and L > 0:
        y0, y1 = barras[xs[0]]
        xe = xs[0] - 50
        passo = passo_eixo(L)
        marcas = []
        k = 0
        while k * passo <= L + 1e-6:
            marcas.append((y0 + k * passo / L * (y1 - y0), rotulo_mb(k * passo, passo)))
            k += 1
        eixo.append(f'<line x1="{xe:.2f}" y1="{y0:.2f}" x2="{xe:.2f}" y2="{y1:.2f}" '
                    f'stroke="#333" stroke-width="1.2"/>')
        for yy, txt in marcas:
            eixo.append(f'<line x1="{xe - 8:.2f}" y1="{yy:.2f}" x2="{xe:.2f}" y2="{yy:.2f}" '
                        f'stroke="#333" stroke-width="1.2"/>'
                        f'<text x="{xe - 13:.2f}" y="{yy + 6.5:.2f}" text-anchor="end" '
                        f'font-family="{FONTE}" font-size="19" fill="#333">{txt}</text>')
        # o titulo do eixo depois do rotulo mais comprido (~10,5 unidades por letra)
        x_titulo = xe - 13 - 10.5 * max(len(t) for _y, t in marcas) - 24
        ym = (y0 + y1) / 2
        eixo.append(f'<text x="{x_titulo:.2f}" y="{ym:.2f}" text-anchor="middle" '
                    f'font-family="{FONTE}" font-size="21" fill="#333" '
                    f'transform="rotate(-90 {x_titulo:.2f} {ym:.2f})">'
                    f'posi\u00e7\u00e3o (Mb)</text>')
    contornos = "".join(
        f'<rect x="{x:.2f}" y="{barras[x][0]:.2f}" width="{LARGURA_BARRA}" '
        f'height="{barras[x][1] - barras[x][0]:.2f}" fill="none" stroke="black" stroke-width="1.5"/>\n'
        for x in xs)
    # o centromero (CentIER): um colchete a direita de cada barra, do inicio ao
    # fim do intervalo, FORA dela - o contorno acaba em x + 60,75 e o colchete
    # comeca em x + 65 - para nao cobrir nada da pintura
    colchetes = []
    if centromeros and L > 0:
        for x in xs:
            y0, y1 = barras[x]
            xb = x + LARGURA_BARRA + 11
            for a, b in centromeros:
                ya, yb = y0 + a / L * (y1 - y0), y0 + b / L * (y1 - y0)
                colchetes.append(f'<path d="M {xb - 6:.2f} {ya:.2f} H {xb:.2f} V {yb:.2f} '
                                 f'H {xb - 6:.2f}" fill="none" stroke="{TINTA_CEN}" '
                                 f'stroke-width="3"/>\n')
    # o telomero (tidk): um triangulo preto a ESQUERDA de cada barra, apontando
    # para ela, no meio de cada janela acima do corte; a ponta do triangulo
    # fica em x - 5 e o contorno da barra comeca em x - 0,75: nao cobre nada
    triangulos = []
    if telomeros and L > 0:
        for x in xs:
            y0, y1 = barras[x]
            for p in telomeros:
                yy = y0 + p / L * (y1 - y0)
                triangulos.append(f'<polygon points="{x - 18:.2f},{yy - 7:.2f} {x - 18:.2f},'
                                  f'{yy + 7:.2f} {x - 5:.2f},{yy:.2f}" fill="{TINTA_CEN}"/>\n')
    # o w de cada barra, embaixo dela (abaixo da ponta preta, ~17 unidades)
    sob = []
    for x, linhas in zip(xs, sob_barras):
        y = barras[x][1] + 17 + 26
        for k, txt in enumerate(linhas):
            sob.append(f'<text x="{x + LARGURA_BARRA / 2:.2f}" y="{y + 24 * k:.2f}" '
                       f'text-anchor="middle" font-family="{FONTE}" font-size="19" '
                       f'fill="#333">{html.escape(txt)}</text>')
    abaixo = 17 + 26 + 24 * max((len(s) for s in sob_barras), default=0)

    ML, MR, MT = 60, 60, 140
    # legenda: quadrado + nome, em linha
    itens, larg_leg = [], 0.0
    for cor, nome in legenda:
        itens.append((cor, nome))
        larg_leg += 34 + 12.5 * len(nome) + 36
    # as marcas (centromero, telomero) numa segunda linha, embaixo das cores
    marcas_leg = []
    if colchetes:
        marcas_leg.append(("colchete", ROTULO_CEN))
    if triangulos:
        marcas_leg.append(("triangulo", rotulo_tel))
    larg_marcas = sum(34 + 12.5 * len(nome) + 36 for _s, nome in marcas_leg)
    larg_leg = max(larg_leg, larg_marcas)
    linha2 = 44 if marcas_leg else 0
    # o que importa centralizar sao as barras (o viewBox do chromDraw sobra a
    # direita: ele reserva o lugar de uma barra a mais); 60 de folga de cada
    # lado para os nomes em cima e o w embaixo
    esq = min(min(xs) - 60, x_titulo - 20) if xs else x0v   # o eixo y fica a esquerda
    dir_ = max(xs) + LARGURA_BARRA + 60 if xs else x0v + W
    Wt = max(dir_ - esq + ML + MR, larg_leg + ML + MR,
             20.0 * len(titulo) + ML + MR, 11.0 * len(subtitulo) + ML + MR, 900.0)
    # o rodape quebrado na largura da figura
    por_linha = max(40, int((Wt - ML - MR) / (0.5 * 19)))
    quebradas = []
    for p in rodape:
        palavras, atual = p.split(), ""
        for pal in palavras:
            if len(atual) + 1 + len(pal) > por_linha:
                quebradas.append(atual)
                atual = pal
            else:
                atual = f"{atual} {pal}".strip()
        if atual:
            quebradas.append(atual)
    y_leg = MT + H + abaixo + 40
    Ht = y_leg + 50 + linha2 + 26 * len(quebradas) + 30
    dx = ML + (Wt - ML - MR - (dir_ - esq)) / 2 - esq
    dy = MT - y0v
    partes = [
        '<?xml version="1.0" encoding="UTF-8" standalone="no"?>\n',
        f'<svg width="{Wt * 25.4 / 72:.1f}mm" height="{Ht * 25.4 / 72:.1f}mm" '
        f'viewBox="0 0 {Wt:.2f} {Ht:.2f}" xmlns="http://www.w3.org/2000/svg" version="1.1">\n',
        f'<desc>{html.escape(titulo)}: chromDraw (Janecka e Lysak) + acabamento do KaMcEs</desc>\n',
        f'<rect x="0" y="0" width="{Wt:.2f}" height="{Ht:.2f}" fill="white"/>\n',
        f'<text x="{Wt / 2:.2f}" y="52" text-anchor="middle" font-family="{FONTE}" '
        f'font-size="34" font-weight="bold" fill="#111">{html.escape(titulo)}</text>\n',
        f'<text x="{Wt / 2:.2f}" y="92" text-anchor="middle" font-family="{FONTE}" '
        f'font-size="22" fill="#444">{html.escape(subtitulo)}</text>\n',
        f'<g transform="translate({dx:.2f},{dy:.2f})">\n{corpo}\n{"".join(divisoes)}'
        f'{contornos}{"".join(colchetes)}{"".join(triangulos)}{"".join(sob)}\n'
        f'{"".join(eixo)}\n</g>\n',
    ]
    x = ML
    for cor, nome in itens:
        r, g, b = cor
        partes.append(f'<rect x="{x:.2f}" y="{y_leg:.2f}" width="26" height="26" '
                      f'fill="rgb({r},{g},{b})" stroke="black" stroke-width="1"/>'
                      f'<text x="{x + 34:.2f}" y="{y_leg + 20:.2f}" font-family="{FONTE}" '
                      f'font-size="22" font-style="{"italic" if nome.startswith("S. ") else "normal"}" '
                      f'fill="#111">{html.escape(nome)}</text>\n')
        x += 34 + 12.5 * len(nome) + 36
    # a segunda linha: cada marca em miniatura, no lugar do quadrado de cor
    x, y2 = ML, y_leg + linha2
    for simbolo, nome in marcas_leg:
        if simbolo == "colchete":
            partes.append(f'<path d="M {x + 8:.2f} {y2:.2f} H {x + 16:.2f} V {y2 + 26:.2f} '
                          f'H {x + 8:.2f}" fill="none" stroke="{TINTA_CEN}" stroke-width="3"/>')
        else:
            partes.append(f'<polygon points="{x + 6:.2f},{y2 + 6:.2f} {x + 6:.2f},{y2 + 20:.2f} '
                          f'{x + 19:.2f},{y2 + 13:.2f}" fill="{TINTA_CEN}"/>')
        partes.append(f'<text x="{x + 34:.2f}" y="{y2 + 20:.2f}" font-family="{FONTE}" '
                      f'font-size="22" font-style="normal" fill="#111">{html.escape(nome)}</text>\n')
        x += 34 + 12.5 * len(nome) + 36
    for k, linha in enumerate(quebradas):
        partes.append(f'<text x="{ML}" y="{y_leg + 70 + linha2 + 26 * k:.2f}" font-family="{FONTE}" '
                      f'font-size="19" fill="#555">{html.escape(linha)}</text>\n')
    partes.append("</svg>\n")
    tmp = destino.with_name(f".{destino.name}.{os.getpid()}.tmp")
    tmp.write_text("".join(partes), encoding="utf-8")
    os.replace(tmp, destino)
    return Wt


# ------------------------------------------------------------------ figuras --
def monta_figuras(pasta: Path, saida: Path, tmp: Path, centromeros: tuple = None,
                  telomeros: tuple = None) -> list:
    """Le os CSV, monta a entrada do chromDraw de cada figura; devolve as figuras.
    centromeros: (nome do arquivo, {registro: [(inicio, fim), ...]}) ou None;
    telomeros: (nome do arquivo, {registro: {...}} do le_telomeros, corte) ou None."""
    nome_chr = pasta.name
    subpastas = sorted(p for p in pasta.iterdir() if p.is_dir() and SUBPASTA.match(p.name))
    jw, jd = os.environ.get("KAMCES_W", "").strip(), os.environ.get("KAMCES_D", "").strip()
    if jw and jd:
        pedida = f"w{jw}_d{jd}"
        if pedida not in {p.name for p in subpastas}:
            raise SystemExit(f"ERROR [{nome_chr}] nao ha a janela do sliding {pedida} "
                             "(o rolling-mode dela ja rodou?)")
        subpastas = [p for p in subpastas if p.name == pedida]
    if not subpastas:
        raise SystemExit(f"ERROR [{nome_chr}] nenhuma subpasta w<W>_d<D> em {pasta} "
                         "(rode antes o ./kamces rolling-mode)")
    scaleds = set(os.environ.get("KAMCES_SCALEDS", "").replace(",", " ").split())
    if any(not s.isdigit() for s in scaleds):
        raise SystemExit(f"ERROR [{nome_chr}] KAMCES_SCALEDS aceita so numeros ({scaleds})")

    figuras, ruins = [], 0
    for sub in subpastas:
        W, D = (int(x) for x in SUBPASTA.match(sub.name).groups())
        trilhas = trilhas_da_janela(sub, scaleds)
        if not trilhas:
            log(nome_chr, f"{sub.name}: nenhum CSV do rolling-mode{' de scaled ' + ','.join(sorted(scaleds)) if scaleds else ''} - pulando")
            continue
        # O REGISTRO VAI NO NOME quando o FASTA tem mais de um - decidido pela
        # pasta inteira, para as figuras de d = 1 e as sem passo do mesmo
        # cromossomo terem nomes do mesmo jeito
        todos: dict = {}
        for t in trilhas:
            try:
                for r in registros_de(t["arq"]):
                    todos.setdefault(r, None)
            except (OSError, UnicodeDecodeError) as exc:
                log(nome_chr, f"{t['arq'].name}: nao deu para ler ({exc})", "ERROR")
        varios = len(todos) > 1
        grupos: dict = {}
        for t in trilhas:
            grupos.setdefault((t["k"], t["sc"], t["sem_passo"]), []).append(t)
        for (k, sc, sem_passo), grupo in sorted(grupos.items()):
            grupo.sort(key=lambda t: (t["pct"], t["wv"]))     # janelas antes de %, crescente
            paginas = [grupo[i:i + POR_FIGURA] for i in range(0, len(grupo), POR_FIGURA)]
            for pg, pagina in enumerate(paginas, 1):
                # um CSV com defeito tira so a barra dele; a tarefa termina com erro
                lidas, dados = [], []
                for t in pagina:
                    try:
                        dados.append(le_resumo(t["arq"], sem_passo, W))
                        lidas.append(t)
                    except (OSError, ValueError, IndexError, UnicodeDecodeError) as exc:
                        ruins += 1
                        log(nome_chr, f"RECUSADO: {t['arq'].name}: {exc}", "ERROR")
                pagina = lidas
                registros = list(dict.fromkeys(r for d in dados for r in d))
                for rec in registros:
                    fig = _figura(nome_chr, rec, varios, k, sc, sem_passo, W, D, sub.name,
                                  pagina, dados, pg if len(paginas) > 1 else None, saida,
                                  centromeros, telomeros)
                    if fig is None:
                        continue
                    fig["tmp"] = tmp / f"f{len(figuras) + 1}"
                    (fig["tmp"] / "out").mkdir(parents=True)
                    escreve_entrada(fig["tmp"], fig["barras"], fig["L"], fig["cores"])
                    figuras.append(fig)
    return figuras, ruins


# --------------------------------------------------- a vencedora, sem moda --
# ./kamces pintura --modo vencedora (pedido do Yuri, 14/12): os CSV do
# pre-rolling-mode, uma linha por janela do sliding, pintados SEM suavizar.
# Cada janela e um ponto no seu centro e pinta o proprio passo: do meio do
# caminho ate o centro da janela anterior ao meio do caminho ate o da seguinte
# (centro +- D/2). A primeira vai ate 0 e a ultima ate o fim da ultima janela,
# como nas outras pinturas. Sem moda e sem divisao pela proporcao: a cor e a
# vencedora da janela (empate = cinza, NA = branco). Vizinhas da mesma cor
# viram um bloco so.
# <cromossomo>_k<k>_sc<N>_w<W>_d<D>.csv (o nome do pre-rolling-mode)
PADRAO_PRE = re.compile(r"^(?P<base>.+)_k(?P<k>\d+)_sc(?P<sc>\d+)_w(?P<W>\d+)_d(?P<D>\d+)\.csv$")
COLS_PRE = ("record_id", "start", "end", "species")


def le_vencedoras(arq: Path, W: int) -> dict:
    """Um CSV do pre-rolling-mode, em fluxo: por registro, os blocos da barra
    (no formato do le_resumo sem passo) e o resumo para o log."""
    def centro(a):
        return a + (W - 1) / 2

    out: dict = {}
    with arq.open(encoding="utf-8", newline="") as fh:
        leitor = csv.reader(fh)
        cab = next(leitor, None)
        if cab is None or any(c not in cab for c in COLS_PRE):
            raise ValueError(f"as colunas nao sao as do pre-rolling-mode ({cab})")
        i_rec, i_ini, i_fim, i_esp = (cab.index(c) for c in COLS_PRE)
        rec = res = ant = None
        x_ini = 0

        def poe(x0, x1, esp):
            if x1 <= x0:
                return
            bl = res["blocos"]
            if bl and bl[-1][2] == esp and bl[-1][1] == x0:
                bl[-1] = (bl[-1][0], x1, esp)             # mesma cor: um bloco so
            else:
                bl.append((x0, x1, esp))

        def fecha():
            if res is not None:
                res["L"] = ant[1]
                poe(x_ini, ant[1], ant[2])                 # a ultima vai ate o fim

        for c in leitor:
            if not c:
                continue
            a, b = int(c[i_ini]), int(c[i_fim])
            esp = None if c[i_esp] in SEM_DADO else c[i_esp]
            if c[i_rec] != rec:
                fecha()
                if c[i_rec] in out:
                    raise ValueError(f"o registro {c[i_rec]} aparece em dois trechos do arquivo")
                rec, x_ini = c[i_rec], 0                   # a primeira vem do 0 (a ponta)
                res = out[rec] = {"blocos": [], "L": 0, "n": 0, "w": 1, "cont": {},
                                  "vao": array.array("d"), "vfs": array.array("d")}
            else:
                if a <= ant[0]:
                    raise ValueError(f"as janelas de {rec} nao estao em ordem de inicio")
                lim = int(math.floor((centro(ant[0]) + centro(a)) / 2 + 0.5))
                poe(x_ini, lim, ant[2])
                x_ini = max(x_ini, lim)
            ant = (a, b, esp)
            res["n"] += 1
            res["cont"][esp or "NA"] = res["cont"].get(esp or "NA", 0) + 1
            res["vao"].append(b - a + 1)
        fecha()
    return out


def monta_vencedora(pasta: Path, saida: Path, tmp: Path, centromeros: tuple = None,
                    telomeros: tuple = None) -> list:
    """Como o monta_figuras, para a pasta do cromossomo na arvore do
    pre-rolling-mode: uma figura por registro x k x scaled x janela do
    sliding, com uma barra."""
    nome_chr = pasta.name
    jw, jd = os.environ.get("KAMCES_W", "").strip(), os.environ.get("KAMCES_D", "").strip()
    scaleds = set(os.environ.get("KAMCES_SCALEDS", "").replace(",", " ").split())
    if any(not s.isdigit() for s in scaleds):
        raise SystemExit(f"ERROR [{nome_chr}] KAMCES_SCALEDS aceita so numeros ({scaleds})")
    arqs = []
    for arq in sorted(pasta.glob("*.csv")):
        m = PADRAO_PRE.match(arq.name)
        if arq.name.startswith(".") or m is None:
            continue
        if jw and jd and (m["W"], m["D"]) != (jw, jd):
            continue
        if scaleds and m["sc"] not in scaleds:
            continue
        arqs.append((arq, int(m["k"]), int(m["sc"]), int(m["W"]), int(m["D"])))
    if not arqs:
        raise SystemExit(f"ERROR [{nome_chr}] nenhum CSV do pre-rolling-mode em {pasta}"
                         + (f" da janela w{jw}_d{jd}" if jw and jd else "")
                         + (f" de scaled {','.join(sorted(scaleds))}" if scaleds else ""))
    figuras, ruins, lidos = [], 0, []
    for arq, k, sc, W, D in arqs:
        try:
            lidos.append((le_vencedoras(arq, W), k, sc, W, D))
        except (OSError, ValueError, IndexError, UnicodeDecodeError) as exc:
            ruins += 1
            log(nome_chr, f"RECUSADO: {arq.name}: {exc}", "ERROR")
    # o registro vai no nome quando o FASTA tem mais de um (decidido pela pasta)
    varios = len({r for d, *_ in lidos for r in d}) > 1
    for dados, k, sc, W, D in lidos:
        for rec in dados:
            fig = _figura(nome_chr, rec, varios, k, sc, True, W, D, f"w{W}_d{D}",
                          [{"wv": 1, "pct": False}], [dados], None, saida,
                          centromeros, telomeros, vencedora=True)
            if fig is None:
                continue
            fig["tmp"] = tmp / f"f{len(figuras) + 1}"
            (fig["tmp"] / "out").mkdir(parents=True)
            escreve_entrada(fig["tmp"], fig["barras"], fig["L"], fig["cores"])
            figuras.append(fig)
    return figuras, ruins


def _figura(nome_chr, rec, varios, k, sc, sem_passo, W, D, janela, pagina, dados, pg, saida,
            centromeros=None, telomeros=None, vencedora=False):
    partes = [d.get(rec) for d in dados]
    L = max((p["L"] for p in partes if p), default=0)
    if L <= 0:
        return None
    # o centromero do registro, pelo nome (o record_id e o nome no CentIER)
    cen = []
    if centromeros:
        arq_cen, por_registro = centromeros
        if rec in por_registro:
            cen = centromeros_da_barra(f"{nome_chr} {rec}", por_registro[rec], L)
        else:
            avisa(f"{nome_chr} {rec}", f"nenhuma linha de {rec} no {arq_cen}: "
                                       "figura sem centromero")
    # o telomero do registro (tidk), tambem pelo nome
    tel_info, tel_pos, tel_resumo = None, [], ""
    if telomeros:
        arq_tel, por_registro_tel, minimo = telomeros
        tel_info = por_registro_tel.get(rec)
        if tel_info is None:
            avisa(f"{nome_chr} {rec}", f"nenhuma linha de {rec} no {arq_tel}: "
                                       "figura sem telomero")
        else:
            tel_pos, tel_resumo = telomeros_da_barra(tel_info, L)
    barras, presentes, tem_na = [], set(), False
    for t, res in zip(pagina, partes):
        rot = "vencedora" if vencedora else f"w={t['wv']}{'%' if t['pct'] else ''}"
        if not res:
            log(f"{nome_chr} {rec}", f"k={k} sc={sc} {rot}: nenhuma janela maior neste "
                                     "registro (menos janelas que w) - barra de fora", "WARN")
            continue
        if sem_passo:
            blocos, trechos = res["blocos"], None
            presentes |= {e for _x0, _x1, e in blocos if e is not None}
            tem_na |= any(e is None for _x0, _x1, e in blocos)
            desenho = f"{len(blocos)} bloco(s) no desenho"
        else:
            # d = 1: a divisao pela proporcao, ja calculada na leitura
            blocos, trechos = [], res["mistura"]
            presentes |= {e for e in res["cats"] if e is not None}
            tem_na |= None in res["cats"]
            desenho = (f"{res['n_trechos']} trecho(s) de composicao, "
                       f"{sum(len(ys) for _c, ys, _f in trechos)} vertice(s) no desenho")
        w_usado = res["w"]
        cobre = statistics.median(res["vao"])
        if vencedora:
            sob = [f"janela de {tamanho(cobre)}", f"passo de {legivel_pb(D)}"]
        elif sem_passo:
            sob = [f"blocos de {milhar(w_usado)}", f"janelas ({tamanho(cobre)})"]
        elif t["pct"]:
            sob = [f"{milhar(w_usado)} janelas", tamanho(cobre)]
        else:
            sob = [tamanho(cobre)]
        barras.append({"nome": rot, "blocos": blocos, "trechos": trechos, "sob": sob})
        # o diagnostico de sempre: a composicao e a mediana dos votos da vencedora
        n, vfs = res["n"], res["vfs"]
        log(f"{nome_chr} {rec}",
            f"k={k} sc={sc} {rot}{' sem passo' if sem_passo else ''} | "
            + " | ".join(f"{e} {virgula(100 * c / n)}%" for e, c in sorted(res["cont"].items()))
            + ("" if vencedora else
               f" | proporcao da vencedora sp x of (mediana) {virgula(100 * statistics.median(vfs)) + '%' if vfs else '?'}")
            + f" | {desenho}")
    if not barras:
        log(f"{nome_chr} {rec}", f"k={k} sc={sc}: nenhuma barra - figura pulada", "WARN")
        return None
    especies = sorted((e for e in presentes if e != EMPATE), key=ordem_cat)
    categorias = especies + ([EMPATE] if EMPATE in presentes else [])
    cores = {}
    for i, e in enumerate(categorias, 1):
        rgb = COR_EMPATE if e == EMPATE else PALETA.get(raiz_especie(e), COR_OUTRA)
        cores[e] = (f"c{i}", rgb)
    legenda = [(cores[e][1], rotulo_categoria(e)) for e in categorias]
    if tem_na:
        legenda.append(((255, 255, 255), rotulo_categoria(None)))
    # d = 1: a divisao de cada barra ja vem na ordem da legenda (NA por ultimo)
    cores_rgb = {e: rgb for e, (_n, rgb) in cores.items()}
    cores_rgb[None] = (255, 255, 255)
    for b in barras:
        b["mistura"] = b["trechos"]
    ponto = " \u00b7 "     # fora das chaves: f-string com barra invertida so no Python 3.12+
    titulo = f"{nome_chr}{ponto + rec if varios else ''} \u2014 k = {k}{ponto}sc = {sc}"
    jan = f"janelas do sliding de {legivel_pb(W)} com passo de {legivel_pb(D)}"
    if vencedora:
        subtitulo = f"vencedora de cada janela, sem suavizar \u00b7 {jan}"
        regra = ("A barra \u00e9 o registro inteiro. Cada janela do sliding pinta o pr\u00f3prio passo "
                 "(do centro dela, meio passo para cada lado) com a esp\u00e9cie vencedora do "
                 "pre-rolling-mode: a de maior conten\u00e7\u00e3o naquela janela. Sem moda e sem "
                 "propor\u00e7\u00e3o: nada \u00e9 suavizado.")
    elif sem_passo:
        subtitulo = f"moda em blocos lado a lado, sem passo \u00b7 {jan}"
        regra = ("Cada barra \u00e9 o registro inteiro, com uma largura w da moda. A tabela \u00e9 cortada em "
                 "blocos de w janelas, sem sobreposi\u00e7\u00e3o, e cada bloco pinta o pr\u00f3prio trecho com a "
                 "esp\u00e9cie mais votada; o resto do fim vira bloco se tiver w/2 janelas ou mais, e entra "
                 "no \u00faltimo bloco se tiver menos.")
    else:
        subtitulo = (f"maior propor\u00e7\u00e3o entre S. spontaneum e S. officinarum, passo de uma "
                     f"janela \u00b7 {jan}")
        regra = ("Cada barra \u00e9 o registro inteiro, com uma largura w da moda. As janelas grandes "
                 "(w janelas, andando de uma em uma) se sobrep\u00f5em: cada ponto da barra \u00e9 dividido na "
                 "largura pela propor\u00e7\u00e3o das esp\u00e9cies entre as janelas grandes que passam por ele "
                 "(60% spontaneum e 40% officinarum = 60% da largura roxa e 40% verde), na ordem da legenda, "
                 "e a transi\u00e7\u00e3o aparece como uma diagonal. Empate e NA n\u00e3o entram na propor\u00e7\u00e3o: "
                 "cinza = s\u00f3 janelas empatadas no ponto; branco = sem dado.")
    rodape = [regra, ("Vencedora = maior conten\u00e7\u00e3o entre os cat\u00e1logos que disputaram a "
                      "janela; conten\u00e7\u00f5es iguais = empate (cinza); janela sem hash = branco. "
                      "Desenho: chromDraw (Janecka e Lysak).")] if vencedora else [
                     regra, "Cada janela grande vai para a maior propor\u00e7\u00e3o entre S. spontaneum e "
                     "S. officinarum (as colunas prop_ do rolling-mode: a fra\u00e7\u00e3o dos votos, "
                     "sem empate e NA); S. robustum e S. barberi n\u00e3o pintam. Propor\u00e7\u00f5es "
                     "iguais = empate (cinza); ningu\u00e9m votou = branco, ou cinza se havia janela "
                     "empatada. Desenho: chromDraw (Janecka e Lysak)."]
    disputa = os.environ.get("KAMCES_DISPUTA", "").split()
    if vencedora and disputa:
        rodape.insert(1, "S\u00f3 " + " e ".join(f"S. {e}" for e in disputa)
                      + " disputaram cada janela (pre-rolling-mode --so-of-sp); os outros "
                        "cat\u00e1logos ficaram de fora.")
    if cen:
        meia_risca = "\u2013"   # fora das chaves (barra invertida so no Python 3.12+)
        trechos_cen = ", ".join(mb_intervalo(a, b, meia_risca) for a, b in cen)
        rodape.append(f"Colchete \u00e0 direita de cada barra: o centr\u00f4mero segundo o CentIER, "
                      f"{trechos_cen} ({arq_cen}).")
        log(f"{nome_chr} {rec}", f"k={k} sc={sc}{' sem passo' if sem_passo else ''} | "
                                 f"centromero: {', '.join(mb_intervalo(a, b) for a, b in cen)}")
    rotulo_tel = ""
    if tel_info is not None:
        rep = tel_info["rep"].upper()
        motivo = f"de {rep}/{complemento_reverso(rep)}" if rep else "do motivo telom\u00e9rico"
        jan = legivel_pb(tel_info["janela"])
        if tel_pos:
            rodape.append(f"Tri\u00e2ngulo \u00e0 esquerda de cada barra: janela do tidk com {minimo} ou "
                          f"mais repeti\u00e7\u00f5es {motivo} (as duas fitas somadas; janelas de {jan}; "
                          f"{arq_tel}): nas pontas, o tel\u00f4mero; no meio, repeti\u00e7\u00e3o "
                          f"telom\u00e9rica interna.")
            rotulo_tel = f"repeti\u00e7\u00e3o telom\u00e9rica (tidk, \u2265 {minimo} por janela de {jan})"
        else:
            rodape.append(f"tidk: nenhuma janela de {jan} com {minimo} ou mais repeti\u00e7\u00f5es "
                          f"{motivo} neste registro ({arq_tel}).")
        log(f"{nome_chr} {rec}", f"k={k} sc={sc}{' sem passo' if sem_passo else ''} | "
                                 f"telomero (tidk, >= {minimo}): {tel_resumo}")
    if vencedora:
        nome = f"{nome_chr}{'_' + rec if varios else ''}_k{k}_sc{sc}_{janela}_pintura_vencedora"
    else:
        nome = (f"{nome_chr}{'_' + rec if varios else ''}_k{k}_sc{sc}_{janela}_pintura_moda"
                f"{'_sem_passo' if sem_passo else ''}{'_' + str(pg) if pg else ''}")
    return {"nome": nome, "destino": saida / f"{nome}.svg", "L": L, "barras": barras,
            "cores": cores, "cores_rgb": cores_rgb, "titulo": titulo, "subtitulo": subtitulo,
            "legenda": legenda, "rodape": rodape, "centromeros": cen,
            "telomeros": tel_pos, "rotulo_tel": rotulo_tel}


def _alguns(nomes: list, n: int = 6) -> str:
    return ", ".join(nomes[:n]) + (", ..." if len(nomes) > n else "")


def le_lista(lista: str) -> list:
    """Os cromossomos do manifesto da pintura, sem repetir: (nome da pasta,
    FASTA). A 1a coluna e a pasta do cromossomo; a 3a, quando ha, o FASTA dele
    (o ./kamces poe; vazia num nome sem FASTA, como um nome antigo)."""
    vistos: dict = {}
    with open(lista, encoding="utf-8") as fh:
        for linha in fh:
            c = linha.rstrip("\r\n").split("\t")
            pasta = c[0].strip()
            if pasta:
                vistos.setdefault(Path(pasta).name, c[2].strip() if len(c) > 2 else "")
    return list(vistos.items())


def conferir(cen_padrao: str, tel_padrao: str, minimo: int, lista: str) -> int:
    """O pre-voo do ./kamces: le os arquivos sem desenhar nada e diz o que
    achou. Com {cromossomo} ou {pasta_fasta} no caminho, um arquivo por
    cromossomo da lista (o manifesto da pintura). Sai 0 se achou arquivo, 3 se
    nao achou nenhum, 1 se algum tem defeito (ou um * casa varios)."""
    rc = 0
    for tipo, padrao in (("centromero", cen_padrao), ("telomero", tel_padrao)):
        if not padrao:
            continue
        sem_fasta = []
        if por_cromossomo(padrao):
            if not lista:
                log(tipo, "com " + MARCADOR + " ou " + MARCADOR_PASTA + " no caminho, "
                    "o --conferir precisa da --lista", "ERROR")
                return 1
            caminhos = []
            for nome, fasta in le_lista(lista):
                try:
                    caminhos.append((nome, caminho_de(padrao, nome, fasta)))
                except LookupError:
                    sem_fasta.append(nome)
        else:
            caminhos = [(padrao, padrao)]
        achados, faltam, itens, regs = 0, [], 0, {}
        for nome, caminho in caminhos:
            try:
                arq = arquivo_de(caminho)
                if arq is None:
                    faltam.append(nome)
                    continue
                if tipo == "centromero":
                    d = le_centromeros(arq)
                    itens += sum(len(v) for v in d.values())
                else:
                    d = le_telomeros(arq, minimo)
                    itens += sum(len(v["marcas"]) for v in d.values())
            except (OSError, ValueError, UnicodeDecodeError) as exc:
                log(tipo, f"{caminho}: {exc}", "ERROR")
                return 1
            achados += 1
            regs.update(dict.fromkeys(d))
        coisa = ("intervalo(s)" if tipo == "centromero"
                 else f"janela(s) com {minimo} ou mais repeticoes")
        if por_cromossomo(padrao):
            total = len(caminhos) + len(sem_fasta)
            print(f"{tipo}: {achados} de {total} cromossomo(s) com arquivo; {itens} {coisa} "
                  f"em {len(regs)} registro(s)"
                  + (f"; sem arquivo: {_alguns(faltam, 8)}" if faltam else "")
                  + (f"; sem FASTA nas pastas do config (nome antigo?): {_alguns(sem_fasta, 8)}"
                     if sem_fasta else ""))
        else:
            print(f"{tipo}: {itens} {coisa} em {len(regs)} registro(s): {_alguns(list(regs))}")
        if not achados:
            rc = 3
    return rc


def carrega(tipo: str, padrao: str, nome_chr: str, fasta: str, ler):
    """O arquivo do CentIER ou do tidk deste cromossomo: (nome do arquivo,
    conteudo), ou None se nao ha (com aviso, quando o caminho e por
    cromossomo). Levanta ValueError/OSError se o arquivo tem defeito, se um *
    casa varios ou se o arquivo unico nao existe."""
    if not padrao:
        return None
    programa = "CentIER" if tipo == "centromero" else "tidk"
    try:
        caminho = caminho_de(padrao, nome_chr, fasta)
    except LookupError:
        avisa(nome_chr, f"o caminho do {programa} usa {MARCADOR_PASTA}, e este cromossomo nao "
                        f"tem FASTA nas pastas do config (nome antigo?): figuras sem {tipo}")
        return None
    arq = arquivo_de(caminho)
    if arq is None:
        if por_cromossomo(padrao):
            avisa(nome_chr, f"sem arquivo do {programa} para este cromossomo ({caminho}): "
                            f"figuras sem {tipo}")
            return None
        raise OSError(f"{caminho}: nao existe")
    return Path(arq).name, ler(arq)


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description="A pintura da moda movel no chromDraw (SVG).")
    p.add_argument("pasta", nargs="?", help="a pasta do cromossomo na arvore do rolling-mode")
    p.add_argument("saida", nargs="?", help="pasta das figuras (padrao: a pasta acima)")
    p.add_argument("--centromeros", default=os.environ.get("KAMCES_CENTROMEROS", ""),
                   help="o <genoma>_centromere_range.txt do CentIER: um colchete a direita de "
                        "cada barra; {cromossomo} e {pasta_fasta} no caminho = um arquivo por "
                        "cromossomo; * casa o nome que o CentIER deu "
                        "(padrao: KAMCES_CENTROMEROS; vazio = sem marca)")
    p.add_argument("--telomeros", default=os.environ.get("KAMCES_TELOMEROS", ""),
                   help="o TSV do tidk search: um triangulo a esquerda de cada barra em cada "
                        "janela acima do corte; {cromossomo}, {pasta_fasta} e * como no "
                        "--centromeros (padrao: KAMCES_TELOMEROS; vazio = sem marca)")
    p.add_argument("--fasta", default="",
                   help="o FASTA deste cromossomo (a 3a coluna do manifesto): dele saem o "
                        "{cromossomo} (o nome, sem a extensao) e o {pasta_fasta}")
    p.add_argument("--telomeros-min", type=int, default=None,
                   help="o corte do tidk: repeticoes por janela, as duas fitas somadas "
                        "(padrao: KAMCES_TELOMEROS_MIN, ou 100)")
    p.add_argument("--vencedora", action="store_true",
                   help="a pasta e a do cromossomo na arvore do pre-rolling-mode: cada janela "
                        "pinta o proprio passo com a vencedora, sem moda (./kamces pintura "
                        "--modo vencedora)")
    p.add_argument("--conferir", action="store_true",
                   help="so le os arquivos e diz o que achou (o pre-voo do ./kamces)")
    p.add_argument("--lista", help="no --conferir com {cromossomo}/{pasta_fasta}: o manifesto "
                                   "da pintura (pasta do cromossomo, saida, FASTA)")
    args = p.parse_args(argv)
    minimo = args.telomeros_min
    if minimo is None:
        txt = os.environ.get("KAMCES_TELOMEROS_MIN", "").strip() or "100"
        if not txt.isdigit():
            log("telomero", f"KAMCES_TELOMEROS_MIN tem que ser um inteiro (recebi {txt!r})", "ERROR")
            return 1
        minimo = int(txt)
    if minimo < 1:
        log("telomero", f"o corte do tidk tem que ser 1 ou mais (recebi {minimo})", "ERROR")
        return 1
    if args.conferir:
        if not (args.centromeros or args.telomeros):
            log("conferir", "o --conferir precisa do --centromeros ou do --telomeros", "ERROR")
            return 1
        return conferir(args.centromeros, args.telomeros, minimo, args.lista)
    if not args.pasta:
        p.error("falta a pasta do cromossomo")
    pasta = Path(args.pasta)
    try:
        cen = carrega("centromero", args.centromeros, pasta.name, args.fasta, le_centromeros)
        tel = carrega("telomero", args.telomeros, pasta.name, args.fasta,
                      lambda a: le_telomeros(a, minimo))
    except (OSError, ValueError, UnicodeDecodeError) as exc:
        log(pasta.name, f"centromero/telomero: {exc}", "ERROR")
        return 1
    if tel is not None:
        tel = (tel[0], tel[1], minimo)
    saida = Path(args.saida) if args.saida else pasta.parent
    saida.mkdir(parents=True, exist_ok=True)
    tmp = Path(tempfile.mkdtemp(prefix=".chromdraw.", dir=saida))
    manter = False
    try:
        monta = monta_vencedora if args.vencedora else monta_figuras
        figuras, ruins = monta(pasta, saida, tmp, cen, tel)
        if not figuras:
            log(pasta.name, f"nenhuma figura saiu de {pasta}", "ERROR")
            return 1
        lista = tmp / "desenha.tsv"
        lista.write_text("".join(f"{f['tmp'] / 'dados.txt'}\t{f['tmp'] / 'cores.txt'}\t{f['tmp'] / 'out'}\n"
                                 for f in figuras), encoding="utf-8")
        rc = roda_r("desenha", lista)
        feitas, falhas, png = 0, 0, []
        for f in figuras:
            svg_cd = f["tmp"] / "out" / "k1linear.svg"
            if not svg_cd.is_file():
                falhas += 1
                log(pasta.name, f"{f['nome']}: o chromDraw nao gravou o SVG (veja as linhas [R] acima)", "ERROR")
                continue
            largura = acaba_svg(svg_cd, f["destino"], f["titulo"], f["subtitulo"], f["legenda"],
                                f["rodape"], [b["sob"] for b in f["barras"]], f["L"],
                                [b["mistura"] for b in f["barras"]], f["cores_rgb"],
                                f["centromeros"], f["telomeros"], f["rotulo_tel"])
            png.append((f["destino"], f["destino"].with_suffix(".png"), int(round(2 * largura))))
            log(pasta.name, f"{f['destino']}")
            feitas += 1
        if png:
            lista_png = tmp / "png.tsv"
            lista_png.write_text("".join(f"{s}\t{p}\t{w}\n" for s, p, w in png), encoding="utf-8")
            roda_r("png", lista_png)
        if falhas or rc != 0:
            manter = True
            log(pasta.name, f"{falhas} de {len(figuras)} figura(s) falharam; a entrada do chromDraw "
                            f"ficou em {tmp}", "ERROR")
            return 1
        if ruins:
            log(pasta.name, f"{feitas} figura(s) feitas, mas {ruins} CSV recusado(s) (veja acima)", "ERROR")
            return 1
        log("fim", f"{feitas} figura(s) em {saida}")
        return 0
    finally:
        if not manter:
            shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())
