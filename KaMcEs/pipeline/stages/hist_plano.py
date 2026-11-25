#!/usr/bin/env python3
"""
hist_plano.py - decide O QUE vai em cada figura do espectro de k-mers; o
hist_kmers.R so desenha.

POR QUE UM PASSO SO PARA ISTO. Quase tudo que o ./kamces hist oferece - o que
vira figura e o que vira curva, cor, traco, limites dos eixos, normalizacao,
nome do arquivo - e DECISAO, nao desenho. Decisao em Python roda e e testada
em qualquer maquina; o R, que so existe no cluster, fica com o minimo: ler
quatro tabelas e chamar o ggplot.

ENTRADA: a tabela do hist_kmers.py
    catalogo especie tipo filtrado k scaled abundancia n_kmers

SAIDA, numa pasta (--saida-dir):
    figuras.tsv  uma linha por .png: titulo, eixos, escala, limites, legendas
    curvas.tsv   uma linha por curva de cada figura: cor, traco, rotulo
    pontos.tsv   os pontos prontos (y escolhido, normalizado, cortado, so ate x_max)
    cortes.tsv   as linhas verticais do --corte (o FILTRO_CK; sem ele, o FILTRO_MIN)
    marcas.tsv   os picos marcados em cada curva (picos_da_curva)
e, ao lado das figuras, {base}_picos.tsv: a posicao dos picos de cada curva.

AS TRES DIMENSOES. Toda curva e uma combinacao de
    especie  barberi, officinarum, robustum, spontaneum
    nivel    completo, uniformizado, metade, quarto (a profundidade) e
             normalizado (a normalizacao digital, pedida a parte)
    filtro   normal (sem filtro), filtrado, exclusivos (o filtrado menos o que
             as outras especies tem no mesmo nivel: ./kamces exclusivos; o hist
             le os do uniformizado e os do normalizado) ou repetitivo (so os k-mers de
             abundancia > FILTRO_TE: ./kamces filter-TE)
O --compara diz quais viram CURVA no mesmo painel - a primeira na COR, a
segunda no TRACO; a que sobra vira FIGURAS separadas. k x scaled e sempre a
grade de paineis.

    --compara especie+filtro   (padrao) uma figura por nivel
    --compara nivel+filtro     uma figura por especie: o efeito da profundidade
    --compara filtro           uma figura por especie e nivel: antes x depois

OS REPETITIVOS NUNCA DIVIDEM FIGURA com os outros filtros: eles vao da
abundancia 101 a 10^5 ou mais, e num x linear a cauda seria um risco no chao.
Figura propria, com o x em LOG, da menor abundancia a maior, e a curva em
FAIXAS de largura constante em log x (faixas_log) - um ponto por abundancia,
la na cauda, e so ruido. Sem picos marcados (eles procuram o pico de erro,
que os repetitivos nao tem) e sem a linha do --corte (o corte deles e a
borda esquerda).

O FILTRO NO TRACO, COM ORDEM: o catalogo filtrado e o normal MENOS as
abundancias abaixo do corte - dali para a direita as duas curvas sao a mesma,
ponto a ponto. O normal vai TRACEJADO e POR BAIXO; o filtrado, continuo, por
cima, cobre o tracejado onde as duas coincidem. O que sobra tracejado e
exatamente o que o filtro tirou. (Ao contrario - tracejado por cima de
continuo da mesma cor - o tracejado some. Transparencia tambem foi tentada:
um tom claro a 35% cai para 1,3-1,5:1 contra o branco, o mesmo defeito que
apagava a area.)

--so-validar confere e normaliza as opcoes sem ler tabela nenhuma: e o que o
./kamces chama ANTES de submeter, para um erro de digitacao nao custar uma
ida a fila. Imprime CHAVE=valor, uma por linha.
"""
from __future__ import annotations

import argparse
import bisect
import math
import re
import sys
import unicodedata
from array import array
from pathlib import Path

DIMS = ("especie", "nivel", "filtro")
NIVEIS = ("completo", "uniformizado", "metade", "quarto", "normalizado")
# Os quatro de PROFUNDIDADE, que tem ordem e um degrade de cor; o normalizado
# (normalizacao digital) e outra estrategia, so entra quando pedido, e tem cor
# propria (COR_NORMALIZADO).
NIVEIS_PROFUNDIDADE = NIVEIS[:4]
NIVEL_DO_TIPO = {"normal": "completo", "uniformizado": "uniformizado",
                 "metade": "metade", "quarto": "quarto", "normalizado": "normalizado"}
TIPO_DO_NIVEL = {v: k for k, v in NIVEL_DO_TIPO.items()}
FILTROS = ("normal", "filtrado", "exclusivos", "repetitivo")
# Os niveis em que o hist le os exclusivos (o hist_kmers.py diz o mesmo).
NIVEIS_EXCLUSIVOS = ("uniformizado", "normalizado")
# o codigo da coluna `filtrado` da tabela do hist_kmers.py
FILTRO_DO_COD = {"0": "normal", "1": "filtrado", "2": "exclusivos", "3": "repetitivo"}
SUFIXO_FILTRO = {"normal": "", "filtrado": "_filtrado", "exclusivos": "_exclusivos",
                 "repetitivo": "_repetitivo"}
ORDEM_ESPECIES = ("barberi", "officinarum", "robustum", "spontaneum")
ERRO_ATE_PADRAO = 10.0
PISO_EIXO = 25.0            # piso do x_max e do y_max, como no KAT
FATOR_PICO = 1.5            # x_max = 1,5x o pico de cobertura mais a direita
FATOR_CORTE = 5.0           # normal x filtrado: x_max = 5x o maior corte
QUEBRA = "\\n"              # quebra de linha dentro da TSV (o R troca por uma de verdade)
# os picos marcados (ver picos_da_curva)
BALDES_POR_DECADA = 60      # a curva e lida em baldes de largura constante em log x
PROEMINENCIA = math.log(1.03)   # um maximo precisa subir e depois descer 3%
PENHASCO = -3.0             # d ln y / d ln x: a queda depois do pico da profundidade
# os repetitivos, no x em log: a curva desenhada em faixas (faixas_log)
FAIXAS_POR_DECADA = 40

# --------------------------------------------------------------- paletas --
# Todas conferidas com o validate_palette.js (skill de visualizacao), contra
# o fundo BRANCO das figuras:
#   especies  categoricas, TODOS os pares (as curvas se cruzam): distancia de
#             cor sob protanopia/deuteranopia (Machado 2009) e em visao normal
#   rampas    ordinais (--ordinal): luminosidade monotona, degraus >= 0,06, e
#             o tom MAIS CLARO com contraste >= 3:1 com o branco - o defeito
#             da rampa antiga (preto -> cor -> branco) era o quarto e a metade
#             chegarem a 1,4-2,4:1 e sumirem, ainda mais debaixo da area.
ESPECIES = {
    # as cores do TCC, como sempre foram
    "degrade": {"barberi": "#BE4743", "officinarum": "#6BCA70",
                "robustum": "#0059A0", "spontaneum": "#C66BBF"},
    # as mesmas familias, com a luminosidade alternada (dois escuros, dois
    # claros): todos os pares >= 17,7 sob daltonismo, todas >= 3:1
    "contraste": {"barberi": "#8C3628", "officinarum": "#5DA260",
                  "robustum": "#255496", "spontaneum": "#C872E2"},
    # Okabe & Ito (2008) / Wong (2011), sem as tres claras demais para linha
    "okabe-ito": {"barberi": "#D55E00", "officinarum": "#009E73",
                  "robustum": "#0072B2", "spontaneum": "#CC79A7"},
}
# Um degrade por especie, do completo (escuro) ao quarto (o mais claro que
# ainda passa 3:1), girando 6 graus de matiz por degrau: sombra mais fria,
# luz mais quente, como na pintura - mais separacao sem deixar de ser a cor
# da especie (giro total 18 graus; o limite de "um matiz so" e 40).
RAMPAS = {
    "degrade": {
        "barberi":     ("#600019", "#921A25", "#BB463B", "#E56E52"),
        "officinarum": ("#003B1D", "#005E22", "#2A8122", "#5FA238"),
        "robustum":    ("#002A70", "#024D96", "#1A72B9", "#3399DC"),
        "spontaneum":  ("#4F005C", "#7A277C", "#A64A9A", "#D46EB7"),
    },
    "contraste": {
        "barberi":     ("#5F0411", "#852F27", "#AC543F", "#D37A5A"),
        "officinarum": ("#003B1D", "#065E24", "#407E3A", "#6C9F53"),
        "robustum":    ("#14296C", "#254C8F", "#3970B2", "#5096D6"),
        "spontaneum":  ("#47006A", "#742292", "#A147B2", "#D06BD1"),
    },
    "okabe-ito": {
        "barberi":     ("#581700", "#843300", "#B15300", "#DE7600"),
        "officinarum": ("#003A2E", "#005C45", "#008058", "#39A46B"),
        "robustum":    ("#00305F", "#005187", "#0075AF", "#1D9BD4"),
        "spontaneum":  ("#520E45", "#7A3160", "#A3537C", "#CE7699"),
    },
}
# A FAMILIA VIRIDIS (os oito mapas do viridisLite), para os niveis. De cada
# mapa, os 4 pontos que mais separam as curvas: escolhidos por busca, entre
# todos os pontos do mapa, maximizando a MENOR distancia de cor entre os seis
# pares (as curvas se cruzam), em visao normal e sob protanopia/deuteranopia
# (Machado 2009, OKLab), com as regras:
#   - todos a >= 3:1 contra o branco (o amarelo do fim dos mapas some numa
#     linha fina: fica de fora);
#   - o mais escuro com luminosidade >= 0,18 (preto e indigo quase preto, em
#     linha fina, ficam iguais a olho, mesmo com distancia alta no papel);
#   - luminosidade subindo do completo ao quarto, em degraus >= 0,08 - a
#     ordem aparece ate em cinza. Menos no turbo, ordenado pelo MATIZ (do azul
#     ao vermelho), que por isso e o mais contrastante.
# Pior par (normal / daltonismo): turbo 25,6/23,7; inferno 19,7/14,4;
# magma 18,9/13,8; rocket 17,9/12,8; mako 16,8/15,6; viridis 15,0/12,4;
# cividis 14,3/13,6; plasma 13,6/9,8. (O degrade fica em ~11.)
VIRIDIS = ("#440154", "#424086", "#2B758E", "#21A685")      # t 0; 0,19; 0,39; 0,59
INFERNO = ("#140B34", "#62146E", "#B3325A", "#F06F20")      # t 0,09; 0,28; 0,48; 0,68
MAGMA = ("#120D31", "#51127C", "#B2357B", "#F4675C")        # t 0,09; 0,25; 0,49; 0,68
PLASMA = ("#0D0887", "#9E199D", "#C9447A", "#E87059")       # t 0; 0,34; 0,49; 0,64
CIVIDIS = ("#00224E", "#38476C", "#6B6D72", "#9C9576")      # t 0; 0,21; 0,42; 0,63
ROCKET = ("#130D25", "#581E4F", "#C21753", "#F26B49")       # t 0,05; 0,23; 0,48; 0,69
MAKO = ("#1B0F1A", "#3C3060", "#37669E", "#35A0AB")         # t 0,06; 0,23; 0,43; 0,63
TURBO = ("#3F3E9C", "#4294FF", "#F56918", "#920B01")        # t 0,06; 0,19; 0,78; 0,97
CINZA = ("#1F1F1F", "#474747", "#6B6B6B", "#8F8F8F")
# O exclusivo, numa figura de varias especies com o filtro na cor, e o unico
# com matiz: conferido (validate_palette.js, --pairs all) contra os dois
# cinzas - pior par 14,4 sob deuteranopia e 19,9 em visao normal, 3:1 contra o
# branco. Os cinzas reprovam faixa de luminosidade e croma por desenho: sao
# neutros de proposito, e o exclusivo e o destaque.
NEUTRO_FILTRO = {"normal": "#8F8F8F", "filtrado": "#262626", "exclusivos": "#C2410C",
                 # o repetitivo nunca divide figura com os outros: um tom so
                 "repetitivo": "#262626"}
# Numa figura de UMA especie com o filtro na cor, o normal e o filtrado sao dois
# tons do degrade da especie; o exclusivo e quase preto. Conferido contra o par
# (tom claro, tom escuro) de TODAS as rampas e da familia viridis: pior par 11,2
# sob daltonismo e 20,1 em visao normal. Um terceiro tom da propria rampa ficava
# em 11,3 em visao normal - abaixo do piso de 15.
EXCLUSIVO_ESCURO = "#1F1F1F"
# O normalizado, com o nivel na cor: PRETO. Conferido contra os quatro tons de
# TODAS as rampas (degrade, contraste e okabe-ito de cada especie) e da familia
# viridis: pior par 18,8 em visao normal e 18,3 sob daltonismo, 21:1 contra o
# branco. O quase preto do exclusivo ficava a 1,3 do tom mais escuro do barberi.
COR_NORMALIZADO = "#000000"
PALETAS = {
    # especies: de onde vem a cor de cada especie; rampas: o degrade dos
    # niveis numa figura de UMA especie; niveis: os niveis quando a figura
    # tem varias especies (ou a paleta nao tem degrade por especie)
    "degrade":   {"especies": "degrade",   "rampas": "degrade",   "niveis": VIRIDIS},
    "contraste": {"especies": "contraste", "rampas": "contraste", "niveis": VIRIDIS},
    "okabe-ito": {"especies": "okabe-ito", "rampas": "okabe-ito", "niveis": VIRIDIS},
    # A familia viridis e ORDENADA: so faz sentido nos niveis. Especie nao
    # tem ordem, e pintar especie com rampa e erro classico - nela as
    # especies ficam com as cores do TCC.
    "viridis":   {"especies": "degrade",   "rampas": None,        "niveis": VIRIDIS},
    "inferno":   {"especies": "degrade",   "rampas": None,        "niveis": INFERNO},
    "magma":     {"especies": "degrade",   "rampas": None,        "niveis": MAGMA},
    "plasma":    {"especies": "degrade",   "rampas": None,        "niveis": PLASMA},
    "cividis":   {"especies": "degrade",   "rampas": None,        "niveis": CIVIDIS},
    "rocket":    {"especies": "degrade",   "rampas": None,        "niveis": ROCKET},
    "mako":      {"especies": "degrade",   "rampas": None,        "niveis": MAKO},
    "turbo":     {"especies": "degrade",   "rampas": None,        "niveis": TURBO},
}
PALETAS_VALIDAS = ("degrade, contraste, okabe-ito ou a familia viridis: viridis, magma, "
                   "inferno, plasma, cividis, rocket, mako, turbo")
LINHAS = ("solid", "longdash", "dashed", "dotdash", "dotted", "twodash")
# O exclusivo e um subconjunto do filtrado (a curva dele fica sempre por baixo):
# traco-ponto, que nao se confunde com o tracejado do normal nem com o
# pontilhado das linhas de corte.
TRACO_FILTRO = {"normal": "dashed", "filtrado": "solid", "exclusivos": "dotdash",
                "repetitivo": "solid"}
# O normalizado, com o nivel no traco: twodash, o unico que os quatro niveis de
# profundidade (solid, longdash, dashed, dotdash) nao usam - pela posicao ele
# cairia no pontilhado, que e o das linhas de corte.
TRACO_NORMALIZADO = "twodash"

ROTULO_DIM = {"especie": "espécie", "nivel": "nível de profundidade",
              "filtro": "catálogo"}
ROTULO_FILTRO = {"normal": "sem filtro", "filtrado": "filtrado", "exclusivos": "exclusivos",
                 "repetitivo": "repetitivos"}

# ------------------------------------------------------------- apelidos --
ALIAS_NIVEL = {
    "completo": "completo", "completos": "completo", "normal": "completo",
    "uniformizado": "uniformizado", "uniformizados": "uniformizado",
    "padrao": "uniformizado", "uniforme": "uniformizado",
    "metade": "metade", "quarto": "quarto",
    "normalizado": "normalizado", "normalizados": "normalizado",
    "normalized": "normalizado", "diginorm": "normalizado",
}
ALIAS_CATALOGOS = {
    "normal": "normal", "normais": "normal", "semfiltro": "normal",
    "naofiltrado": "normal", "naofiltrados": "normal",
    "filtrado": "filtrado", "filtrados": "filtrado",
    "exclusivos": "exclusivos", "exclusivo": "exclusivos", "excl": "exclusivos",
    "repetitivo": "repetitivo", "repetitivos": "repetitivo", "te": "repetitivo",
    "filtradorepetitivo": "repetitivo", "filtradorepetitivos": "repetitivo",
    "ambos": "ambos", "todos": "ambos", "osdois": "ambos", "all": "ambos",
}
ALIAS_DIM = {
    "especie": "especie", "especies": "especie", "sp": "especie",
    "nivel": "nivel", "niveis": "nivel", "profundidade": "nivel",
    "filtro": "filtro", "filtros": "filtro", "filtrado": "filtro",
}
ALIAS_GRID = {
    "tipo": "especie+filtro", "tipos": "especie+filtro",
    "nivel": "especie+filtro", "niveis": "especie+filtro",
    "especie": "nivel+filtro", "especies": "nivel+filtro",
}
ALIAS_TIPO = {"linhas": "linhas", "linha": "linhas", "lines": "linhas",
              "area": "area", "areas": "area"}
ALIAS_PALETA = {
    "degrade": "degrade", "padrao": "degrade", "tcc": "degrade",
    "contraste": "contraste",
    "okabeito": "okabe-ito", "okabe": "okabe-ito", "oi": "okabe-ito",
    "wong": "okabe-ito",
    "viridis": "viridis", "inferno": "inferno", "magma": "magma", "plasma": "plasma",
    "cividis": "cividis", "rocket": "rocket", "mako": "mako", "turbo": "turbo",
}
ALIAS_ESCALAY = {"log": "log", "log10": "log", "logaritmica": "log",
                 "linear": "linear", "lin": "linear",
                 "ambos": "ambos", "ambas": "ambos", "osdois": "ambos",
                 "todos": "ambos"}
ALIAS_UNIDADEY = {
    "abundanciaxdistintos": "abundanciaxdistintos",
    "abundanciadistintos": "abundanciaxdistintos",
    "produto": "abundanciaxdistintos", "ocorrencias": "abundanciaxdistintos",
    "abundancia": "abundancia", "distintos": "abundancia",
    "kmers": "abundancia", "kmersdistintos": "abundancia",
}
ALIAS_SIMNAO = {"sim": "sim", "s": "sim", "yes": "sim", "on": "sim", "1": "sim",
                "nao": "nao", "n": "nao", "no": "nao", "off": "nao", "0": "nao"}
ALIAS_NORMALIZA = {"nenhum": "nenhum", "nenhuma": "nenhum", "nao": "nenhum",
                   "none": "nenhum", "soma": "soma", "total": "soma",
                   "pico": "pico", "altura": "pico"}


class PipelineError(RuntimeError):
    pass


def log(etapa, msg):
    print(f"INFO [{etapa}] {msg}", file=sys.stderr, flush=True)


# ---------------------------------------------------------------- opcoes --
def limpa(s) -> str:
    """minusculas e sem acento: 'Abundância' -> 'abundancia'."""
    s = unicodedata.normalize("NFKD", str(s or ""))
    return "".join(c for c in s if not unicodedata.combining(c)).strip().lower()


def so_letras(s) -> str:
    """'okabe-ito' -> 'okabeito'; 'abundância x distintos' -> 'abundanciaxdistintos'."""
    return re.sub(r"[^a-z0-9]", "", limpa(s))


def lista(valor) -> list:
    """Virgula, '+', ponto e virgula e espaco separam - o '+' e o que o qsub
    deixa passar no lugar da virgula."""
    return [x for x in re.split(r"[,+;\s]+", limpa(valor)) if x]


def escolhe(valor, apelidos, opcao, padrao, validos):
    if not limpa(valor):
        return padrao
    chave = so_letras(valor)
    if chave in apelidos:
        return apelidos[chave]
    raise PipelineError(f"{opcao}: '{valor}' (use {validos})")


def le_numero(valor, opcao, inteiro=False):
    if not limpa(valor):
        return None
    try:
        v = float(str(valor).strip())
    except ValueError:
        raise PipelineError(f"{opcao}: '{valor}' nao e numero") from None
    if not math.isfinite(v) or v <= 0:
        raise PipelineError(f"{opcao}: precisa ser > 0 (veio '{valor}')")
    return int(v) if inteiro else v


def le_inteiros(valor, opcao, validos=None):
    saida = []
    for x in lista(valor):
        if not x.isdigit():
            raise PipelineError(f"{opcao}: '{x}' nao e inteiro")
        n = int(x)
        if validos and n not in validos:
            raise PipelineError(f"{opcao}: {n} nao esta no config.sh "
                                f"(la: {' '.join(map(str, sorted(validos)))})")
        if n not in saida:
            saida.append(n)
    return sorted(saida)


def le_niveis(valor):
    """None = os quatro de profundidade (o padrao); senao a lista, na ordem
    canonica. 'todos' sao os quatro de profundidade: o normalizado so entra
    pelo nome."""
    if not limpa(valor):
        return None
    pedidos = set()
    for x in lista(valor):
        k = so_letras(x)
        if k in ("todos", "all"):
            pedidos |= set(NIVEIS_PROFUNDIDADE)
            continue
        n = ALIAS_NIVEL.get(k)
        if n is None:
            raise PipelineError(f"--niveis: '{x}' "
                                "(validos: completo, uniformizado, metade, quarto, normalizado)")
        pedidos.add(n)
    return [n for n in NIVEIS if n in pedidos]


def le_catalogos(valor):
    """normal | filtrado | exclusivos | repetitivo | ambos (normal e filtrado),
    ou uma lista deles -> a lista de filtros.

    O --catalogos de antes recebia TIPOS (metade, uniformizado_filtrado...).
    Eles agora sao dois eixos: o nivel vai no --niveis e o filtro fica aqui.
    Um pedido no formato antigo nao e adivinhado - o 'normal' mudou de
    sentido (era o catalogo completo, agora e 'sem filtro') -, e sim
    respondido com o comando novo equivalente."""
    if not limpa(valor):
        return ["normal"]
    filtros, niveis, ruins, antigo = set(), [], [], False
    for x in lista(valor):
        k = so_letras(x)
        if k in ALIAS_CATALOGOS:
            c = ALIAS_CATALOGOS[k]
            filtros |= {"normal", "filtrado"} if c == "ambos" else {c}
            continue
        m = re.match(r"^(.*?)[_-]?(filtrados?)?$", x)
        n = ALIAS_NIVEL.get(so_letras(m.group(1)))
        if n is None:
            ruins.append(x)
            continue
        antigo = True
        niveis.append(n)
        filtros.add("filtrado" if m.group(2) else "normal")
    if ruins:
        raise PipelineError(f"--catalogos: {', '.join(ruins)} "
                            "(use normal, filtrado, exclusivos, repetitivo ou ambos)")
    if antigo:
        fil = "ambos" if filtros == {"normal", "filtrado"} else next(iter(filtros))
        niv = ",".join(n for n in NIVEIS if n in niveis)
        raise PipelineError(
            "--catalogos agora diz so o FILTRO: normal, filtrado ou ambos. Os "
            "niveis de profundidade foram para o --niveis.\n"
            f"  o que voce pediu, no formato novo:  --niveis {niv} --catalogos {fil}")
    return [f for f in FILTROS if f in filtros]


def le_compara(valor, grid):
    if limpa(valor):
        if limpa(grid):
            log("aviso", f"--compara e --grid juntos: vale o --compara ({valor})")
        dims = []
        for x in re.split(r"[+,;\s]+", limpa(valor)):
            if not x:
                continue
            d = ALIAS_DIM.get(so_letras(x))
            if d is None:
                raise PipelineError(f"--compara: '{x}' (use especie, nivel ou filtro)")
            if d in dims:
                raise PipelineError(f"--compara: '{d}' repetido")
            dims.append(d)
        if not 1 <= len(dims) <= 2:
            raise PipelineError(
                "--compara: uma ou duas dimensoes - a primeira vira cor, a segunda "
                "traco; a que sobra vira figuras separadas. As tres juntas dariam "
                "ate 32 curvas por painel.")
        return dims
    if limpa(grid):
        return escolhe(grid, ALIAS_GRID, "--grid", None, "tipo ou especie").split("+")
    return ["especie", "filtro"]


# O nome do catalogo de cada nivel (o que vai antes do _{k}_scaled{N}.sig)
SUFIXO_NIVEL = {"completo": "", "uniformizado": "_uniformizado",
                "metade": "_uniformizado_metade", "quarto": "_uniformizado_quarto",
                "normalizado": "_normalizado"}


def le_cortes_ck(valor):
    """O FILTRO_CK do config (o corte calculado pelo ./kamces filtrar, por
    catalogo e k): 'officinarum_31=7 ...' -> {('officinarum', 31): 7}."""
    cortes = {}
    for par in str(valor or "").split():
        m = re.match(r"^(.+)_(\d+)=(\d+)$", par)
        if not m:
            raise PipelineError(f"FILTRO_CK: '{par}' nao e catalogo_k=numero")
        cortes[(m.group(1), int(m.group(2)))] = int(m.group(3))
    return cortes


def corte_de(op, sp, nivel, k):
    """O corte do filtro deste catalogo e k: o calculado (FILTRO_CK: completo e
    normalizado) e, quando ele nao tem o catalogo, o FILTRO_MIN da especie
    (uniformizado, metade e quarto - inclusive o papel de uniformizado da
    referencia, que o ./kamces filtrar faz pelo FILTRO_MIN)."""
    c = op.cortes_ck.get((sp + SUFIXO_NIVEL.get(nivel, ""), int(k)))
    return op.cortes.get(sp) if c is None else c


def le_cortes(valor):
    cortes = {}
    for par in re.split(r"[,;\s]+", str(valor or "").strip()):
        if not par:
            continue
        if "=" not in par:
            raise PipelineError(f"FILTRO_MIN: '{par}' nao e especie=numero")
        sp, v = par.split("=", 1)
        if not v.strip().isdigit():
            raise PipelineError(f"FILTRO_MIN: valor invalido em '{par}'")
        cortes[sp.strip()] = int(v)
    return cortes


def opcoes(a):
    """As opcoes do argparse, conferidas e no formato canonico."""
    op = argparse.Namespace()
    op.raizes = [x for x in re.split(r"[,+;\s]+", " ".join(a.raizes or [])) if x]
    op.referencia = (a.referencia or "").strip() or "spontaneum"
    niveis = le_niveis(a.niveis)
    op.niveis_explicito = niveis is not None and niveis != list(NIVEIS_PROFUNDIDADE)
    op.niveis = niveis or list(NIVEIS_PROFUNDIDADE)
    op.filtros = le_catalogos(a.catalogos)
    if "exclusivos" in op.filtros and not any(existe(n, "exclusivos") for n in op.niveis):
        raise PipelineError("os exclusivos so existem nos niveis uniformizado e normalizado "
                            "({especie}_uniformizado_filtrado_exclusivos, "
                            "{especie}_normalizado_filtrado_exclusivos): acrescente "
                            "uniformizado ou normalizado ao --niveis")
    op.compara = le_compara(a.compara, a.grid)
    op.tipo = escolhe(a.tipo, ALIAS_TIPO, "--tipo", "linhas", "linhas ou area")
    op.paleta = escolhe(a.paleta, ALIAS_PALETA, "--paleta", "degrade",
                        PALETAS_VALIDAS)
    op.escalay = escolhe(a.escalay, ALIAS_ESCALAY, "--escalay", "log",
                         "log, linear ou ambos")
    op.escalas = ["log", "linear"] if op.escalay == "ambos" else [op.escalay]
    op.unidadey = escolhe(a.unidadey, ALIAS_UNIDADEY, "--unidadey",
                          "abundanciaxdistintos", "abundancia ou abundanciaxdistintos")
    op.normaliza = escolhe(a.normaliza, ALIAS_NORMALIZA, "--normaliza", "nenhum",
                           "nenhum, soma ou pico")
    op.especies = [x for x in re.split(r"[,+;\s]+", str(a.especies or "").strip()) if x]
    if op.especies and op.raizes:
        fora = [x for x in op.especies if x not in op.raizes]
        if fora:
            raise PipelineError(f"--especies: {', '.join(fora)} nao esta no SPECIES "
                                f"do config.sh ({' '.join(op.raizes)})")
    op.ks = le_inteiros(a.ks, "--ks", set(le_inteiros(a.config_ks, "KS")) or None)
    op.scaleds = le_inteiros(a.scaleds, "--scaleds",
                             set(le_inteiros(a.config_scaleds, "SCALEDS")) or None)
    op.xmax = le_numero(a.xmax, "--xmax")
    op.ymax = le_numero(a.ymax, "--ymax")
    erro = le_numero(a.erro_ate, "HIST_ERRO_ATE")
    op.erro_ate = erro if erro is not None else ERRO_ATE_PADRAO
    op.corte = bool(a.corte)
    if op.corte and op.filtros == ["repetitivo"]:
        log("aviso", "--corte: as figuras dos repetitivos nao tem a linha do corte - o corte "
                     "delas (o FILTRO_TE do filter-TE) e a borda esquerda do x; ignorado")
        op.corte = False
    op.picos = escolhe(a.picos, ALIAS_SIMNAO, "--picos", "sim", "sim ou nao") == "sim"
    op.cortes = le_cortes(a.cortes)
    op.cortes_ck = le_cortes_ck(getattr(a, "cortes_ck", ""))
    if op.corte and not (op.cortes or op.cortes_ck):
        raise PipelineError("--corte desenha o corte do filtro, e o config.sh nao tem "
                            "nenhum: rode o ./kamces filtrar (que calcula e grava o "
                            "FILTRO_CK) ou ponha um FILTRO_MIN, por exemplo:\n"
                            '  FILTRO_MIN="officinarum=6 robustum=6 barberi=9 spontaneum=10"')
    if op.ymax is not None and "linear" not in op.escalas:
        log("aviso", "--ymax so vale no y linear (--escalay linear ou ambos); ignorado")
    return op


def existe(nivel, filtro):
    """Os catalogos que o hist le: os exclusivos, so os do uniformizado e os do
    normalizado (os que servem de referencia ao sliding); o resto em todos os
    niveis - o normalizado inclusive, que o ./kamces filtrar tambem filtra, e
    os repetitivos, que o ./kamces filter-TE faz em qualquer nivel."""
    if filtro == "exclusivos":
        return nivel in NIVEIS_EXCLUSIVOS
    return True


def tipos_de_leitura(op):
    """Os tipos que o hist_kmers.py precisa ler: niveis x filtros, so os que
    existem."""
    return [TIPO_DO_NIVEL[n] + SUFIXO_FILTRO[f]
            for n in op.niveis for f in op.filtros if existe(n, f)]


def resumo(op):
    """Tres linhas para o ./kamces mostrar antes de submeter."""
    d1 = op.compara[0]
    d2 = op.compara[1] if len(op.compara) > 1 else None
    # os repetitivos vao em figura propria: o filtro so varia entre os outros
    outros = [f for f in op.filtros if f != "repetitivo"]
    te = "repetitivo" in op.filtros
    varia = {"especie": len(op.especies) != 1, "nivel": len(op.niveis) > 1,
             "filtro": len(outros) > 1}
    jeito = {"especie": "espécie", "nivel": "nível", "filtro": "filtro"}
    curva = f"curvas: {jeito[d1]} na cor"
    if d2 and varia[d2]:
        curva += f", {jeito[d2]} no traço" + (" (o que sobra tracejado é o que o filtro "
                                              "tira)" if d2 == "filtro" else "")
        if d2 == "filtro" and "exclusivos" in op.filtros:
            curva += "; traço-ponto: os exclusivos"
    linhas = [curva]
    resto = [d for d in DIMS if d not in op.compara and (d != "filtro" or varia[d])]
    a_parte = "; os repetitivos em figura(s) à parte" if te and outros else ""
    if resto:
        linhas.append("uma figura por " + " e ".join(jeito[d] for d in resto) + a_parte)
    else:
        linhas.append("uma figura só" + a_parte)
    y = ("abundância × k-mers distintos" if op.unidadey == "abundanciaxdistintos"
         else "k-mers distintos")
    escala = "log e linear (duas figuras)" if op.escalay == "ambos" else op.escalay
    if op.picos and outros:
        linhas.append("marca em cada curva o 1º máximo depois do erro (círculo) e o pico da "
                      "profundidade (triângulo; ~ quando é ombro)")
    sem_curva = ([n for n in op.niveis if not existe(n, "exclusivos")]
                 if op.filtros == ["exclusivos"] else [])
    if sem_curva:
        linhas.append("atenção: só os exclusivos foram pedidos, e eles só existem no "
                      "uniformizado e no normalizado - "
                      f"{', '.join(sem_curva)} fica(m) sem curva "
                      "(--catalogos normal,exclusivos traz também os sem filtro)")
    if op.xmax is not None:
        ate = f"{op.xmax:g}"
    elif {"normal", "filtrado"} <= set(op.filtros) and (op.cortes or op.cortes_ck):
        ate = (f"{num_br(FATOR_CORTE)}× o maior corte nas figuras com os dois catálogos "
               "(é ali que eles diferem; --xmax N mostra o resto)")
    else:
        ate = f"{num_br(FATOR_PICO)}× o pico de cobertura (ou --xmax N)"
    if outros:
        linhas.append(f"y = {y}, {escala}; x linear até {ate}")
    if te:
        ate_te = f"até {op.xmax:g}" if op.xmax is not None else "até a maior"
        linhas.append(f"repetitivos: y = {y}, {escala}; x em LOG, da menor abundância (o corte "
                      f"do filter-TE) {ate_te}; cada ponto é a média de uma faixa "
                      f"({FAIXAS_POR_DECADA} por década); sem picos marcados")
    return linhas


# ---------------------------------------------------- limites (regras KAT) --
def vale_de(xs, y, erro_ate):
    """O vale de erro: o primeiro ponto em que a curva suavizada (em log)
    para de descer, CONTADO A PARTIR DO TOPO do pico de erro. Devolve
    (indice, curva suavizada), ou None quando a curva so desce ate o fim.

    O topo e procurado so na regiao de erro (x <= erro_ate), e e de proposito:
    em massa (x * n) o pico de erro nem sempre esta em x=1 - se n(2) > n(1)/2,
    a curva SOBE de 1 para 2. Comecando a descida em x=1, o "vale" virava o
    proprio x=2, e o pico depois dele era o topo do erro. Foi o que a figura
    real de officinarum mostrou: o y linear indo a 28 M pelo pico de erro, e
    o x_max calculado sobre o pico errado."""
    n = len(y)
    if n < 4:
        return None
    ys = suave(y)
    fim_erro = 0
    while fim_erro + 1 < n and xs[fim_erro + 1] <= erro_ate:
        fim_erro += 1
    topo = max(range(fim_erro + 1), key=ys.__getitem__)
    i = topo + 1
    while i < n and ys[i] <= ys[i - 1]:
        i += 1
    if i >= n:
        return None
    return i - 1, ys


def posicao_do_pico(xs, massa, erro_ate=ERRO_ATE_PADRAO):
    """Onde fica o pico de cobertura: o maximo da curva de MASSA (abundancia x
    distintos) depois do vale de erro, na curva suavizada em log. None quando
    nao ha vale, ou quando o 'pico' nao passa de 1,5x o vale - o caso de um
    catalogo fundido de varias cultivares, que so decai."""
    achado = vale_de(xs, massa, erro_ate)
    if achado is None:
        return None
    vale, ys = achado
    j = max(range(vale, len(ys)), key=ys.__getitem__)
    if ys[j] - ys[vale] < math.log(1.5):
        return None
    return xs[j]


def xmax_de(xs, massa):
    """A abundancia em que a massa acumulada chega a 99,9% do total. So o
    plano B do x_max: num genoma cheio de repeticoes a cauda dos repetidos
    carrega mais de 0,1% das ocorrencias e isto vai parar perto de 10.000."""
    total = sum(massa)
    if not total > 0:
        return max(xs) if xs else 0.0
    alvo, acc = 0.999 * total, 0.0
    for x, m in zip(xs, massa):
        acc += m
        if acc >= alvo:
            return x
    return xs[-1]


def curva_log(xs, y):
    """(ln x, ln y) em baldes de largura constante em log x (60 por decada),
    com media movel de 3 baldes. Em x baixo cada balde e um x so; em x alto,
    a media de dezenas de pontos: o ruido da cauda some sem borrar o comeco."""
    baldes = {}
    for x, v in zip(xs, y):
        if v <= 0 or x <= 0:
            continue
        b = int(math.floor(math.log10(x) * BALDES_POR_DECADA + 1e-9))
        soma = baldes.setdefault(b, [0.0, 0.0, 0])
        soma[0] += math.log(x)
        soma[1] += math.log(v)
        soma[2] += 1
    chaves = sorted(baldes)
    lx = [baldes[b][0] / baldes[b][2] for b in chaves]
    ly = [baldes[b][1] / baldes[b][2] for b in chaves]
    if len(ly) >= 3:
        ly = ([ly[0]] + [(ly[i - 1] + ly[i] + ly[i + 1]) / 3 for i in range(1, len(ly) - 1)]
              + [ly[-1]])
    return lx, ly


def faixas_log(xs, y, por_decada=FAIXAS_POR_DECADA):
    """OS REPETITIVOS, NO X EM LOG. Da abundancia 101 a 10^5 ou mais, um ponto
    por abundancia e ruido puro na cauda (1 k-mer aqui, nenhum ali, 1 de novo).
    A curva vai em FAIXAS de largura constante em log x, com as bordas nos
    inteiros (as de largura zero, em x baixo, somem): cada ponto e a MEDIA de
    y por abundancia inteira da faixa - abundancia sem k-mer conta zero -, no
    x do meio dela (media geometrica das pontas; numa faixa de uma abundancia
    so, ela mesma).
      - por ser media, o y fica na unidade das outras figuras;
      - com y = abundancia x distintos e o x em log, a altura acompanha o
        numero de k-mers DISTINTOS da faixa (n(x) x largura, e a largura
        cresce com x): a area sob a curva conta k-mers;
      - a PRIMEIRA faixa comeca onde o dado comeca: abaixo do corte do
        filter-TE nao ha zeros, ha nada. A ULTIMA vai inteira: acima do maior
        k-mer, zero e zero mesmo - cortada nele, a faixa ficava estreita, com
        aquele k-mer so, e a curva subia na ponta.
    xs em ordem crescente (a le_tabela garante). Devolve (xs, ys)."""
    n = len(xs)
    if n == 0:
        return array("d"), array("d")
    lo, hi = int(xs[0]), int(xs[-1])
    j = math.floor(math.log10(max(lo, 1)) * por_decada + 1e-9)
    bordas = []
    while not bordas or bordas[-1] <= hi:
        b = int(math.ceil(10 ** (j / por_decada) - 1e-9))
        if not bordas or b > bordas[-1]:
            bordas.append(b)
        j += 1
    fx, fy = array("d"), array("d")
    i = 0
    for a, b in zip(bordas, bordas[1:]):
        a = max(a, lo)
        if b <= a:
            continue
        soma = 0.0
        while i < n and xs[i] < b:
            if xs[i] >= a:
                soma += y[i]
            i += 1
        fx.append(float(a) if b - a == 1 else math.sqrt(a * (b - 1)))
        fy.append(soma / (b - a))
    return fx, fy


def picos_da_curva(xs, y, erro_ate=ERRO_ATE_PADRAO):
    """Os dois picos marcados numa curva (na unidade em que ela e desenhada).

    1o MAXIMO DEPOIS DO ERRO: do vale de erro em diante, o primeiro ponto que
       sobe pelo menos 3% acima do vale e depois cai 3%. Num catalogo fundido
       de varias acessoes e o pico "privado": k-mers de uma acessao so, na
       profundidade de UMA acessao - quase o mesmo em todos os niveis.
    PICO DA PROFUNDIDADE: o que anda com o nivel. E o maximo logo antes do
       penhasco mais ingreme da curva (inclinacao log-log <= -3: o fim do
       pico do nucleo). Quando antes do penhasco ha so um plato que acaba -
       em k alto o pico do nucleo vira OMBRO -, a posicao e o joelho: onde a
       curva deixa de ser plana (inclinacao -1).

    Tudo em log-log e em baldes (curva_log): o mesmo criterio vale para um
    pico em 30 e outro em 650. Devolve {'primeiro', 'profundidade': x ou
    None, 'ombro': bool}."""
    sem = {"primeiro": None, "profundidade": None, "ombro": False}
    lx, ly = curva_log(xs, y)
    n = len(ly)
    if n < 8:
        return sem
    # o topo do pico de erro (so ate erro_ate) e o vale depois dele
    lim = 0
    while lim + 1 < n and lx[lim + 1] <= math.log(erro_ate):
        lim += 1
    topo = max(range(lim + 1), key=ly.__getitem__)
    i = topo + 1
    while i < n and ly[i] <= ly[i - 1]:
        i += 1
    if i >= n:
        return sem
    vale = i - 1
    # o 1o maximo
    base, m, p1 = ly[vale], vale, None
    for i in range(vale + 1, n):
        if ly[i] > ly[m]:
            m = i
        elif ly[m] - ly[i] >= PROEMINENCIA:
            if ly[m] - base >= PROEMINENCIA:
                p1 = m
                break
            base, m = ly[i], i          # um tremor, nao um pico: segue
    # o penhasco: a inclinacao mais negativa depois do 1o maximo (longe da
    # ponta da curva, onde ha poucos pontos)
    inicio = vale + 1
    if p1 is not None:
        inicio = p1 + 1
        while inicio < n and lx[inicio] < lx[p1] + math.log(1.2):
            inicio += 1
    ultimo = n - 3
    while ultimo > inicio and lx[ultimo] > lx[-1] + math.log(0.8):
        ultimo -= 1
    incl = {i: (ly[i + 2] - ly[i - 2]) / (lx[i + 2] - lx[i - 2])
            for i in range(max(inicio, 2), ultimo + 1)}
    p2, ombro = None, False
    for f in sorted(incl):
        if incl[f] > PENHASCO:
            continue
        # o joelho: voltando do primeiro ponto ingreme, o ultimo que ainda nao
        # descia (inclinacao >= -1)
        b = f
        while b > inicio and (b - 1) in incl and incl[b - 1] < -1.0:
            b -= 1
        b = max(inicio, b - 1)
        # PENHASCO E QUEDA CURTA: do joelho ate a inclinacao -3 em menos de 1,5x
        # em x. Uma cauda que vai se inclinando aos poucos (ate -3 so la longe)
        # nao e o fim de pico nenhum - pula e procura o proximo.
        if lx[f] - lx[b] > math.log(1.5):
            continue
        # um maximo de verdade pouco antes do joelho (sobe 3%)? senao, ombro
        janela = [i for i in range(vale + 1, b + 1) if lx[i] >= lx[b] - math.log(1.6)]
        if janela:
            j = max(janela, key=ly.__getitem__)
            if ly[j] - min(ly[i] for i in janela if i <= j) >= PROEMINENCIA:
                p2 = j
            else:
                p2, ombro = b, True
        break

    def para_x(i):
        return None if i is None else int(round(math.exp(lx[i])))
    return {"primeiro": para_x(p1), "profundidade": para_x(p2), "ombro": ombro}


def suave(y):
    """Media movel de 5 em LOG - em linear o pico da abundancia 1 vaza para
    os vizinhos e cria um falso 'ja parou de descer'."""
    ls = [math.log(max(v, 1.0)) for v in y]
    n = len(ls)
    if n < 5:
        return ls
    s = list(ls)
    for i in range(2, n - 2):
        s[i] = sum(ls[i - 2:i + 3]) / 5.0
    return s


def pico_de(xs, y, erro_ate):
    """A altura do maior pico DEPOIS do vale de erro (vale_de). Sem vale -
    a curva so desce -, o corte e por abundancia: o maximo a partir de
    erro_ate."""
    n = len(y)
    if n == 0:
        return 0.0
    achado = vale_de(xs, y, erro_ate)
    if achado is not None:
        return max(y[achado[0]:])
    depois = [v for x, v in zip(xs, y) if x >= erro_ate]
    return max(depois) if depois else max(y)


def num_curto(v):
    """Para nome de arquivo: 300 -> '300', 1.5 -> '1p5', 2e6 -> '2e06'."""
    return re.sub(r"[^A-Za-z0-9]", "", f"{v:g}".replace(".", "p"))


def quebra(partes, largura_pol):
    """O subtitulo: as partes juntas com ' · ', quebrando a linha antes de
    passar da largura da figura (~12 caracteres por polegada no corpo 10,5).
    A quebra vai como as DUAS letras '\\n' - a tabela e TSV, e o R troca de
    volta por uma quebra de verdade."""
    maximo = max(40, int(largura_pol * 12))
    linhas, atual = [], ""
    for p in partes:
        junto = p if not atual else f"{atual} · {p}"
        if atual and len(junto) > maximo:
            linhas.append(atual)
            atual = p
        else:
            atual = junto
    linhas.append(atual)
    return QUEBRA.join(linhas)


def num_br(v):
    """1.5 -> '1,5' (texto da figura, em portugues)."""
    return f"{v:g}".replace(".", ",")


def fmt_x(v):
    return f"{int(v)}" if float(v).is_integer() else f"{v:g}"


# ---------------------------------------------------------------- tabela --
def le_tabela(caminho: Path, op):
    precisa = ("catalogo", "especie", "tipo", "filtrado", "k", "scaled",
               "abundancia", "n_kmers")
    quer = set(op.niveis)
    especies = set(op.especies)
    ks, scs = set(op.ks), set(op.scaleds)
    dados, na_tabela = {}, set()
    with caminho.open(encoding="utf-8") as fh:
        cab = fh.readline().rstrip("\n").split("\t")
        falta = [c for c in precisa if c not in cab]
        if falta:
            raise PipelineError(
                f"a tabela {caminho} e de uma versao antiga do hist (sem as colunas "
                f"{', '.join(falta)}). Rode o ./kamces hist sem --so-plot uma vez.")
        i = {c: cab.index(c) for c in precisa}
        for linha in fh:
            p = linha.rstrip("\n").split("\t")
            if len(p) < len(cab):
                continue
            sp, nivel = p[i["especie"]], NIVEL_DO_TIPO.get(p[i["tipo"]])
            if nivel is None:
                continue
            fl = FILTRO_DO_COD.get(p[i["filtrado"]], "normal")
            na_tabela.add((sp, nivel, fl))
            if fl not in op.filtros or (especies and sp not in especies):
                continue
            # o completo da referencia faz o papel do uniformizado dela
            if nivel not in quer and not (sp == op.referencia and nivel == "completo"
                                          and "uniformizado" in quer):
                continue
            k, sc = int(p[i["k"]]), int(p[i["scaled"]])
            if (ks and k not in ks) or (scs and sc not in scs):
                continue
            par = dados.setdefault((sp, nivel, fl), {}).setdefault(
                (k, sc), (array("d"), array("d")))
            par[0].append(float(p[i["abundancia"]]))
            par[1].append(float(p[i["n_kmers"]]))
    for paineis in dados.values():
        for pk, (xs, ns) in list(paineis.items()):
            if any(xs[j] > xs[j + 1] for j in range(len(xs) - 1)):
                o = sorted(range(len(xs)), key=xs.__getitem__)
                paineis[pk] = (array("d", (xs[j] for j in o)),
                               array("d", (ns[j] for j in o)))
    return dados, na_tabela


def referencia(dados, op):
    """A referencia nao tem _uniformizado: o completo dela e o uniformizado.
    Devolve as chaves que sao esse substituto.

    No FILTRADO, so onde o corte e o mesmo: o completo filtrado da referencia
    sai com o corte calculado (FILTRO_CK), e o papel de uniformizado dela, com
    o FILTRO_MIN ({ref}_uniformizado_filtrado). Com cortes diferentes, o
    completo filtrado nao faz esse papel - o painel fica sem a curva (e o aviso
    de falta diz que ela nao esta na tabela)."""
    subst, ref = set(), op.referencia
    if "uniformizado" in op.niveis:
        for fl in op.filtros:
            u, c = (ref, "uniformizado", fl), (ref, "completo", fl)
            if u not in dados and c in dados:
                paineis = dados[c]
                if fl == "filtrado":
                    paineis = {pk: v for pk, v in dados[c].items()
                               if corte_de(op, ref, "completo", pk[0])
                               == corte_de(op, ref, "uniformizado", pk[0])}
                    if len(paineis) < len(dados[c]):
                        log("aviso", f"{ref}: o completo filtrado tem o corte calculado "
                                     "(FILTRO_CK) e nao faz o papel do uniformizado filtrado "
                                     f"(FILTRO_MIN) - o {ref}_uniformizado_filtrado faz "
                                     "(./kamces filtrar --catalogos uniformizado)")
                if paineis:
                    dados[u] = paineis
                    subst.add(u)
    if "completo" not in op.niveis:
        for fl in op.filtros:
            dados.pop((ref, "completo", fl), None)
    return subst


# ---------------------------------------------------------------- figuras --
def valor(chave, d):
    return chave[DIMS.index(d)]


class Figuras:
    def __init__(self, dados, subst, op, base, pasta: Path):
        self.dados, self.subst, self.op, self.base = dados, subst, op, base
        presentes = sorted({c[0] for c in dados})
        self.especies = ([s for s in ORDEM_ESPECIES if s in presentes]
                         + [s for s in presentes if s not in ORDEM_ESPECIES])
        self.fora_da_paleta = [s for s in self.especies if s not in ORDEM_ESPECIES]
        if self.fora_da_paleta:
            log("aviso", f"especie(s) fora da paleta, em cinza: {', '.join(self.fora_da_paleta)}")
        self.figuras, self.curvas, self.cortes, self.marcas = [], [], [], []
        self.picos_tab = {}
        # OS PONTOS VAO DIRETO PARA O DISCO: sao milhoes numa tabela grande, e
        # guardados em tuplas custavam centenas de MB.
        pasta.mkdir(parents=True, exist_ok=True)
        self.pasta, self.n_pontos = pasta, 0
        self.fh_pontos = (pasta / "pontos.tsv").open("w", encoding="utf-8")
        self.fh_pontos.write("figura\tk\tscaled\tcurva\tx\ty\ty0\n")

    # -- ordem canonica de cada dimensao
    def ordem(self, d, v):
        if d == "especie":
            return self.especies.index(v) if v in self.especies else 99
        return (NIVEIS if d == "nivel" else FILTROS).index(v)

    # -- cores
    def cor_especie(self, sp):
        tab = ESPECIES[PALETAS[self.op.paleta]["especies"]]
        if sp in tab:
            return tab[sp]
        return CINZA[min(1 + self.fora_da_paleta.index(sp), 3)]

    def rampa(self, sp):
        """Os quatro tons dos niveis: o degrade da especie, quando a figura e
        de uma especie so e a paleta tem degrade; senao a rampa da paleta."""
        pal = PALETAS[self.op.paleta]
        if sp is not None and pal["rampas"]:
            return RAMPAS[pal["rampas"]].get(sp, CINZA)
        return pal["niveis"]

    def cores(self, d1, valores, sp_fixa):
        if d1 == "especie":
            return {v: self.cor_especie(v) for v in valores}
        if d1 == "nivel":
            r = self.rampa(sp_fixa)
            return {v: (COR_NORMALIZADO if v == "normalizado" else r[NIVEIS.index(v)])
                    for v in valores}
        # filtro na cor: o tom claro e o normal, o escuro e o filtrado e o
        # quase preto, o exclusivo (que e um pedaco do filtrado)
        if sp_fixa is None and PALETAS[self.op.paleta]["rampas"]:
            return {v: NEUTRO_FILTRO[v] for v in valores}
        r = self.rampa(sp_fixa)
        tom = {"normal": r[3], "filtrado": r[1], "exclusivos": EXCLUSIVO_ESCURO,
               "repetitivo": r[1]}
        return {v: tom[v] for v in valores}

    def rotulo(self, d, v, sp_fixa, rot_nivel, cortes_sp=()):
        if d == "especie":
            return f"S. {v}"
        if d == "nivel":
            return rot_nivel.get(v, v)
        r = ROTULO_FILTRO[v]
        if v == "filtrado" and sp_fixa and cortes_sp:
            r += (f" (corte {cortes_sp[0]})" if len(cortes_sp) == 1
                  else f" (cortes {cortes_sp[0]}–{cortes_sp[-1]})")
        return r

    # -- uma figura
    def monta(self):
        op = self.op
        d1 = op.compara[0]
        d2 = op.compara[1] if len(op.compara) > 1 else None
        fixas = [d for d in DIMS if d not in op.compara]
        # OS REPETITIVOS NUNCA DIVIDEM FIGURA com os outros filtros (x em log,
        # em faixas): o primeiro campo da chave os separa, e os poe no fim
        grupos = {}
        for chave in self.dados:
            te = chave[2] == "repetitivo"
            grupos.setdefault((te,) + tuple(valor(chave, d) for d in fixas), []).append(chave)
        chaves = sorted(grupos, key=lambda t: (t[0],) + tuple(self.ordem(d, v)
                                                              for d, v in zip(fixas, t[1:])))
        n = 0
        for fk in chaves:
            n += 1
            self.figura(f"f{n}", dict(zip(fixas, fk[1:])), list(grupos[fk]), d1, d2)
        nomes = [f["arquivo"] for f in self.figuras]
        if len(nomes) != len(set(nomes)):
            raise PipelineError("dois planos com o mesmo nome de arquivo (defeito do plano)")

    def figura(self, fid, fixos, curvas, d1, d2):
        op, ref = self.op, self.op.referencia
        # os repetitivos: figura propria (o monta separa), x em log, em faixas
        te = all(c[2] == "repetitivo" for c in curvas)
        especies_fig = sorted({c[0] for c in curvas}, key=lambda s: self.ordem("especie", s))
        sp_fixa = especies_fig[0] if len(especies_fig) == 1 else None
        notas, rot_nivel = [], {n: n for n in NIVEIS}
        # A REFERENCIA. Com completo e uniformizado na mesma figura, o
        # substituto seria a mesma curva duas vezes: fica uma so.
        for fl in FILTROS:
            u, c = (ref, "uniformizado", fl), (ref, "completo", fl)
            if u in self.subst and u in curvas and c in curvas:
                curvas.remove(u)
                if sp_fixa == ref:
                    rot_nivel["completo"] = "completo = uniformizado"
                else:
                    notas.append(f"S. {ref}: completo = uniformizado (referência), uma curva só")
        if any(c in self.subst for c in curvas):
            if sp_fixa == ref and "nivel" in op.compara:
                rot_nivel["uniformizado"] = "uniformizado (= completo)"
            else:
                notas.append(f"S. {ref}: o uniformizado é o catálogo completo (referência)")
        valores = {d: sorted({valor(c, d) for c in curvas}, key=lambda v, d=d: self.ordem(d, v))
                   for d in DIMS}
        if {"normal", "filtrado"} <= set(valores["filtro"]):
            notas.append("à direita do corte, sem filtro e filtrado são a mesma curva")
        niveis_excl = {c[1] for c in curvas if c[2] == "exclusivos"}
        if "uniformizado" in niveis_excl:
            notas.append("exclusivos: o uniformizado filtrado menos o que as outras "
                         "espécies têm")
        if "normalizado" in niveis_excl:
            notas.append("exclusivos do normalizado: o normalizado filtrado menos o que "
                         "as outras espécies têm no normalizado")
        if "normalizado" in valores["nivel"]:
            notas.append("normalizado: catálogo da normalização digital")
        notas = list(dict.fromkeys(notas))
        # quantas curvas de cada catalogo: e o que o log mostra por figura, para
        # um "faltam as filtradas" nao passar despercebido
        n_fil = {fl: sum(1 for c in curvas if c[2] == fl) for fl in FILTROS}
        nome_fil = {"normal": "sem filtro", "filtrado": "filtrada(s)",
                    "exclusivos": "exclusiva(s)", "repetitivo": "repetitiva(s)"}
        resumo_curvas = ", ".join(f"{n} {nome_fil[fl]}" for fl, n in n_fil.items() if n)
        # so quando o filtro e curva: com --compara sem o filtro, cada figura tem
        # um catalogo so, de proposito. Os exclusivos so se cobram no nivel
        # uniformizado, o unico em que existem; os repetitivos, nunca (figura
        # propria).
        if not te and len(op.filtros) > 1 and "filtro" in op.compara:
            esperados = [f for f in op.filtros if f != "repetitivo"
                         and any(existe(n, f) for n in valores["nivel"])]
            faltam_f = [f for f in esperados if f not in valores["filtro"]]
            if faltam_f and len(esperados) > 1:
                nomes = {"normal": "SEM FILTRO", "filtrado": "FILTRADAS",
                         "exclusivos": "EXCLUSIVAS"}
                resumo_curvas += " - SEM AS " + " E AS ".join(nomes[f] for f in faltam_f)
        cores = self.cores(d1, valores[d1], sp_fixa)
        mostra_d2 = bool(d2) and len(valores[d2]) > 1
        if d2:
            d2_tipo = "linetype"
            v2 = {v: (("solid" if not mostra_d2 else TRACO_FILTRO[v] if d2 == "filtro"
                       else TRACO_NORMALIZADO if v == "normalizado"
                       else LINHAS[self.ordem(d2, v) % len(LINHAS)]))
                  for v in valores[d2]}
        else:
            d2_tipo, v2 = "", {}

        # curvas, na ordem de desenho: a 2a dimensao por fora (o normal,
        # tracejado, embaixo; o filtrado por cima), a 1a por dentro
        curvas.sort(key=lambda c: ((self.ordem(d2, valor(c, d2)) if d2 else 0),
                                   self.ordem(d1, valor(c, d1))))
        # os cortes da especie da figura (por nivel e k): vao no rotulo do filtrado
        cortes_sp = ()
        if sp_fixa and not te:
            cortes_sp = tuple(sorted({x for c in curvas if c[0] == sp_fixa
                                      for pk in self.dados[c]
                                      for x in [corte_de(op, c[0], c[1], pk[0])]
                                      if x is not None}))
        ids, linhas_curvas = {}, []
        for j, c in enumerate(curvas, 1):
            ids[c] = f"{fid}c{j}"
            a, b = valor(c, d1), (valor(c, d2) if d2 else "")
            linhas_curvas.append((ids[c], j, a,
                                  self.rotulo(d1, a, sp_fixa, rot_nivel, cortes_sp),
                                  cores[a], b,
                                  self.rotulo(d2, b, sp_fixa, rot_nivel, cortes_sp)
                                  if d2 else "",
                                  v2.get(b, "")))

        # y, fator de normalizacao e x_max
        xmin, marcados = None, {}
        if te:
            serie, xmin, xmax, motivo, inicios = self.serie_te(curvas)
            if inicios:
                notas.append("repetitivos (./kamces filter-TE): os k-mers a partir da "
                             "abundância " + (fmt_x(inicios[0]) if len(inicios) == 1 else
                                              f"{fmt_x(inicios[0])} a {fmt_x(inicios[-1])}, "
                                              "conforme o catálogo"))
        else:
            serie, marcados, xmax, motivo = self.serie_linear(curvas, valores)
        paineis = sorted({pk for (_c, pk) in serie})
        ks = sorted({k for k, _s in paineis})
        scs = sorted({s for _k, s in paineis})

        # ate x_max, mais o primeiro ponto depois (a linha chega a borda)
        corte_x = {}
        for (c, pk), (xs, y, fator) in serie.items():
            fim = 0
            while fim < len(xs) and xs[fim] <= xmax:
                fim += 1
            corte_x[(c, pk)] = min(fim + 1, len(xs))

        titulo, partes_sub = self.titulos(fixos, valores, sp_fixa, notas, xmax, motivo, xmin)
        largura = 3.1 * len(scs) + 2.2
        for escala in op.escalas:
            # uma figura por escala; as curvas sao as mesmas nas duas
            gid = f"{fid}{escala[:3]}"
            self.curvas.extend((gid,) + ln for ln in linhas_curvas)
            teto = self.pontos_da_figura(gid, curvas, ids, serie, corte_x, paineis, escala,
                                         xmax, te)
            # os repetitivos: sem a linha do corte (a borda esquerda e o corte
            # deles) e sem picos marcados (a busca parte do pico de erro)
            if op.corte and not te:
                self.cortes_da_figura(gid, curvas, paineis, xmax, d1)
            n_marcas = 0
            if op.picos and not te:
                n_marcas = self.marcas_da_figura(gid, curvas, ids, serie, marcados, escala,
                                                 xmax, teto, d1)
            ylab = ("abundância × k-mers distintos" if op.unidadey == "abundanciaxdistintos"
                    else "k-mers distintos")
            if te:
                ylab += {"nenhum": " (média da faixa)",
                         "soma": " (média da faixa; fração do total)",
                         "pico": " (média da faixa; relativo ao pico)"}[op.normaliza]
            else:
                ylab += {"nenhum": "", "soma": " (fração do total)",
                         "pico": " (relativo ao pico)"}[op.normaliza]
            sub = quebra([x.replace("{escala}", "log" if escala == "log" else "linear")
                          for x in partes_sub], largura)
            n_quebras = sub.count(QUEBRA)
            n_leg = int(len(valores[d1]) > 1) + int(mostra_d2) + int(n_marcas > 0)
            self.figuras.append({
                "id": gid, "arquivo": self.arquivo(fixos, valores, escala, te,
                                                   te and motivo != "--xmax"),
                "titulo": titulo, "subtitulo": sub,
                "xlab": ("abundância do k-mer (vezes que ele aparece), em log" if te
                         else "abundância do k-mer (vezes que ele aparece)"), "ylab": ylab,
                "escalay": escala, "escalax": "log" if te else "linear",
                "xmin": fmt_x(xmin) if te else "0", "xmax": fmt_x(xmax), "tipo": op.tipo,
                "leg_cor": ROTULO_DIM[d1], "leg_d2": ROTULO_DIM[d2] if d2 else "",
                "d2_tipo": d2_tipo,
                "italico_cor": int(d1 == "especie"), "italico_d2": int(d2 == "especie"),
                "mostra_cor": int(len(valores[d1]) > 1), "mostra_d2": int(mostra_d2),
                "largura": f"{largura:.2f}",
                "altura": f"{2.6 * len(ks) + 1.9 + 0.35 * n_leg + 0.2 * n_quebras:.2f}",
                "n_curvas": len(curvas), "resumo_curvas": resumo_curvas,
            })

    def serie_linear(self, curvas, valores):
        """As curvas como sao desenhadas no x linear: o y escolhido, o fator da
        normalizacao, os picos marcados e o x_max (as regras abaixo)."""
        op = self.op
        serie, picos, xm, maior_x = {}, [], [], 0.0
        marcados = {}
        for c in curvas:
            for pk, (xs, ns) in self.dados[c].items():
                massa = array("d", (x * v for x, v in zip(xs, ns)))
                y = massa if op.unidadey == "abundanciaxdistintos" else ns
                fator = 1.0
                if op.normaliza == "soma":
                    fator = sum(y) or 1.0
                elif op.normaliza == "pico":
                    fator = pico_de(xs, y, op.erro_ate) or 1.0
                serie[(c, pk)] = (xs, y, fator)
                # os picos marcados, na curva como ela e desenhada
                marcados[(c, pk)] = picos_da_curva(xs, y, op.erro_ate)
                self.picos_tab[(c, pk)] = marcados[(c, pk)]
                if len(xs):
                    maior_x = max(maior_x, xs[-1])
                if op.xmax is None:
                    p = posicao_do_pico(xs, massa, op.erro_ate)
                    if p is not None:
                        picos.append(p)
                    xm.append(xmax_de(xs, massa))
        # O X_MAX. O eixo x e linear e vai de 1 a 10.000; sem um limite bom, o
        # pico de cobertura vira um risco na borda esquerda.
        #
        # NORMAL E FILTRADO NA MESMA FIGURA: o filtrado e o normal menos as
        # abundancias abaixo do corte - da direita do corte em diante, as duas
        # curvas sao a mesma, ponto a ponto. A comparacao inteira acontece
        # entre 1 e o corte (6 a 10), que num eixo ate ~1000 e 1% da largura:
        # a figura saia identica a de so normais. Entao o eixo vai so ate 5x o
        # maior corte - o pico de erro, o corte, o vale e o comeco do sinal.
        #
        # O RESTO: 1,5x o pico de cobertura mais a direita da figura (mostra o
        # pico inteiro e o comeco da cauda). Sem pico nenhum - curvas que so
        # decaem -, o 99,9% da massa. Nunca alem do ultimo dado.
        cortes_fig = [x for c in curvas for pk in self.dados[c]
                      for x in [corte_de(op, c[0], c[1], pk[0])] if x is not None]
        os_dois = {"normal", "filtrado"} <= set(valores["filtro"])
        profundos = [mk["profundidade"] for mk in marcados.values() if mk["profundidade"]]
        if op.xmax is not None:
            xmax, motivo = op.xmax, "--xmax"
        elif os_dois and cortes_fig:
            # ... e, com os picos marcados, ate o 1o maximo (que mostra onde o
            # corte cai em relacao ao sinal), mas nunca alem de 10x o corte
            maior_corte = max(cortes_fig)
            limite = FATOR_CORTE * maior_corte
            if op.picos:
                prim = [mk["primeiro"] for mk in marcados.values()
                        if mk["primeiro"] and mk["primeiro"] <= 2 * FATOR_CORTE * maior_corte]
                if prim:
                    limite = max(limite, math.ceil(FATOR_PICO * max(prim)))
            limite = min(limite, 2 * FATOR_CORTE * maior_corte)
            xmax = min(max(PISO_EIXO, limite), max(maior_x, PISO_EIXO))
            motivo = (f"o corte ({maior_corte}){' e o 1º máximo' if op.picos else ''}: onde o "
                      "filtro age; --xmax N mostra o resto")
        elif profundos:
            # o pico da profundidade mais a direita: e ele que anda com o nivel.
            # O maximo da massa (abaixo) pode ser o 1o maximo, la em ~30, e a
            # figura acabaria antes de qualquer pico da profundidade.
            pmax = max(profundos)
            xmax = min(max(PISO_EIXO, math.ceil(FATOR_PICO * pmax)), max(maior_x, PISO_EIXO))
            motivo = (f"{num_br(FATOR_PICO)}× o pico da profundidade mais à direita, "
                      f"em {fmt_x(pmax)}")
        elif picos:
            pmax = max(picos)
            xmax = min(max(PISO_EIXO, math.ceil(FATOR_PICO * pmax)), max(maior_x, PISO_EIXO))
            motivo = f"{num_br(FATOR_PICO)}× o pico mais à direita, em {fmt_x(pmax)}"
        else:
            xmax = max(PISO_EIXO, max(xm) if xm else PISO_EIXO)
            motivo = "99,9% das ocorrências; nenhuma curva tem pico"
        return serie, marcados, xmax, motivo

    def serie_te(self, curvas):
        """OS REPETITIVOS: as curvas em faixas de log x (faixas_log), o fator da
        normalizacao e os limites do x - da menor abundancia (o corte do
        filter-TE) a maior, ou ate o --xmax. Devolve tambem onde cada curva
        comeca (as menores abundancias, sem repetir), para a nota."""
        op, serie, menor, maior = self.op, {}, [], []
        for c in curvas:
            for pk, (xs, ns) in self.dados[c].items():
                if not len(xs):
                    continue
                y = (array("d", (x * v for x, v in zip(xs, ns)))
                     if op.unidadey == "abundanciaxdistintos" else ns)
                fx, fy = faixas_log(xs, y)
                fator = 1.0
                if op.normaliza == "soma":
                    fator = sum(y) or 1.0
                elif op.normaliza == "pico":
                    fator = max(fy) or 1.0
                serie[(c, pk)] = (fx, fy, fator)
                menor.append(xs[0])
                maior.append(max(xs[-1], fx[-1]))     # a ultima faixa, inteira
        xmin = min(menor) if menor else 1.0
        xmax = math.ceil(max(max(maior) if maior else 1.0, 1.5 * xmin))
        motivo = "a maior abundância"
        if op.xmax is not None:
            if op.xmax > xmin:
                xmax, motivo = op.xmax, "--xmax"
            else:
                log("aviso", f"--xmax {fmt_x(op.xmax)} fica abaixo dos repetitivos (eles comecam "
                             f"em {fmt_x(xmin)}): ignorado nas figuras deles")
        return serie, xmin, xmax, motivo, sorted({int(m) for m in menor})

    def pontos_da_figura(self, gid, curvas, ids, serie, corte_x, paineis, escala, xmax,
                         te=False):
        op, escreve = self.op, self.fh_pontos.write
        teto = {}
        if escala == "linear":
            for pk in paineis:
                if op.ymax is not None:
                    teto[pk] = op.ymax
                    continue
                # o teto do KAT ignora o pico de erro; os repetitivos nao tem
                # pico de erro: o teto e o maior valor da curva
                picos = [(max(y) if te else pico_de(xs, y, op.erro_ate)) / fator
                         for (c, p), (xs, y, fator) in serie.items() if p == pk and len(y)]
                t = 1.1 * max(picos) if picos else 1.0
                teto[pk] = max(PISO_EIXO, t) if op.normaliza == "nenhum" else t
        # em log nao existe zero: a area desce ate o menor valor VISIVEL do
        # painel (o ponto depois do x_max nao conta)
        piso = {}
        if escala == "log":
            for (c, pk), (xs, y, fator) in serie.items():
                fim = corte_x[(c, pk)]
                vis = [v / fator for x, v in zip(xs[:fim], y[:fim]) if v > 0 and x <= xmax]
                if vis:
                    piso[pk] = min(piso.get(pk, vis[0]), min(vis))
        for c in curvas:
            for pk in paineis:
                if (c, pk) not in serie:
                    continue
                xs, y, fator = serie[(c, pk)]
                for x, v in zip(xs[:corte_x[(c, pk)]], y[:corte_x[(c, pk)]]):
                    v = v / fator
                    if escala == "linear":
                        escreve(f"{gid}\t{pk[0]}\t{pk[1]}\t{ids[c]}\t{fmt_x(x)}\t"
                                f"{min(v, teto[pk]):.6g}\t0\n")
                        self.n_pontos += 1
                    elif v > 0:
                        escreve(f"{gid}\t{pk[0]}\t{pk[1]}\t{ids[c]}\t{fmt_x(x)}\t"
                                f"{v:.6g}\t{piso.get(pk, v):.6g}\n")
                        self.n_pontos += 1
        return teto

    def marcas_da_figura(self, gid, curvas, ids, serie, marcados, escala, xmax, teto, d1):
        """Um ponto em cada pico marcado, sobre a curva como ela e desenhada:
        o x do ponto de dado mais perto do pico, o y desse ponto (normalizado
        e, no linear, cortado no teto). Pico alem do x_max nao entra."""
        n = 0
        for c in curvas:
            for pk in sorted(self.dados[c]):
                if (c, pk) not in serie:
                    continue
                xs, y, fator = serie[(c, pk)]
                mk = marcados[(c, pk)]
                for tipo in ("primeiro", "profundidade"):
                    alvo = mk[tipo]
                    if alvo is None or alvo > xmax or not len(xs):
                        continue
                    i = bisect.bisect_left(xs, alvo)
                    if i >= len(xs) or (i > 0 and alvo - xs[i - 1] <= xs[i] - alvo):
                        i -= 1
                    v = y[i] / fator
                    if escala == "linear":
                        v = min(v, teto[pk])
                    elif v <= 0:
                        continue
                    aprox = "~" if (tipo == "profundidade" and mk["ombro"]) else ""
                    self.marcas.append((gid, pk[0], pk[1], ids[c], valor(c, d1), tipo,
                                        fmt_x(xs[i]), f"{v:.6g}", f"{aprox}{fmt_x(xs[i])}"))
                    n += 1
        return n

    def grava_picos(self, caminho: Path):
        """A tabela dos picos marcados, uma linha por curva e painel - ao lado
        das figuras, para citar o numero em vez de le-lo no grafico."""
        unidade = ("abundancia_x_distintos" if self.op.unidadey == "abundanciaxdistintos"
                   else "distintos")
        linhas = sorted(self.picos_tab.items(),
                        key=lambda t: (self.ordem("especie", t[0][0][0]),
                                       NIVEIS.index(t[0][0][1]), FILTROS.index(t[0][0][2]),
                                       t[0][1]))
        caminho.parent.mkdir(parents=True, exist_ok=True)
        with caminho.open("w", encoding="utf-8") as fh:
            fh.write("especie\tnivel\tfiltro\tk\tscaled\ty\tprimeiro_maximo\t"
                     "pico_profundidade\tombro\n")
            for ((sp, nv, fl), (k, sc)), mk in linhas:
                fh.write(f"{sp}\t{nv}\t{fl}\t{k}\t{sc}\t{unidade}\t{mk['primeiro'] or ''}\t"
                         f"{mk['profundidade'] or ''}\t{'sim' if mk['ombro'] else ''}\n")

    def cortes_da_figura(self, gid, curvas, paineis, xmax, d1):
        """Uma linha por corte do filtro - o calculado (FILTRO_CK, por catalogo
        e k) ou, sem ele, o FILTRO_MIN da especie -, nos paineis onde a curva
        esta. Na cor da especie quando a cor e a especie; em cinza quando a
        figura e de uma especie so ou quando duas especies dividem o corte."""
        for pk in paineis:
            por_x = {}
            for c in curvas:
                sp = c[0]
                x = corte_de(self.op, sp, c[1], pk[0]) if pk in self.dados[c] else None
                if x is not None:
                    por_x.setdefault(x, set()).add(sp)
            for j, x in enumerate(sorted(por_x)):
                if x > xmax:
                    continue
                sps = por_x[x]
                cor = (self.cor_especie(next(iter(sps)))
                       if d1 == "especie" and len(sps) == 1 else "#4D4D4D")
                self.cortes.append((gid, pk[0], pk[1], fmt_x(x), cor, f"{x}",
                                    f"{1.4 + 1.3 * j:.2f}"))

    def titulos(self, fixos, valores, sp_fixa, notas, xmax, motivo, xmin=None):
        """O titulo e as partes do subtitulo. xmin dado = figura dos
        repetitivos, com o x em log."""
        partes = []
        if sp_fixa:
            partes.append(f"S. {sp_fixa}")
        if len(valores["nivel"]) == 1:
            partes.append(f"nível {valores['nivel'][0]}")
        if valores["filtro"] == ["filtrado"]:
            partes.append("filtrados")
        elif valores["filtro"] == ["exclusivos"]:
            partes.append("exclusivos")
        elif valores["filtro"] == ["repetitivo"]:
            partes.append("repetitivos")
        elif "filtro" in fixos:
            partes.append("sem filtro")
        titulo = "Espectro de k-mers" + (" - " + " · ".join(partes) if partes else "")
        if xmin is None:
            sub = ["y {escala}", f"x até {fmt_x(xmax)} ({motivo})"]
        else:
            sub = ["y {escala}",
                   f"x em log, de {fmt_x(xmin)} a {fmt_x(xmax)}"
                   + (" (--xmax)" if motivo == "--xmax" else ""),
                   "cada ponto: a média de uma faixa de abundância "
                   f"({FAIXAS_POR_DECADA} por década)"]
        if self.op.normaliza == "soma":
            sub.append("cada curva dividida pela sua soma")
        elif self.op.normaliza == "pico":
            sub.append("cada curva dividida pelo seu pico")
        if self.op.corte and xmin is None:
            sub.append("pontilhado: corte do filtrar")
        return titulo, sub + notas

    def arquivo(self, fixos, valores, escala, te=False, sem_xmax=False):
        """O nome da figura: as partes fixas dela e cada opcao fora do padrao
        (nos repetitivos, so as que mudam a figura deles: o corte, os picos, o
        HIST_ERRO_ATE e um --xmax abaixo deles - ignorado - nao mudam)."""
        op = self.op
        partes = []
        if "especie" in fixos:
            partes.append(fixos["especie"])
        elif op.especies:
            partes.append("-".join(op.especies))
        if "nivel" in fixos:
            partes.append(fixos["nivel"])
        elif op.niveis_explicito:
            partes.append("-".join(op.niveis))
        if valores["filtro"] in (["filtrado"], ["exclusivos"], ["repetitivo"]):
            partes.append(valores["filtro"][0])
        elif len(valores["filtro"]) > 1:
            partes.append("-vs-".join(valores["filtro"]))
        if op.compara not in (["especie", "filtro"], ["especie"],
                              ["nivel", "filtro"], ["nivel"]):
            partes.append("compara-" + "-".join(op.compara))
        if op.ks:
            partes.append("k" + "-".join(map(str, op.ks)))
        if op.scaleds:
            partes.append("sc" + "-".join(map(str, op.scaleds)))
        if op.unidadey == "abundancia":
            partes.append("distintos")
        if op.normaliza != "nenhum":
            partes.append("norm-" + op.normaliza)
        if escala == "linear":
            partes.append("ylinear")
        if op.xmax is not None and not sem_xmax:
            partes.append("xmax" + num_curto(op.xmax))
        if escala == "linear" and op.ymax is not None:
            partes.append("ymax" + num_curto(op.ymax))
        if (not te and op.erro_ate != ERRO_ATE_PADRAO
                and (escala == "linear" or op.normaliza == "pico")):
            partes.append("erro" + num_curto(op.erro_ate))
        if op.tipo == "area":
            partes.append("area")
        if op.paleta != "degrade":
            partes.append(op.paleta)
        if op.corte and not te:
            partes.append("corte")
        if not op.picos and not te:
            partes.append("sempicos")
        return self.base + "".join("_" + p for p in partes) + ".png"

    # -- escrita
    def grava(self):
        self.fh_pontos.close()
        pasta = self.pasta
        colf = ("id", "arquivo", "titulo", "subtitulo", "xlab", "ylab", "escalay", "escalax",
                "xmin", "xmax", "tipo", "leg_cor", "leg_d2", "d2_tipo", "italico_cor",
                "italico_d2", "mostra_cor", "mostra_d2", "largura", "altura", "n_curvas")
        tabelas = {
            "figuras.tsv": (colf, [tuple(f[c] for c in colf) for f in self.figuras]),
            "curvas.tsv": (("figura", "curva", "ordem", "cor_chave", "cor_rotulo", "cor_hex",
                            "d2_chave", "d2_rotulo", "d2_valor"), self.curvas),
            "marcas.tsv": (("figura", "k", "scaled", "curva", "cor_chave", "tipo", "x", "y",
                            "rotulo"), self.marcas),
            "cortes.tsv": (("figura", "k", "scaled", "x", "cor_hex", "rotulo", "vjust"),
                           self.cortes),
        }
        for nome, (cab, linhas) in tabelas.items():
            with (pasta / nome).open("w", encoding="utf-8") as fh:
                fh.write("\t".join(cab) + "\n")
                for ln in linhas:
                    campos = [str(x) for x in ln]
                    if any(("\t" in x or "\n" in x) for x in campos):
                        raise PipelineError(f"campo com TAB/quebra de linha em {nome}")
                    fh.write("\t".join(campos) + "\n")


# ------------------------------------------------------------------ main --
def main() -> int:
    try:
        return executa()
    except PipelineError as exc:
        print(f"ERROR [hist] {exc}", file=sys.stderr)
        return 2


def executa() -> int:
    p = argparse.ArgumentParser(description="O plano das figuras do espectro de k-mers.")
    p.add_argument("--tabela", type=Path, help="a tabela do hist_kmers.py")
    p.add_argument("--base", help="caminho das figuras sem o .png (hist_kmers)")
    p.add_argument("--saida-dir", type=Path, help="onde gravar as quatro tabelas do plano")
    p.add_argument("--so-validar", action="store_true",
                   help="so confere as opcoes e imprime CHAVE=valor (o ./kamces usa)")
    p.add_argument("--raizes", nargs="*", default=[], help="o SPECIES do config")
    p.add_argument("--referencia", default="spontaneum")
    p.add_argument("--cortes", default="", help="o FILTRO_MIN do config")
    p.add_argument("--cortes-ck", default="",
                   help="o FILTRO_CK do config (o corte calculado, por catalogo e k)")
    p.add_argument("--config-ks", default="", help="o KS do config (confere o --ks)")
    p.add_argument("--config-scaleds", default="", help="o SCALEDS do config")
    p.add_argument("--niveis", default="",
                   help="completo, uniformizado, metade, quarto, normalizado")
    p.add_argument("--catalogos", default="",
                   help="normal, filtrado, exclusivos ou ambos (normal e filtrado); lista vale")
    p.add_argument("--compara", default="",
                   help="o que vira curva: especie, nivel, filtro (ate duas, com +)")
    p.add_argument("--grid", default="",
                   help="atalho: tipo (especie+filtro) ou especie (nivel+filtro)")
    p.add_argument("--tipo", default="", help="linhas ou area")
    p.add_argument("--paleta", default="",
                   help=PALETAS_VALIDAS)
    p.add_argument("--escalay", default="", help="log, linear ou ambos")
    p.add_argument("--unidadey", default="", help="abundanciaxdistintos ou abundancia")
    p.add_argument("--normaliza", default="", help="nenhum, soma ou pico")
    p.add_argument("--especies", default="", help="so estas especies")
    p.add_argument("--ks", default="", help="so estes k")
    p.add_argument("--scaleds", default="", help="so estes scaled")
    p.add_argument("--xmax", default="", help="limite do eixo x")
    p.add_argument("--ymax", default="", help="limite do eixo y (so no linear)")
    p.add_argument("--erro-ate", default="", help="abundancia ate onde e erro (padrao 10)")
    p.add_argument("--corte", action="store_true", help="linhas do FILTRO_MIN")
    p.add_argument("--picos", default="", help="marca os picos de cada curva: sim (padrao) ou nao")
    a = p.parse_args()
    op = opcoes(a)

    if a.so_validar:
        saida = {
            "NIVEIS": " ".join(op.niveis), "CATALOGOS": " ".join(op.filtros),
            "COMPARA": "+".join(op.compara), "TIPO": op.tipo, "PALETA": op.paleta,
            "ESCALAY": op.escalay, "UNIDADEY": op.unidadey, "NORMALIZA": op.normaliza,
            "ESPECIES": " ".join(op.especies), "KS": " ".join(map(str, op.ks)),
            "SCALEDS": " ".join(map(str, op.scaleds)),
            "XMAX": "" if op.xmax is None else f"{op.xmax:g}",
            "YMAX": "" if op.ymax is None else f"{op.ymax:g}",
            "ERRO_ATE": "" if op.erro_ate == ERRO_ATE_PADRAO else f"{op.erro_ate:g}",
            "CORTE": "1" if op.corte else "",
            "PICOS": "" if op.picos else "nao",
            "TIPOS": " ".join(tipos_de_leitura(op)),
        }
        for k, v in saida.items():
            print(f"{k}={v}")
        for linha in resumo(op):
            print(f"RESUMO={linha}")
        return 0

    if not (a.tabela and a.base and a.saida_dir):
        raise PipelineError("--tabela, --base e --saida-dir sao obrigatorios (ou --so-validar)")
    if not a.tabela.is_file():
        raise PipelineError(f"tabela nao existe: {a.tabela}")
    log("plano", f"compara {'+'.join(op.compara)}; niveis {', '.join(op.niveis)}; "
                 f"catalogos {', '.join(op.filtros)}; paleta {op.paleta}; tipo {op.tipo}; "
                 f"y {op.unidadey} ({op.escalay}); normaliza {op.normaliza}")
    dados, na_tabela = le_tabela(a.tabela, op)
    subst = referencia(dados, op)
    if not dados:
        tem = sorted({f"{TIPO_DO_NIVEL[n]}{SUFIXO_FILTRO[f]}" for _s, n, f in na_tabela})
        raise PipelineError(
            "nada na tabela casa com o pedido "
            f"(niveis {', '.join(op.niveis)}; catalogos {', '.join(op.filtros)}"
            + (f"; especies {', '.join(op.especies)}" if op.especies else "")
            + (f"; k {op.ks}" if op.ks else "") + (f"; scaled {op.scaleds}" if op.scaleds else "")
            + f").\n  A tabela tem os tipos: {', '.join(tem) or '(nenhum)'}. Ela so guarda o "
            "que foi lido quando foi gerada - rode sem --so-plot para ler o resto.")
    # PEDIU OS DOIS E SO HA UM: e erro, nao aviso. Antes saiam as figuras so
    # com os normais, com o nome de sempre, e o aviso ficava perdido no log -
    # para quem pediu a comparacao, parecia que o --catalogos nao funcionava.
    tem = sorted({f"{TIPO_DO_NIVEL[n]}{SUFIXO_FILTRO[f]}" for _s, n, f in na_tabela})
    filtro_nos_dados = {f for _s, _n, f in dados}
    for f in op.filtros:
        if f in filtro_nos_dados:
            continue
        quais = {"filtrado": "FILTRADOS", "normal": "SEM FILTRO",
                 "exclusivos": "EXCLUSIVOS", "repetitivo": "REPETITIVOS"}[f]
        como = ("{especie}_uniformizado_filtrado_exclusivos_{k}_scaled{N}.sig (ou\n"
                "  _normalizado_): o ./kamces exclusivos faz (depois do ./kamces filtrar)."
                if f == "exclusivos" else
                "{especie}[_uniformizado...]_filtrado_repetitivo_{k}_scaled{N}.sig: o\n"
                "  ./kamces filter-TE faz."
                if f == "repetitivo" else
                "{especie}[_uniformizado...]_filtrado_{k}_scaled{N}.sig: o ./kamces filtrar\n"
                "  faz.")
        raise PipelineError(
            f"--catalogos pediu os catalogos {quais}, e nenhum deles esta na tabela"
            + (f" para especies {', '.join(op.especies)}" if op.especies else "")
            + f".\n  A tabela tem: {', '.join(tem) or '(nada)'}.\n"
            "  Ela so guarda o que foi lido quando foi gerada. Com --so-plot, rode de novo SEM\n"
            "  ele, para o hist ler os .sig. Se ainda assim faltarem, eles nao estao no disco\n"
            "  como " + como)
    if op.filtros == ["exclusivos"] and any(not existe(n, "exclusivos") for n in op.niveis):
        log("aviso", "so os exclusivos foram pedidos, e eles so existem no uniformizado e "
                     "no normalizado: "
                     + ", ".join(n for n in op.niveis if not existe(n, "exclusivos"))
                     + " fica(m) sem curva")
    faltam = sorted({(n, f) for n in op.niveis for f in op.filtros if existe(n, f)}
                    - {(n, f) for _s, n, f in dados})
    for n, f in faltam:
        log("aviso", f"nenhum catalogo {n}{'' if f == 'normal' else ' ' + f} na tabela "
                     "(nao lido, ou ainda nao existe) - fica de fora")
    figs = Figuras(dados, subst, op, a.base, a.saida_dir)
    figs.monta()
    figs.grava()
    for f in figs.figuras:
        eixo = (f"x de {f['xmin']} a {f['xmax']}, em log" if f["escalax"] == "log"
                else f"x ate {f['xmax']}")
        log("figura", f"{Path(f['arquivo']).name}: {f['resumo_curvas']}; {eixo}")
    # (so os repetitivos: nenhum pico - e a tabela de picos de outra rodada,
    # com o mesmo nome, nao e trocada por uma vazia)
    if op.picos and figs.picos_tab:
        tab = Path(a.base + "_picos.tsv")
        figs.grava_picos(tab)
        log("picos", f"{len(figs.marcas)} marca(s) nas figuras; a tabela: {tab}")
    log("fim", f"{len(figs.figuras)} figura(s), {figs.n_pontos} ponto(s) em {a.saida_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
