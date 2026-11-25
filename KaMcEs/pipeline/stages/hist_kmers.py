#!/usr/bin/env python3
"""
Extrai o espectro de abundancia de k-mers dos .sig para um TSV que o R plota.

Para cada assinatura: quantos k-mers distintos aparecem 1x, 2x, 3x... E a
contagem por abundancia, que e o que o .sig guarda em 'abundances'.

EM FLUXO. So a lista de abundancias de cada .sig e lida, aos pedacos
(sigfluxo.py): a memoria nao depende do tamanho do catalogo, e o sourmash nem
e importado. Antes, cada catalogo era carregado inteiro pela API do sourmash -
6 a 7 vezes o tamanho do .sig em RAM.

QUAIS CATALOGOS (--catalogos). O tipo sai do nome:
    {especie}_{k}_scaled{N}.sig                         normal
    {especie}_uniformizado_{k}_scaled{N}.sig            uniformizado
    {especie}_uniformizado_metade_{k}_scaled{N}.sig     metade
    {especie}_uniformizado_quarto_{k}_scaled{N}.sig     quarto
    {especie}_normalizado_{k}_scaled{N}.sig             normalizado (ligacao para
                                                        CATALOGS_NORM_DIR)
e qualquer um deles com _filtrado antes do _{k} (o ./kamces filtrar). A
referencia (spontaneum) nao tem _uniformizado: quando o uniformizado e pedido,
o normal dela e lido no lugar - ele E o uniformizado dela.

OS EXCLUSIVOS (./kamces exclusivos) entram como uniformizado_exclusivos e
normalizado_exclusivos:
    {especie}_uniformizado_filtrado_exclusivos_{k}_scaled{N}.sig
    {especie}_normalizado_filtrado_exclusivos_{k}_scaled{N}.sig
o filtrado da especie menos os do mesmo nivel das outras - inclusive o da
referencia, que ja nasce com _uniformizado (ou _normalizado) no nome.

OS REPETITIVOS (./kamces filter-TE) entram como {tipo}_repetitivo, em
qualquer nivel que o filter-TE fez:
    {especie}_uniformizado_filtrado_repetitivo_{k}_scaled{N}.sig
    {especie}_normalizado_filtrado_repetitivo_{k}_scaled{N}.sig
SEM TETO: eles sao so a cauda (abundancia > FILTRO_TE), e o que passa de
--max-abundancia e justamente o que tem mais copias - entra inteiro.

    python3 hist_kmers.py --catalogs-dir <pasta> --saida hist.tsv \\
        --ks 19 31 --scaled 50 100 --raizes "officinarum robustum ..." \\
        --catalogos "normal metade metade_filtrado uniformizado_exclusivos"

Saida: catalogo especie tipo filtrado k scaled abundancia n_kmers
       (catalogo = o nome do arquivo sem _{k}_scaled{N}.sig; especie = a raiz;
        filtrado: 0 sem filtro, 1 filtrado, 2 exclusivo, 3 repetitivo)

UMA TABELA POR .sig (./kamces hist --tabela). Com --um, le UM arquivo e grava
so a tabela dele - no mesmo formato e com as mesmas linhas que ele teria na
tabela unica:

    python3 hist_kmers.py --um <pasta>/officinarum_uniformizado_31_scaled200.sig \\
        --saida <hist>/hist_kmers_officinarum_uniformizado_31_scaled200.tsv \\
        --raizes "officinarum robustum ..."

A gravacao e atomica (um .parcial, renomeado no fim): tarefa que morre no meio
nao deixa tabela com cara de pronta. Um .sig sem abundancia, ilegivel ou de k
errado e ERRO aqui (na tabela unica ele so e pulado): a tarefa aparece como
falha no ./kamces monitorar. Quem lista o que falta e junta as tabelas e o
hist_tabelas.py.
"""
from __future__ import annotations

import argparse
import os
import re
import sys
from pathlib import Path

AQUI = Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI))

import sigfluxo                                  # noqa: E402

TIPOS = ("normal", "uniformizado", "metade", "quarto", "normalizado")
# normalizado: a normalizacao digital, que entra em CATALOGS_DIR por ligacao
# com o nome {especie}_normalizado_{k}_scaled{N}.sig (./kamces, liga_normalizados)
SUFIXO_TIPO = {"": "normal", "_uniformizado": "uniformizado",
               "_uniformizado_metade": "metade", "_uniformizado_quarto": "quarto",
               "_normalizado": "normalizado"}
# O filtro de cada catalogo, como vai na coluna `filtrado` da tabela.
FILTRO_COD = {"normal": 0, "filtrado": 1, "exclusivos": 2, "repetitivo": 3}
SUFIXO_FILTRO = {"normal": "", "filtrado": "_filtrado", "exclusivos": "_exclusivos",
                 "repetitivo": "_repetitivo"}
# Os exclusivos que o hist le: os do uniformizado e os do normalizado (os dois
# que servem de referencia ao sliding); os repetitivos, em qualquer nivel que o
# ./kamces filter-TE fez.
NIVEIS_EXCLUSIVOS = ("uniformizado", "normalizado")
VALIDOS = (set(TIPOS) | {t + "_filtrado" for t in TIPOS}
           | {t + "_exclusivos" for t in NIVEIS_EXCLUSIVOS}
           | {t + "_repetitivo" for t in TIPOS})

# Os nomes: o catalogo e a tabela dele (uma por .sig, ./kamces hist --tabela)
R_SIG = re.compile(r"^(?P<nome>.+)_(?P<k>\d+)_scaled(?P<sc>\d+)\.sig$")
R_TABELA = re.compile(r"^hist_kmers_(?P<nome>.+)_(?P<k>\d+)_scaled(?P<sc>\d+)\.tsv$")
CABECALHO = ("catalogo", "especie", "tipo", "filtrado", "k", "scaled",
             "abundancia", "n_kmers")


class PipelineError(RuntimeError):
    pass


class Pulado(RuntimeError):
    """Um .sig que nao da tabela (sem abundancia, ilegivel, k errado)."""


def log(etapa, msg):
    print(f"INFO [{etapa}] {msg}", file=sys.stderr, flush=True)


def nome_tabela(nome, k, sc):
    """officinarum_uniformizado, 31, 200 -> hist_kmers_officinarum_uniformizado_31_scaled200.tsv"""
    return f"hist_kmers_{nome}_{k}_scaled{sc}.tsv"


def lista_int(valores, rotulo):
    saida, vistos = [], set()
    for bruto in valores:
        for pedaco in re.split(r"[,\s]+", bruto):
            pedaco = pedaco.strip()
            if not pedaco:
                continue
            n = int(pedaco)
            if n not in vistos:
                saida.append(n); vistos.add(n)
    if not saida:
        raise PipelineError(f"{rotulo} vazio")
    return saida


def palavras(valores):
    saida = []
    for bruto in valores or []:
        for x in re.split(r"[,+\s]+", bruto):
            if x and x not in saida:
                saida.append(x)
    return saida


def classifica(nome, raizes):
    """'officinarum_uniformizado_metade_filtrado' -> ('officinarum', 'metade',
    'filtrado'); 'robustum_uniformizado_filtrado_exclusivos' -> ('robustum',
    'uniformizado', 'exclusivos'); 'barberi_normalizado_filtrado_repetitivo'
    -> ('barberi', 'normalizado', 'repetitivo'). None se o nome nao e de
    nenhuma raiz ou de nenhum dos tipos (um _valid, por exemplo)."""
    candidatas = [r for r in raizes if nome == r or nome.startswith(r + "_")]
    if not candidatas:
        return None
    raiz = max(candidatas, key=len)
    resto = nome[len(raiz):]
    filtro = "normal"
    if resto.endswith("_filtrado_exclusivos"):
        filtro, resto = "exclusivos", resto[: -len("_filtrado_exclusivos")]
    elif resto.endswith("_filtrado_repetitivo"):
        filtro, resto = "repetitivo", resto[: -len("_filtrado_repetitivo")]
    elif resto.endswith("_filtrado"):
        filtro, resto = "filtrado", resto[: -len("_filtrado")]
    tipo = SUFIXO_TIPO.get(resto)
    if tipo is None or (filtro == "exclusivos" and tipo not in NIVEIS_EXCLUSIVOS):
        return None
    return raiz, tipo, filtro


def valida_tipos(valores):
    """O --catalogos: os tipos pedidos (padrao: os de TIPOS, sem filtro)."""
    pedidos = palavras(valores) or list(TIPOS)
    errados = [x for x in pedidos if x not in VALIDOS]
    if errados:
        raise PipelineError(f"--catalogos: {', '.join(errados)} "
                            f"(validos: {', '.join(TIPOS)}, as versoes _filtrado e "
                            "_repetitivo, uniformizado_exclusivos e "
                            "normalizado_exclusivos)")
    return set(pedidos)


def regra_de_entrada(pedidos, referencia):
    """Quem entra: o tipo pedido; e o normal da referencia, quando o
    uniformizado (dela) e pedido."""
    def entra(info):
        raiz, tipo, filtro = info
        chave = tipo + SUFIXO_FILTRO[filtro]
        if chave in pedidos:
            return True
        # o normal da referencia faz o papel do uniformizado dela (o exclusivo
        # dela ja tem _uniformizado no nome; o repetitivo tambem, mas o do
        # completo serve quando so ele existe - o corte do filter-TE e um so)
        return (raiz == referencia and tipo == "normal" and filtro != "exclusivos"
                and ("uniformizado" + SUFIXO_FILTRO[filtro]) in pedidos)

    def substituto(info):
        """O normal da referencia que so entra no lugar do uniformizado dela."""
        raiz, tipo, filtro = info
        return (raiz == referencia and tipo == "normal" and filtro != "exclusivos"
                and (tipo + SUFIXO_FILTRO[filtro]) not in pedidos
                and ("uniformizado" + SUFIXO_FILTRO[filtro]) in pedidos)
    entra.substituto = substituto
    entra.referencia = referencia
    return entra


def candidatos(pasta, padrao, glob):
    """(arquivo, nome, k, scaled) de cada arquivo da pasta que casa o padrao."""
    for arq in sorted(Path(pasta).glob(glob)):
        m = padrao.match(arq.name)
        if m:
            yield arq, m["nome"], int(m["k"]), int(m["sc"])


def seleciona(cands, ks, scaleds, raizes, entra, especies=None):
    """Os do pedido: k e scaled, tipo (entra) e, se dadas, as especies."""
    escolhidos = []
    for arq, nome, k, sc in cands:
        if k not in ks or sc not in scaleds:
            continue
        info = classifica(nome, raizes)
        if info is None or not entra(info):
            continue
        if especies and info[0] not in especies:
            continue
        escolhidos.append((arq, nome, k, sc, info))
    # O SUBSTITUTO SO QUANDO PRECISA: com o uniformizado de verdade da
    # referencia ali (o {ref}_uniformizado_filtrado do ./kamces filtrar), o
    # normal dela nao precisa ser lido no lugar dele.
    sub = getattr(entra, "substituto", None)
    if sub is None:
        return escolhidos
    reais = {(info[2], k, sc) for _a, _n, k, sc, info in escolhidos
             if info[0] == entra.referencia and info[1] == "uniformizado"}
    return [x for x in escolhidos
            if not (sub(x[4]) and (x[4][2], x[2], x[3]) in reais)]


def aplica_sample(arquivos, sample, exige=True, quieto=False):
    """--sample: escolhe QUAIS CATALOGOS entram, antes de abrir qualquer .sig.
    Um numero = os N primeiros nomes, em ordem alfabetica - de proposito: "os
    2 primeiros" tem que dar os MESMOS 2 toda vez. Nomes = esses (com exige,
    nome que nao existe e erro)."""
    if not sample:
        return arquivos
    nomes = list(dict.fromkeys(nome for _a, nome, _k, _s, _i in arquivos))
    bruto = str(sample).strip()
    if bruto.isdigit():
        n = int(bruto)
        if n <= 0:
            raise PipelineError("--sample precisa ser > 0")
        escolha = nomes[:n]
    else:
        escolha = [x for x in re.split(r"[,+\s]+", bruto) if x]
        faltando = [x for x in escolha if x not in nomes]
        if faltando and exige:
            log("erro", f"--sample: nao achei {', '.join(faltando)}")
            log("erro", f"existem {len(nomes)}: {', '.join(nomes[:8])}"
                        + (" ..." if len(nomes) > 8 else ""))
            raise PipelineError("--sample nao casou com nenhum catalogo")
        escolha = [x for x in escolha if x in nomes]
    if not quieto:
        log("sample", f"{len(escolha)} de {len(nomes)} catalogo(s): {', '.join(escolha)}")
    quais = set(escolha)
    return [x for x in arquivos if x[1] in quais]


def le_sig(arq, k):
    """(contagem por abundancia, n de hashes) de um .sig, ou Pulado com o motivo."""
    k_arq = sigfluxo.ksize_de(arq)
    if k_arq is not None and k_arq != k:
        raise Pulado(f"o nome diz k={k} e o arquivo, ksize={k_arq}")
    try:
        lido = sigfluxo.conta_abundancias(arq)
    except (OSError, sigfluxo.ErroSig) as exc:
        raise Pulado(f"nao consegui ler ({exc})") from exc
    if lido is None:
        raise Pulado("sem abundancia (sketch sem track_abundance)")
    return lido


def teto_de(info, max_ab):
    """O teto da tabela deste catalogo: o --max-abundancia, menos nos
    REPETITIVOS (./kamces filter-TE), que entram inteiros - eles sao a cauda,
    e o que passa do teto e o que tem mais copias."""
    return None if info[2] == "repetitivo" else max_ab


def escreve(fh, nome, info, k, sc, cont, max_ab):
    """As linhas de um catalogo. NADA DE EMPILHAR NO ULTIMO BALDE: a cauda
    acima do maximo e descartada (max_ab None: nada e). Devolve (linhas,
    hashes acima do maximo)."""
    raiz, tipo, filtro = info
    linhas = 0
    for ab in sorted(cont):
        if max_ab is not None and ab > max_ab:
            continue
        fh.write(f"{nome}\t{raiz}\t{tipo}\t{FILTRO_COD[filtro]}\t{k}\t{sc}\t"
                 f"{ab}\t{cont[ab]}\n")
        linhas += 1
    acima = 0 if max_ab is None else sum(v for ab, v in cont.items() if ab > max_ab)
    return linhas, acima


def main() -> int:
    try:
        return executa()
    except PipelineError as exc:
        print(f"ERROR [hist] {exc}", file=sys.stderr)
        return 1


def uma_tabela(a) -> int:
    """--um: a tabela de UM .sig, gravada sozinha (./kamces hist --tabela)."""
    arq = a.um
    m = R_SIG.match(arq.name)
    if not m:
        raise PipelineError(f"{arq.name}: fora do padrao {{nome}}_{{k}}_scaled{{N}}.sig")
    nome, k, sc = m["nome"], int(m["k"]), int(m["sc"])
    raizes = palavras(a.raizes)
    info = classifica(nome, raizes)
    if info is None:
        raise PipelineError(f"{arq.name}: '{nome}' nao e de nenhuma especie do SPECIES "
                            f"({' '.join(raizes)}) num tipo conhecido")
    if not arq.is_file():
        raise PipelineError(f"{arq} nao existe")
    try:
        cont, n_hashes = le_sig(arq, k)
    except Pulado as exc:
        raise PipelineError(f"{arq.name}: {exc}") from exc
    saida = a.saida
    saida.parent.mkdir(parents=True, exist_ok=True)
    # o pid no nome: duas submissoes do mesmo --tabela nao escrevem no mesmo .parcial
    parcial = saida.with_name(f"{saida.name}.{os.getpid()}.parcial")
    try:
        with parcial.open("w", encoding="utf-8") as fh:
            fh.write("\t".join(CABECALHO) + "\n")
            linhas, acima = escreve(fh, nome, info, k, sc, cont,
                                    teto_de(info, a.max_abundancia))
        os.replace(parcial, saida)
    finally:
        if parcial.exists():
            parcial.unlink()
    extra = f", {acima} acima de {a.max_abundancia} (fora da tabela)" if acima else ""
    log("lido", f"{arq.name}: {n_hashes} hashes, {len(cont)} abundancias{extra}")
    log("fim", f"{linhas} linha(s) em {saida}")
    return 0


def executa() -> int:
    p = argparse.ArgumentParser(description="Espectro de abundancia dos catalogos.")
    p.add_argument("--catalogs-dir", type=Path, default=None)
    p.add_argument("--saida", type=Path, required=True)
    p.add_argument("--ks", nargs="+", default=None)
    p.add_argument("--scaled", nargs="+", default=None)
    p.add_argument("--raizes", nargs="+", required=True,
                   help="As especies (o SPECIES do config): o que vem depois "
                        "delas no nome diz o tipo do catalogo.")
    p.add_argument("--catalogos", nargs="+", default=None,
                   help="Tipos a ler: normal, uniformizado, metade, quarto, "
                        "normalizado, as versoes _filtrado e _repetitivo, "
                        "uniformizado_exclusivos e normalizado_exclusivos. "
                        "Padrao: os sem filtro.")
    p.add_argument("--referencia", default="spontaneum",
                   help="A especie sem _uniformizado: o normal dela faz esse papel.")
    p.add_argument("--sample", default=None,
                   help="Quantos catalogos ler, ou QUAIS. Um numero = os N "
                        "primeiros, em ordem alfabetica; nomes separados por "
                        "virgula = esses. Serve para ver como a figura ficou "
                        "sem ler todos os .sig, que e a parte cara.")
    p.add_argument("--max-abundancia", type=int, default=10000,
                   help="Abundancias acima disto sao DESCARTADAS do histograma "
                        "(nao empilhadas no ultimo balde, que criaria um pico "
                        "falso na borda). Padrao: 10000, como o `kat hist`. Os "
                        "repetitivos (filter-TE) nao tem teto: entram inteiros.")
    p.add_argument("--um", type=Path, default=None,
                   help="Le SO este .sig e grava a tabela dele em --saida "
                        "(./kamces hist --tabela; os outros filtros nao valem).")
    a = p.parse_args()

    if a.um is not None:
        return uma_tabela(a)
    if a.catalogs_dir is None or not a.ks or not a.scaled:
        raise PipelineError("--catalogs-dir, --ks e --scaled sao obrigatorios (ou --um)")

    ks = lista_int(a.ks, "--ks")
    scaleds = lista_int(a.scaled, "--scaled")
    raizes = palavras(a.raizes)
    pedidos = valida_tipos(a.catalogos)
    entra = regra_de_entrada(pedidos, a.referencia)
    arquivos = seleciona(candidatos(a.catalogs_dir, R_SIG, "*.sig"),
                         ks, scaleds, raizes, entra)
    if not arquivos:
        raise PipelineError(f"nenhum catalogo dos tipos {{{', '.join(sorted(pedidos))}}} "
                            f"em {a.catalogs_dir} para k={ks} scaled={scaleds}")
    arquivos = aplica_sample(arquivos, a.sample)

    log("plano", f"{len(arquivos)} arquivo(s), tipos {{{', '.join(sorted(pedidos))}}}")
    linhas = 0
    a.saida.parent.mkdir(parents=True, exist_ok=True)
    with a.saida.open("w", encoding="utf-8") as fh:
        fh.write("\t".join(CABECALHO) + "\n")
        for arq, nome, k, sc, info in arquivos:
            try:
                cont, n_hashes = le_sig(arq, k)
            except Pulado as exc:
                log("aviso", f"{arq.name}: {exc} - pulado")
                continue
            n, acima = escreve(fh, nome, info, k, sc, cont, teto_de(info, a.max_abundancia))
            linhas += n
            extra = f", {acima} acima de {a.max_abundancia} (fora do histograma)" if acima else ""
            log("lido", f"{arq.name}: {n_hashes} hashes, {len(cont)} abundancias{extra}")
    log("fim", f"{linhas} linha(s) em {a.saida}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
