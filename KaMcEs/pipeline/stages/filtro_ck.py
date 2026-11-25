#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
filtro_ck.py - o corte do ./kamces filtrar, calculado do histograma.

Para cada catalogo e k:

    Ck    = o 1o maximo depois do erro do espectro (o ● das figuras do hist),
            na tabela do hist do MENOR scaled que existir:
            HIST_DIR/hist_kmers_{catalogo}_{k}_scaled{N}.tsv  (./kamces hist --tabela)
    corte = teto(FRACAO x Ck)            (FILTRO_FRACAO_CK; padrao 0,30)

e o filtro deixa so abundancia >= corte. Um corte por catalogo e k, o mesmo em
todos os scaled: o k-mer que fica no scaled 500 fica tambem no 50 (os esbocos
continuam aninhados). O teto e a traducao exata de "abundancia >= 30% de Ck"
para abundancia inteira.

O Ck sai do MESMO detector que marca o ● nas figuras (hist_plano.picos_da_curva),
na mesma curva: y = abundancia x k-mers distintos, o padrao do hist. Num
catalogo fundido de varias acessoes, o 1o maximo e o pico "privado", na
profundidade de UMA acessao.

    python3 filtro_ck.py --tabelas-dir HIST_DIR --catalogos "officinarum officinarum_normalizado" \\
        --ks 19 31 --scaleds 50 200 --fracao 0.30 [--config config.sh] [--erro-ate 10]

Saida (stdout), uma linha por catalogo e k:  catalogo k scaled Ck corte motivo
("-" no campo que nao se aplica: scaled, Ck e corte quando nao deu - sem tabela,
ou sem 1o maximo -, e o motivo quando deu).
Com --config, os cortes calculados vao para o bloco FILTRO_CK do config.sh -
fundidos com os que ja estavam la (de outros catalogos ou k) e gravados de uma
vez (arquivo temporario e troca), sem tocar no resto do arquivo.
"""
from __future__ import annotations

import argparse
import datetime
import math
import os
import re
import sys
import tempfile
from decimal import Decimal, InvalidOperation
from pathlib import Path

AQUI = Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI))

import hist_kmers as hk                          # noqa: E402
import hist_plano as hp                          # noqa: E402

INICIO = "# >>> FILTRO_CK"
FIM = "# <<< FILTRO_CK"
# as linhas da tabela de comentario do bloco: catalogo k scaled Ck fracao corte data
R_LINHA = re.compile(r"^#\s{3}(\S+)\s+(\d+)\s+(\d+)\s+(\d+)\s+([\d.]+)\s+(\d+)\s+(\S+)\s*$")
R_VAR = re.compile(r'^FILTRO_CK="([^"]*)"\s*$')
R_ENTRADA = re.compile(r"^(?P<nome>.+)_(?P<k>\d+)=(?P<corte>\d+)$")


class Erro(RuntimeError):
    pass


def info(msg, nivel="INFO"):
    print(f"{nivel} [filtro] {msg}", file=sys.stderr, flush=True)


def palavras(valores):
    return [x for v in valores or [] for x in re.split(r"[,+\s]+", v) if x]


def corte_de(ck, fracao: Decimal) -> int:
    """teto(fracao x Ck), em decimal: 0,30 x 20 tem de dar 6, e nao 7 (em
    ponto flutuante 0.3 * 20 = 6.000000000000001)."""
    return max(1, int(math.ceil(fracao * Decimal(int(ck)))))


def le_espectro(caminho: Path):
    """(xs, n) de uma tabela do hist_kmers.py, em ordem de abundancia."""
    pares = []
    with caminho.open(encoding="utf-8") as fh:
        cab = fh.readline().rstrip("\n").split("\t")
        try:
            ia, inn = cab.index("abundancia"), cab.index("n_kmers")
        except ValueError:
            raise Erro(f"{caminho.name}: sem as colunas abundancia/n_kmers") from None
        for linha in fh:
            p = linha.rstrip("\n").split("\t")
            if len(p) > max(ia, inn):
                pares.append((float(p[ia]), float(p[inn])))
    pares.sort()
    return [x for x, _ in pares], [v for _, v in pares]


def calcula(tabelas_dir: Path, nome, k, scaleds, fracao, erro_ate):
    """{'scaled', 'ck', 'corte', 'motivo'} de um catalogo e k."""
    for sc in sorted(scaleds):
        tab = tabelas_dir / hk.nome_tabela(nome, k, sc)
        if not (tab.is_file() and tab.stat().st_size > 0):
            continue
        xs, ns = le_espectro(tab)
        massa = [x * v for x, v in zip(xs, ns)]
        ck = hp.picos_da_curva(xs, massa, erro_ate)["primeiro"]
        if ck is None:
            return {"scaled": sc, "ck": None, "corte": None,
                    "motivo": f"sem 1o maximo depois do erro em {tab.name}"}
        return {"scaled": sc, "ck": ck, "corte": corte_de(ck, fracao), "motivo": ""}
    return {"scaled": None, "ck": None, "corte": None,
            "motivo": "sem tabela do hist (" + hk.nome_tabela(nome, k, "{N}") + ")"}


# --------------------------------------------------------------- o config --
def le_bloco(texto: str):
    """(linhas antes, linhas do bloco, linhas depois) - bloco vazio se nao ha.
    Marca solta ou repetida e erro: nesse caso o config nao e tocado."""
    linhas = texto.splitlines(keepends=True)
    ini = [i for i, li in enumerate(linhas) if li.rstrip("\n").startswith(INICIO)]
    fim = [i for i, li in enumerate(linhas) if li.rstrip("\n").startswith(FIM)]
    if not ini and not fim:
        return linhas, [], []
    if len(ini) != 1 or len(fim) != 1 or fim[0] < ini[0]:
        raise Erro(f"o config tem as marcas do bloco FILTRO_CK fora de ordem ou repetidas "
                   f"({len(ini)} '{INICIO}', {len(fim)} '{FIM}'): conserte a mao - nada "
                   "foi gravado")
    return linhas[:ini[0]], linhas[ini[0]:fim[0] + 1], linhas[fim[0] + 1:]


def entradas_do_bloco(bloco):
    """{(nome, k): {'corte', 'scaled', 'ck', 'fracao', 'data'}} do bloco anterior."""
    saida = {}
    for li in bloco:
        li = li.rstrip("\n")
        m = R_VAR.match(li)
        if m:
            for e in m.group(1).split():
                me = R_ENTRADA.match(e)
                if me:
                    chave = (me["nome"], int(me["k"]))
                    saida.setdefault(chave, {}).update(corte=int(me["corte"]))
            continue
        m = R_LINHA.match(li)
        if m:
            chave = (m.group(1), int(m.group(2)))
            saida.setdefault(chave, {}).update(
                scaled=int(m.group(3)), ck=int(m.group(4)), fracao=m.group(5),
                data=m.group(7), corte_tab=int(m.group(6)))
    # so vale o que tem corte na variavel (a tabela de comentario e so leitura)
    return {c: v for c, v in saida.items() if "corte" in v}


def monta_bloco(entradas, fracao_atual):
    hoje = datetime.date.today().isoformat()
    w = max([len("catalogo")] + [len(n) for n, _k in entradas])
    out = [f"{INICIO} - escrito pelo ./kamces filtrar; nao edite entre as marcas\n",
           "# corte = teto(fracao x Ck), Ck = 1o maximo depois do erro do espectro (o\n",
           "# circulo das figuras do hist), na tabela do menor scaled; fica so abundancia\n",
           f"# >= corte. Fracao atual: {fracao_atual}\n",
           f"#   {'catalogo':<{w}}  {'k':>3}  {'scaled':>6}  {'Ck':>6}  {'fracao':>6}  "
           f"{'corte':>5}  calculado\n"]
    for (nome, k) in sorted(entradas):
        e = entradas[(nome, k)]
        if "ck" in e and "scaled" in e:
            out.append(f"#   {nome:<{w}}  {k:>3}  {e['scaled']:>6}  {e['ck']:>6}  "
                       f"{e.get('fracao', '?'):>6}  {e['corte']:>5}  {e.get('data', hoje)}\n")
    valores = " ".join(f"{n}_{k}={entradas[(n, k)]['corte']}" for n, k in sorted(entradas))
    out.append(f'FILTRO_CK="{valores}"\n')
    out.append(f"{FIM}\n")
    return out


def grava_config(caminho: Path, novos, fracao_txt):
    alvo = Path(os.path.realpath(caminho))      # um config ligado continua ligado
    texto = alvo.read_text(encoding="utf-8")
    antes, bloco, depois = le_bloco(texto)
    entradas = entradas_do_bloco(bloco)
    hoje = datetime.date.today().isoformat()
    for chave, r in novos.items():
        entradas[chave] = {"corte": r["corte"], "scaled": r["scaled"], "ck": r["ck"],
                           "fracao": fracao_txt, "data": hoje}
    novo_bloco = monta_bloco(entradas, fracao_txt)
    if not bloco:                               # primeira vez: no fim do arquivo
        if antes and not antes[-1].endswith("\n"):
            antes[-1] += "\n"
        antes = antes + ["\n"]
    conteudo = "".join(antes + novo_bloco + depois)
    modo = alvo.stat().st_mode & 0o7777
    fd, tmp = tempfile.mkstemp(prefix=".config.", suffix=".parcial", dir=str(alvo.parent))
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write(conteudo)
        os.chmod(tmp, modo)
        os.replace(tmp, alvo)
    finally:
        if os.path.exists(tmp):
            os.unlink(tmp)
    return len(entradas)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tabelas-dir", type=Path, required=True,
                    help="HIST_DIR: as tabelas por catalogo do ./kamces hist --tabela.")
    ap.add_argument("--catalogos", nargs="+", required=True,
                    help="Os nomes dos catalogos (sem _{k}_scaled{N}.sig).")
    ap.add_argument("--ks", nargs="+", required=True)
    ap.add_argument("--scaleds", nargs="+", required=True)
    ap.add_argument("--fracao", default="0.30", help="A fracao do Ck (padrao 0,30).")
    ap.add_argument("--erro-ate", default="",
                    help="Ate onde procurar o pico de erro (o HIST_ERRO_ATE; padrao 10).")
    ap.add_argument("--config", type=Path, default=None,
                    help="Grava os cortes no bloco FILTRO_CK deste config.sh.")
    a = ap.parse_args()
    try:
        fracao_txt = str(a.fracao).strip().replace(",", ".")
        try:
            fracao = Decimal(fracao_txt)
        except InvalidOperation:
            raise Erro(f"FILTRO_FRACAO_CK invalido: '{a.fracao}'") from None
        if not Decimal(0) < fracao <= Decimal(1):
            raise Erro(f"FILTRO_FRACAO_CK precisa estar entre 0 e 1 (veio {a.fracao})")
        erro_ate = float(a.erro_ate) if str(a.erro_ate).strip() else hp.ERRO_ATE_PADRAO
        nomes = list(dict.fromkeys(palavras(a.catalogos)))
        ks = [int(x) for x in palavras(a.ks)]
        scaleds = [int(x) for x in palavras(a.scaleds)]
        res = {}
        for nome in nomes:
            for k in ks:
                res[(nome, k)] = calcula(a.tabelas_dir, nome, k, scaleds, fracao, erro_ate)
        # campo vazio sai como "-": o read do bash, com IFS de tabulacao, junta
        # tabulacoes seguidas e os campos andariam de lugar
        for (nome, k), r in res.items():
            print("\t".join(str(v) for v in (
                nome, k, r["scaled"] or "-", r["ck"] or "-", r["corte"] or "-",
                r["motivo"] or "-")))
        bons = {c: r for c, r in res.items() if r["corte"] is not None}
        if a.config is not None and bons:
            n = grava_config(a.config, bons, fracao_txt)
            info(f"{len(bons)} corte(s) gravado(s) no bloco FILTRO_CK de {a.config} "
                 f"({n} no total)")
        return 0
    except Erro as exc:
        print(f"ERROR [filtro] {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
