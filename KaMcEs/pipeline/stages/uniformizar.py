#!/usr/bin/env python3
"""
Escolhe, por especie, o subconjunto de acessos cuja soma de bases mais se
aproxima do total de spontaneum.

Serve para o merge --uniformizado: o catalogo de spontaneum e o menor, e a
profundidade desigual desloca a contencao. Aqui as outras especies sao
reduzidas a um subconjunto de profundidade equivalente.

A escolha e por soma-de-subconjunto exata (programacao dinamica sobre bases
arredondadas a 0,1 Gbase), entao e determinista: a mesma tabela sempre da a
mesma lista. Empate na distancia e desempatado pelo MENOR numero de acessos e,
depois, pela ordem alfabetica dos SRR - nunca por acaso.

TRES NIVEIS DE PROFUNDIDADE (--niveis padrao,metade,quarto)
  padrao  o de sempre: alvo = total da referencia. A referencia nao entra na
          lista (ela E o alvo; o catalogo normal dela faz esse papel)
  metade  ~1/2 do padrao      quarto  ~1/4 do padrao
  Os niveis sao ANINHADOS: quarto dentro de metade dentro de padrao. De um
  nivel para o seguinte so saem acessos - nenhuma cultivar e trocada por
  outra -, entao a diferenca entre os espectros e de profundidade, e nao de
  composicao.
  O alvo da metade e do quarto e o que a REFERENCIA alcanca perto de 1/2 e
  1/4 do proprio total (com 8 acessos de spontaneum, 1/2 exato nao existe:
  o mais perto e 95,9%). As outras especies miram esse valor, e nao o 1/2
  teorico: o que importa num nivel e as quatro especies terem a MESMA
  profundidade entre si - e o motivo de uniformizar.
  Metade e quarto sao escolhidos JUNTOS (todos os pares possiveis dentro do
  padrao), minimizando o maior desvio dos dois alvos. Os tres niveis sao
  calculados sempre, e so os pedidos sao gravados: pedir so o quarto hoje e a
  metade amanha da as mesmas listas que pedir os dois juntos.

    python3 uniformizar.py --species officinarum ... --niveis padrao,metade,quarto \
        --saida selecao.tsv          # nivel<TAB>especie<TAB>acesso
"""
from __future__ import annotations

import argparse
import csv
import itertools
import sys
from pathlib import Path

AQUI = Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI))

GRAO = 100_000_000          # 0,1 Gbase por unidade da DP
TABELA = AQUI / "bases_acessos.tsv"
NIVEIS = ("padrao", "metade", "quarto")        # do maior para o menor
# Acima disto, a busca conjunta (3^n pares) vira a gulosa: metade dentro do
# padrao, depois quarto dentro da metade. Com 6 a 8 acessos no padrao, a
# conjunta custa milissegundos.
MAX_CONJUNTA = 14


def le_tabela(caminho: Path) -> dict[str, int]:
    """Le o TSV que vem com o pacote, ou um SraRunTable.csv qualquer."""
    bases: dict[str, int] = {}
    texto = caminho.read_text(encoding="utf-8-sig")
    if caminho.suffix.lower() == ".tsv" or "\t" in texto.split("\n")[-2:][0]:
        for linha in texto.splitlines():
            if not linha or linha.startswith("#"):
                continue
            partes = linha.split("\t")
            if len(partes) >= 2:
                try:
                    bases[partes[0].strip()] = int(float(partes[1]))
                except ValueError:
                    pass
        if bases:
            return bases
    sep = ";" if texto.count(";") > texto.count(",") else ","
    for linha in csv.DictReader(texto.splitlines(), delimiter=sep):
        run = (linha.get("Run") or "").strip()
        b = (linha.get("Bases") or "").strip()
        if not run or not b:
            continue
        try:
            bases[run] = int(float(b))   # a tabela traz 1.05E+11 em algumas
        except ValueError:
            pass
    return bases


def escolhe(acessos: list[str], bases: dict[str, int], alvo: int):
    """Subconjunto cuja soma mais se aproxima de `alvo`. Exato, determinista."""
    itens = sorted(acessos)                       # ordem fixa
    pesos = [max(1, round(bases[a] / GRAO)) for a in itens]
    teto = round(alvo / GRAO) * 2                 # nao precisa passar muito
    teto = min(teto, sum(pesos))

    # alcancavel[s] = (n_itens, indice_do_ultimo, estado_anterior) ou None
    alcancavel: list[tuple[int, int, int] | None] = [None] * (teto + 1)
    alcancavel[0] = (0, -1, -1)
    for i, w in enumerate(pesos):
        for s in range(teto, w - 1, -1):
            if alcancavel[s - w] is not None and alcancavel[s] is None:
                n_ant = alcancavel[s - w][0]
                alcancavel[s] = (n_ant + 1, i, s - w)
            elif alcancavel[s - w] is not None:
                n_novo = alcancavel[s - w][0] + 1
                if n_novo < alcancavel[s][0]:     # empate -> menos acessos
                    alcancavel[s] = (n_novo, i, s - w)

    alvo_g = round(alvo / GRAO)
    melhor = min((s for s in range(teto + 1) if alcancavel[s] is not None),
                 key=lambda s: (abs(s - alvo_g), alcancavel[s][0]))
    escolhidos = []
    s = melhor
    while s > 0:
        _, i, ant = alcancavel[s]
        escolhidos.append(itens[i]); s = ant
    escolhidos.sort()
    return escolhidos, sum(bases[a] for a in escolhidos)


def soma(acessos, bases: dict[str, int]) -> int:
    return sum(bases[x] for x in acessos)


def aninhados(cheio: list[str], bases: dict[str, int], alvo_m: float, alvo_q: float):
    """(metade, quarto): metade dentro de `cheio`, quarto dentro da metade, os
    dois o mais perto possivel dos alvos.

    Busca CONJUNTA e exata: todos os pares (M, Q) com Q dentro de M dentro de
    `cheio`, minimizando o maior desvio relativo dos dois alvos; empate pela
    soma dos desvios, depois menos acessos, depois ordem alfabetica - nunca
    por acaso. Primeiro so com metades a ate 10% do alvo (corta 3^n para quase
    nada); se nenhuma servir, sem o corte."""
    itens = sorted(cheio)
    if len(itens) > MAX_CONJUNTA:
        m, _ = escolhe(itens, bases, round(alvo_m))
        q, _ = escolhe(m, bases, round(alvo_q))
        return sorted(m), sorted(q)

    def subconjuntos(xs):
        for r in range(1, len(xs) + 1):
            yield from itertools.combinations(xs, r)

    melhor = None
    for folga in (0.10, None):
        for m in subconjuntos(itens):
            dm = abs(soma(m, bases) - alvo_m) / alvo_m
            if folga is not None and dm > folga:
                continue
            for q in subconjuntos(m):
                dq = abs(soma(q, bases) - alvo_q) / alvo_q
                chave = (round(max(dm, dq), 6), round(dm + dq, 6), len(m), len(q), m, q)
                if melhor is None or chave < melhor:
                    melhor = chave
        if melhor is not None:
            break
    assert melhor is not None
    return list(melhor[4]), list(melhor[5])


def lista_niveis(bruto: str) -> list[str]:
    """'metade, quarto' -> ['metade', 'quarto'], SEMPRE do maior para o menor."""
    pedidos = set()
    for x in bruto.replace(",", " ").split():
        x = x.strip().lower().replace("ã", "a")
        if x in ("todos", "all"):
            pedidos.update(NIVEIS)
            continue
        if x not in NIVEIS:
            raise ValueError(f"nivel desconhecido: {x!r} (validos: {', '.join(NIVEIS)})")
        pedidos.add(x)
    if not pedidos:
        raise ValueError("--niveis vazio")
    return [n for n in NIVEIS if n in pedidos]


def selecoes(especies: list[str], referencia: str, bases: dict[str, int], amostras):
    """{(nivel, especie): [acessos]} dos TRES niveis, e os alvos de cada um.

    `amostras(especie)` devolve os acessos da especie. A referencia nao tem
    padrao (fica None): ela e o alvo, e o catalogo normal dela faz o papel."""
    ref = sorted(amostras(referencia))
    alvo = soma(ref, bases)
    ref_m, ref_q = aninhados(ref, bases, alvo / 2, alvo / 4)
    alvos = {"padrao": alvo, "metade": soma(ref_m, bases), "quarto": soma(ref_q, bases)}
    sel: dict = {}
    for sp in especies:
        if sp == referencia:
            sel[("padrao", sp)] = None
            sel[("metade", sp)], sel[("quarto", sp)] = ref_m, ref_q
            continue
        cheio, _ = escolhe(amostras(sp), bases, alvo)
        cheio = sorted(cheio)
        sel[("padrao", sp)] = cheio
        sel[("metade", sp)], sel[("quarto", sp)] = aninhados(
            cheio, bases, alvos["metade"], alvos["quarto"])
    return sel, alvos


def main() -> int:
    p = argparse.ArgumentParser(description="Subconjunto de profundidade equivalente.")
    p.add_argument("--tabela", type=Path, default=TABELA,
                   help=f"Padrao: {TABELA.name} que vem com o pacote.")
    p.add_argument("--referencia", default="spontaneum",
                   help="Especie cujo total e o alvo. Padrao: spontaneum.")
    p.add_argument("--species", nargs="+", required=True)
    p.add_argument("--niveis", default="padrao",
                   help="padrao, metade, quarto (ou todos), separados por virgula. "
                        "Padrao: padrao.")
    p.add_argument("--saida", type=Path, default=None,
                   help="Grava nivel<TAB>especie<TAB>acesso, um por linha.")
    a = p.parse_args()
    try:
        niveis = lista_niveis(a.niveis)
    except ValueError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1

    from catalogs import samples_for_species          # noqa: E402
    bases = le_tabela(a.tabela)
    if not bases:
        print("ERROR: nenhuma coluna Run/Bases utilizavel na tabela", file=sys.stderr)
        return 1

    especies = []
    for bruto in a.species:
        especies += [x for x in bruto.replace(",", " ").split() if x]

    def amostras(sp):
        return samples_for_species(sp, "skip")

    for sp in dict.fromkeys(especies + [a.referencia]):
        faltando = [x for x in amostras(sp) if x not in bases]
        if faltando:
            print(f"ERROR: sem Bases para {' '.join(faltando)}", file=sys.stderr)
            return 1

    sel, alvos = selecoes(especies, a.referencia, bases, amostras)
    n_ref = len(amostras(a.referencia))
    print(f"alvo = {a.referencia}: {n_ref} acessos, {alvos['padrao']/1e9:.1f} Gbases\n")
    if niveis != ["padrao"]:
        print("niveis aninhados (quarto dentro de metade dentro de padrao):")
        for nv, frac in (("padrao", 1.0), ("metade", 0.5), ("quarto", 0.25)):
            teorico = alvos["padrao"] * frac
            print(f"   {nv:<7} alvo {alvos[nv]/1e9:7.1f} Gb  "
                  f"({100*alvos[nv]/teorico:5.1f}% de {frac:g} x o total de {a.referencia})")
        print()

    print(f"{'nivel':<8}{'especie':<13}{'acessos':>8}{'Gbases':>10}{'do alvo':>10}")
    for nv in niveis:
        for sp in especies:
            lista = sel[(nv, sp)]
            if lista is None:
                print(f"{nv:<8}{sp:<13}{n_ref:>8}{alvos[nv]/1e9:>10.1f}{'referencia':>10}")
                continue
            g = soma(lista, bases)
            print(f"{nv:<8}{sp:<13}{len(lista):>8}{g/1e9:>10.1f}{100*g/alvos[nv]:>9.1f}%")
    print()
    for nv in niveis:
        for sp in especies:
            lista = sel[(nv, sp)]
            if lista is None:
                continue
            todos = amostras(sp)
            print(f"{nv} / {sp} - {len(lista)} de {len(todos)} acessos:")
            for x in lista:
                print(f"   {x}  {bases[x]/1e9:8.1f} Gb")
            print()

    if a.saida:
        a.saida.parent.mkdir(parents=True, exist_ok=True)
        with a.saida.open("w", encoding="utf-8") as fh:
            for nv in niveis:
                for sp in especies:
                    for x in sel[(nv, sp)] or []:
                        fh.write(f"{nv}\t{sp}\t{x}\n")
        print(f"lista gravada em {a.saida}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
