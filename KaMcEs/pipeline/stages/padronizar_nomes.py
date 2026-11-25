#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
padronizar_nomes.py - poe no PADRAO os nomes de cromossomo antigos das saidas
do KaMcEs (./kamces padronizar-nomes).

O padrao e o nome que o FASTA atual da, o mesmo do monta_manifesto_sliding:
rotulo_ + o nome do arquivo sem a ultima extensao. O unico desvio conhecido e
o .part que os FASTA do AP85 tinham ate 03/11 (AP85-441.part_Chr1A.fasta):

    AP85_AP85-441.part_Chr1A  ->  AP85_AP85-441_Chr1A

  python3 padronizar_nomes.py --manifesto M [--aplicar]

O manifesto (montado pelo ./kamces e congelado no instantaneo) tem um item
por linha, TAB:
  modo      previa | aplicar
  raiz      <pasta>   uma arvore de saida, varrida inteira (uma linha cada)
  nome      <nome>    um nome do padrao, de um FASTA atual (uma linha cada)
  inteiro   <pasta>   a INTEIRO_DIR: a coluna cromossomo dos TSV e corrigida
  registro  <pasta>   onde gravar o plano e o registro

O QUE ENTRA: toda pasta ou arquivo, em qualquer profundidade das raizes, cujo
nome comeca com um nome antigo seguido de _ . ou do fim, e que sem o desvio
comeca com um nome do padrao. Uma pasta .parts entra (o nome dela); as partes
la dentro nao levam o nome do cromossomo e nao sao varridas. Nomes que
comecam com ponto (temporarios) ficam de fora.

O QUE MUDA DE CONTEUDO: so a coluna cromossomo dos TSV da INTEIRO_DIR (os de
cada tarefa e o inteiro.tsv); a coluna fasta continua com o caminho do arquivo
que foi usado de fato - e o registro de onde o numero veio. As figuras (PNG, SVG, os zips do plots) so
mudam de NOME - o titulo desenhado e os nomes dentro dos zips ficam como
estao (escolha do Yuri, 03/11). Os .parquet e os CSV nao guardam esse nome.

COLISAO (escolha do Yuri: pular o cromossomo): se o nome novo ja existe em
qualquer raiz - uma pasta ou um arquivo com ele -, o cromossomo inteiro fica
como esta, em todas as raizes, e o relatorio diz onde o nome novo ja aparece.
Dois nomes antigos que virariam o mesmo novo tambem ficam.

Sem aplicar: so o plano, no log e em plano_<job>.tsv. Aplicando: o plano e
refeito (o disco pode ter mudado desde a previa), as edicoes da INTEIRO_DIR
vem primeiro e as renomeacoes vao de baixo para cima (o que esta dentro antes
da pasta); antes de cada mv o destino e conferido de novo, e cada passo vai
para registro_<job>.tsv na hora - e o caminho de volta, se precisar. No fim,
uma varredura confere que nao sobrou nome antigo.
"""
from __future__ import annotations

import argparse
import os
import sys
from collections import defaultdict
from pathlib import Path

# (antigo, novo): o pedaco que saiu do nome do FASTA para chegar ao padrao
DESVIOS = ((".part_", "_"),)
SEPARADORES = "_."


def log(etapa: str, msg: str, nivel: str = "INFO") -> None:
    # o formato do resto do KaMcEs ('INFO [etapa] ...'), que o monitorar le
    print(f"{nivel} [{etapa}] {msg}", flush=True)


def le_manifesto(caminho: Path) -> dict:
    cfg = {"modo": "previa", "raiz": [], "nome": set(), "inteiro": "", "registro": ""}
    with caminho.open(encoding="utf-8") as fh:
        for n, linha in enumerate(fh, 1):
            linha = linha.rstrip("\r\n")
            if not linha.strip():
                continue
            chave, _sep, valor = linha.partition("\t")
            valor = valor.strip()
            if chave == "raiz":
                if valor:
                    cfg["raiz"].append(valor)
            elif chave == "nome":
                if valor:
                    cfg["nome"].add(valor)
            elif chave in ("modo", "inteiro", "registro"):
                cfg[chave] = valor
            else:
                raise ValueError(f"{caminho}, linha {n}: item desconhecido {chave!r}")
    if cfg["modo"] not in ("previa", "aplicar"):
        raise ValueError(f"modo {cfg['modo']!r} (use previa ou aplicar)")
    return cfg


def maior_prefixo(nome: str, padrao: set):
    """O maior nome do padrao que comeca `nome` e termina num separador (_ ou
    .) ou no fim: Chr01_Hap1 e prefixo de Chr01_Hap1_k19..., mas nao de
    Chr01_Hap10_k19...."""
    cortes = [len(nome)] + [j for j, ch in enumerate(nome) if ch in SEPARADORES]
    melhor = None
    for j in cortes:
        p = nome[:j]
        if p in padrao and (melhor is None or len(p) > len(melhor)):
            melhor = p
    return melhor


def no_padrao(componente: str, padrao: set):
    """(antigo, novo, componente_novo) quando o nome comeca com um nome antigo
    que, sem o desvio, e um nome do padrao - e o desvio esta DENTRO do nome do
    cromossomo, nao no resto do arquivo. None, senao."""
    for de, para in DESVIOS:
        i = componente.find(de)
        if i < 0:
            continue
        novo_comp = componente[:i] + para + componente[i + len(de):]
        novo = maior_prefixo(novo_comp, padrao)
        if novo is None or i >= len(novo):
            continue
        antigo = componente[:len(novo) + len(de) - len(para)]
        return antigo, novo, novo_comp
    return None


def raizes_sem_repetir(raizes: list) -> list:
    """Uma raiz dentro de outra seria varrida duas vezes: fica so a de fora."""
    reais = []
    for r in raizes:
        p = os.path.realpath(r)
        if os.path.isdir(p) and p not in reais:
            reais.append(p)
    fora = []
    for p in sorted(reais, key=len):
        if not any(p == q or p.startswith(q + os.sep) for q in fora):
            fora.append(p)
    return [p for p in reais if p in fora]      # na ordem do manifesto


def varre(raizes: list, padrao: set) -> tuple:
    """Os itens com nome antigo, os caminhos que ja usam cada nome do padrao e
    os nomes com o desvio que nao viram nome nenhum do padrao."""
    itens, existentes, sem_fasta = [], defaultdict(list), defaultdict(list)
    for raiz in raizes:
        for dirpath, dirnames, filenames in os.walk(raiz):
            entradas = [(d, True) for d in dirnames] + [(f, False) for f in filenames]
            # nao desce nas .parts (as partes nao levam o nome) nem nas ocultas
            dirnames[:] = [d for d in dirnames
                           if not d.endswith(".parts") and not d.startswith(".")]
            for nome, eh_pasta in entradas:
                if nome.startswith("."):
                    continue
                caminho = os.path.join(dirpath, nome)
                r = no_padrao(nome, padrao)
                if r is not None:
                    antigo, novo, novo_comp = r
                    itens.append({"caminho": caminho, "pasta": eh_pasta, "antigo": antigo,
                                  "novo": novo, "novo_nome": novo_comp, "raiz": raiz,
                                  "fundo": caminho.count(os.sep)})
                    continue
                atual = maior_prefixo(nome, padrao)
                if atual is not None:
                    existentes[atual].append(caminho)
                elif any(de in nome for de, _p in DESVIOS):
                    sem_fasta[nome.split(DESVIOS[0][0])[0]].append(caminho)
    return itens, existentes, sem_fasta


def decide(itens: list, existentes: dict) -> tuple:
    """O que fica de fora: o cromossomo cujo nome novo ja existe em alguma
    raiz, ou que dividiria o nome novo com outro antigo. Devolve (plano,
    pulados {antigo: motivo}, mapa {antigo: novo} dos que vao)."""
    novo_de, antigos_do_novo = {}, defaultdict(set)
    for it in itens:
        novo_de[it["antigo"]] = it["novo"]
        antigos_do_novo[it["novo"]].add(it["antigo"])
    pulados = {}
    for antigo, novo in sorted(novo_de.items()):
        if existentes.get(novo):
            ex = existentes[novo]
            pulados[antigo] = (f"o nome novo {novo} ja existe em {len(ex)} lugar(es), como "
                               + "; ".join(ex[:3]) + (" ..." if len(ex) > 3 else ""))
        elif len(antigos_do_novo[novo]) > 1:
            pulados[antigo] = (f"mais de um nome antigo viraria {novo}: "
                               + ", ".join(sorted(antigos_do_novo[novo])))
    plano = [it for it in itens if it["antigo"] not in pulados]
    # de baixo para cima: o que esta dentro antes da pasta que o contem
    plano.sort(key=lambda it: (-it["fundo"], it["caminho"]))
    mapa = {a: n for a, n in novo_de.items() if a not in pulados}
    return plano, pulados, mapa


def edicoes_do_inteiro(inteiro: str, mapa: dict) -> list:
    """Os TSV da INTEIRO_DIR com a coluna cromossomo num nome que vai mudar:
    [(arquivo, linhas novas, quantas mudam)]. Edicao por linha, so na coluna
    cromossomo - o resto do arquivo fica byte a byte igual."""
    if not inteiro or not os.path.isdir(inteiro) or not mapa:
        return []
    edicoes = []
    for dirpath, dirnames, filenames in os.walk(inteiro):
        dirnames[:] = [d for d in dirnames if not d.startswith(".")]
        for nome in sorted(filenames):
            if not nome.endswith(".tsv") or nome.startswith("."):
                continue
            arq = os.path.join(dirpath, nome)
            with open(arq, encoding="utf-8", newline="") as fh:
                linhas = fh.read().split("\n")
            if not linhas or "cromossomo" not in linhas[0].split("\t"):
                continue
            col = linhas[0].split("\t").index("cromossomo")
            muda = 0
            for i in range(1, len(linhas)):
                c = linhas[i].split("\t")
                if len(c) > col and c[col] in mapa:
                    c[col] = mapa[c[col]]
                    linhas[i] = "\t".join(c)
                    muda += 1
            if muda:
                edicoes.append((arq, linhas, muda))
    return edicoes


def relata(raizes, plano, pulados, mapa, sem_fasta, edicoes, padrao) -> None:
    log("raizes", f"{len(raizes)} varrida(s); {len(padrao)} nome(s) do padrao (dos FASTA do config)")
    por_raiz = defaultdict(int)
    for it in plano:
        por_raiz[it["raiz"]] += 1
    for r in raizes:
        if por_raiz.get(r):
            log("raiz", f"{r}: {por_raiz[r]} a renomear")
    por_crom = defaultdict(lambda: [0, 0])
    for it in plano:
        por_crom[it["antigo"]][0 if it["pasta"] else 1] += 1
    for antigo in sorted(por_crom):
        p, a = por_crom[antigo]
        log("cromossomo", f"{antigo} -> {mapa[antigo]}: {p} pasta(s), {a} arquivo(s)")
    for antigo, motivo in sorted(pulados.items()):
        log("pulado", f"{antigo}: {motivo}", "WARN")
    for antigo, caminhos in sorted(sem_fasta.items()):
        log("sem FASTA", f"{len(caminhos)} nome(s) com .part sem nome do padrao para onde ir "
                         f"(nao mexo; confira o config): {caminhos[0]}", "WARN")
    for arq, _linhas, muda in edicoes:
        log("inteiro", f"{arq}: {muda} linha(s) na coluna cromossomo")
    for it in plano[:5]:
        log("exemplo", f"{it['caminho']} -> {it['novo_nome']}")
    log("plano", f"{len(plano)} a renomear em {len(mapa)} cromossomo(s); {len(pulados)} "
                 f"cromossomo(s) pulado(s); {len(edicoes)} TSV do inteiro a corrigir")


def grava_plano(destino: Path, plano, pulados, mapa) -> None:
    tmp = destino.with_name(f".{destino.name}.tmp")
    with tmp.open("w", encoding="utf-8") as fh:
        fh.write("situacao\tcromossomo_antigo\tcromossomo_novo\ttipo\tcaminho\tnome_novo\n")
        for it in sorted(plano, key=lambda it: it["caminho"]):
            fh.write(f"renomear\t{it['antigo']}\t{mapa[it['antigo']]}\t"
                     f"{'pasta' if it['pasta'] else 'arquivo'}\t{it['caminho']}\t{it['novo_nome']}\n")
        for antigo, motivo in sorted(pulados.items()):
            fh.write(f"pulado\t{antigo}\t\t\t\t{motivo}\n")
    os.replace(tmp, destino)


def aplica(plano, edicoes, registro: Path) -> tuple:
    """Edita a INTEIRO_DIR, renomeia de baixo para cima e registra cada passo
    na hora. Devolve (renomeados, TSV editados, falhas)."""
    feitos, editados, falhas = 0, 0, 0
    with registro.open("w", encoding="utf-8") as reg:
        reg.write("acao\torigem\tdestino\n")
        reg.flush()
        for arq, linhas, muda in edicoes:
            tmp = f"{arq}.padronizar.{os.getpid()}.tmp"
            try:
                with open(tmp, "w", encoding="utf-8", newline="") as fh:
                    fh.write("\n".join(linhas))
                os.replace(tmp, arq)
                editados += 1
                reg.write(f"conteudo\t{arq}\t{muda} linha(s) na coluna cromossomo\n")
            except OSError as exc:
                falhas += 1
                log("inteiro", f"{arq}: {exc}", "ERROR")
                try:
                    os.unlink(tmp)
                except OSError:
                    pass
            reg.flush()
        for it in plano:
            origem = it["caminho"]
            destino = os.path.join(os.path.dirname(origem), it["novo_nome"])
            try:
                if not os.path.lexists(origem):
                    raise OSError("sumiu desde o plano")
                if os.path.lexists(destino):
                    raise OSError(f"{it['novo_nome']} apareceu no meio do caminho")
                os.rename(origem, destino)
                feitos += 1
                reg.write(f"renomeado\t{origem}\t{destino}\n")
            except OSError as exc:
                falhas += 1
                log("renomear", f"{origem}: {exc}", "ERROR")
            reg.flush()
    return feitos, editados, falhas


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--manifesto", type=Path, required=True,
                    help="o manifesto do ./kamces padronizar-nomes (modo, raizes, nomes)")
    ap.add_argument("--aplicar", action="store_true",
                    help="renomeia de verdade (o mesmo que modo aplicar no manifesto)")
    a = ap.parse_args(argv)
    try:
        cfg = le_manifesto(a.manifesto)
    except (OSError, ValueError) as exc:
        log("manifesto", str(exc), "ERROR")
        return 1
    aplicar = a.aplicar or cfg["modo"] == "aplicar"
    raizes = raizes_sem_repetir(cfg["raiz"])
    if not raizes:
        log("raizes", "nenhuma raiz existe - nada a varrer", "ERROR")
        return 1
    if not cfg["nome"]:
        log("nomes", "nenhum nome do padrao (nenhum FASTA no config?) - nada a fazer", "ERROR")
        return 1
    rotulo = os.environ.get("JOB_ID", "local")
    pasta_reg = Path(cfg["registro"] or ".")
    pasta_reg.mkdir(parents=True, exist_ok=True)

    itens, existentes, sem_fasta = varre(raizes, cfg["nome"])
    plano, pulados, mapa = decide(itens, existentes)
    edicoes = edicoes_do_inteiro(cfg["inteiro"], mapa)
    relata(raizes, plano, pulados, mapa, sem_fasta, edicoes, cfg["nome"])
    arq_plano = pasta_reg / f"plano_{rotulo}.tsv"
    grava_plano(arq_plano, plano, pulados, mapa)
    log("plano", f"a lista inteira: {arq_plano}")
    if not aplicar:
        log("fim", "previa: nada mudou. Para renomear: ./kamces padronizar-nomes --aplicar")
        return 0
    if not plano and not edicoes:
        log("fim", "nada a renomear")
        return 0

    registro = pasta_reg / f"registro_{rotulo}.tsv"
    feitos, editados, falhas = aplica(plano, edicoes, registro)
    # a conferencia: varre de novo; dos que foram, nao pode sobrar nome antigo
    resto, _ex, _sf = varre(raizes, cfg["nome"])
    sobrou = [it for it in resto if it["antigo"] in mapa]
    for it in sobrou[:5]:
        log("conferencia", f"ainda com o nome antigo: {it['caminho']}", "ERROR")
    log("fim", f"{feitos} de {len(plano)} renomeado(s), {editados} de {len(edicoes)} TSV do "
               f"inteiro corrigido(s); {len(pulados)} cromossomo(s) "
               f"pulado(s); registro: {registro}"
               + (f"; {falhas} falha(s)" if falhas else "")
               + (f"; {len(sobrou)} ainda com o nome antigo" if sobrou else ""))
    return 1 if (falhas or sobrou) else 0


if __name__ == "__main__":
    raise SystemExit(main())
