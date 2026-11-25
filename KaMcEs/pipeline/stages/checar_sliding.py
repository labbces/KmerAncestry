#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
checar_sliding.py - classifica as saidas do sliding e monta a lista do que refazer.

ENTRADA: o manifesto IDEAL do sliding (5 colunas: fasta, destino, k, scaled,
referencias) - tudo o que DEVERIA existir, montado pelo proprio driver. Isso
importa: a lista que se refaz e exatamente a lista que se produz, inclusive a
coluna de referencias, que e o que faz cada tarefa comparar contra os
catalogos certos. Reconstruir o manifesto por conta propria era o jeito de
refazer a arvore "uniformizado" comparando contra os catalogos normais.

TRES CAMADAS DE CONFERENCIA, em ordem de custo
----------------------------------------------
  0. EXISTENCIA          de graca      AUSENTE, RESTO, VAZIO
  1. RODAPE do Parquet   de graca      ILEGIVEL, ESQUEMA, ESTRANHO, PARAMETRO
                                       (numero de linhas, colunas e as
                                       estatisticas min/max dos parametros -
                                       nada dos dados e lido)
  2. UMA LEITURA DE COLUNAS (padrao)   INCOMPLETO, DUPLICADO, BURACO
                                       (record_id, start_1based e os quatro
                                       parametros: colunas constantes ou com
                                       dicionario, entao e leitura barata)
  3. COMPRIMENTOS DO FASTA (--exato)   CURTO exato
                                       (o unico jeito de pegar um cromossomo
                                       em que TODOS os arquivos estao curtos
                                       pela mesma quantidade)

  --rapido para so na camada 1. O padrao vai ate a 2. Com --exato vai ate a 3.

ESTADOS
  OK          existe, abre, as janelas estao completas e os parametros conferem
  AUSENTE     nao existe
  VAZIO       0 bytes
  ILEGIVEL    existe mas o pyarrow nao le o rodape (job morto escrevendo)
  RESTO       nao existe, mas sobrou a pasta .parts de uma corrida interrompida
  ESQUEMA     abre, mas faltam colunas que o sliding sempre escreve
  ESTRANHO    numero de linhas nao fecha com o numero de referencias. No
              --rapido e o unico veredito possivel para isso; nos niveis fundo
              e exato a camada 2 diz QUAL janela esta errada, e o arquivo sai
              como INCOMPLETO ou DUPLICADO - mais preciso e com o endereco
  PARAMETRO   w, step, k ou scaled gravados nos dados nao sao os esperados, ou
              variam DENTRO do arquivo (arquivo de duas corridas diferentes)
  INCOMPLETO  alguma janela tem menos de uma linha por referencia
  DUPLICADO   alguma janela tem MAIS de uma linha por referencia
  BURACO      as janelas de um registro nao formam a progressao 1, 1+d, 1+2d...
  CURTO       tem menos janelas do que o cromossomo comporta

POR QUE O "CURTO" TEM DOIS MODOS
  Sem --exato, o numero esperado de janelas vem do MELHOR IRMAO: o numero de
  janelas depende so do cromossomo, do window_size e do step - e igual para
  todo k, todo scaled e nas quatro arvores -, entao o maximo de
  (linhas / n_referencias) entre os arquivos do MESMO cromossomo serve de
  referencia. O furo dessa conta e conhecido: se TODOS os arquivos de um
  cromossomo estao curtos pela mesma quantidade, eles concordam entre si e nada
  e sinalizado. Com --exato o esperado vem do FASTA - soma de
  1 + (comprimento - w) // step por registro -, que fecha esse furo. Os
  comprimentos ficam num cache (--cache-janelas) com tamanho e mtime do FASTA,
  entao a leitura e paga uma vez.

FREIO DE MAO
  Se a limpeza fosse apagar mais de --limite-apagar por cento dos arquivos que
  EXISTEM, ela para e pede --forcar. Trocar STEP no config.sh condena a arvore
  inteira de uma vez - pode ser o que voce quer, mas nao como efeito colateral
  de editar uma linha.

    python3 checar_sliding.py --manifesto ideal.tsv --pendentes refazer.tsv \\
        [--apagar] [--estados AUSENTE VAZIO ...] [--rapido | --exato] \\
        [--window-size 10000] [--step 100] [--cache-janelas janelas.tsv] \\
        [--limite-apagar 25] [--forcar]
"""
from __future__ import annotations

import argparse
import gzip
import shutil
import sys
from collections import defaultdict
from pathlib import Path

# Ordem do relatorio: do mais barato de explicar para o mais especifico.
RUINS = ("AUSENTE", "VAZIO", "ILEGIVEL", "RESTO", "ESQUEMA", "ESTRANHO",
         "PARAMETRO", "INCOMPLETO", "DUPLICADO", "BURACO", "CURTO")

# Estados que NAO vao para a lista do sliding:
#   PARTE_PRONTA  vai para a lista do consolidar (nada a calcular)
#   PARTE_SUJA    re-submeter so repete a morte; precisa de decisao humana
FORA_DO_SLIDING = ("PARTE_PRONTA", "PARTE_SUJA")

# RESTO fica FORA: a pasta .parts e trabalho aproveitavel, o sliding retoma
# dali. Apagar seria jogar fora horas de calculo que estao boas.
APAGAVEIS = ("VAZIO", "ILEGIVEL", "ESQUEMA", "ESTRANHO", "PARAMETRO",
             "INCOMPLETO", "DUPLICADO", "BURACO", "CURTO")

# Colunas que o sliding SEMPRE escreve. Faltar uma destas e arquivo de outra
# versao do pipeline, nao arquivo truncado.
COLUNAS_MINIMAS = ("window_id", "record_id", "window_size", "step", "ksize",
                   "start_1based", "end_1based", "reference_name",
                   "common_scaled")

# Os quatro parametros gravados em toda linha. Conferir os quatro e o que pega
# um arquivo escrito com outro step, outro k ou outro scaled.
COLUNAS_PARAMETRO = ("window_size", "step", "ksize", "common_scaled")


def log(etapa: str, msg: str) -> None:
    print(f"INFO [{etapa}] {msg}", flush=True)


def aviso(etapa: str, msg: str) -> None:
    print(f"AVISO [{etapa}] {msg}", flush=True)


# ============================================================ camada 1 =====
def abre_parquet(caminho: Path):
    """ParquetFile do arquivo, ou None se o rodape nao abrir."""
    try:
        import pyarrow.parquet as pq
        return pq.ParquetFile(str(caminho))
    except Exception:
        return None


def parametros_do_rodape(pf) -> dict | None:
    """(min, max) de cada coluna de parametro, lidos das ESTATISTICAS dos
    grupos de linhas - nenhum dado e lido.

    Devolve None quando o arquivo nao traz estatisticas (escritor antigo, ou
    coluna sem stats): nesse caso quem confere e a camada 2, que le as colunas
    de verdade. Nao havendo nem uma nem outra, o parametro fica sem conferir -
    e melhor nao conferir do que inventar um veredito."""
    try:
        md = pf.metadata
        nomes = list(pf.schema_arrow.names)
        idx = {c: nomes.index(c) for c in COLUNAS_PARAMETRO if c in nomes}
        if not idx:
            return None
        faixa: dict[str, list] = {}
        for g in range(md.num_row_groups):
            grupo = md.row_group(g)
            for col, i in idx.items():
                st = grupo.column(i).statistics
                if st is None or not st.has_min_max:
                    return None
                lo, hi = st.min, st.max
                if col not in faixa:
                    faixa[col] = [lo, hi]
                else:
                    faixa[col][0] = min(faixa[col][0], lo)
                    faixa[col][1] = max(faixa[col][1], hi)
        return faixa
    except Exception:
        return None


def confere_parametros(faixa: dict, esperado: dict) -> str | None:
    """Mensagem do primeiro parametro errado, ou None se todos conferem."""
    for col, (lo, hi) in sorted(faixa.items()):
        if lo != hi:
            return f"{col} varia dentro do arquivo ({lo}..{hi})"
        alvo = esperado.get(col)
        if alvo is not None and int(lo) != int(alvo):
            return f"{col}={lo} no arquivo, {alvo} esperado"
    return None


# ============================================================ camada 2 =====
def conta_janelas(caminhos, n_refs: int):
    """Le as colunas baratas de UM arquivo final ou de TODAS as partes.

    Le record_id, start_1based e os quatro parametros. As quatro de parametro
    sao constantes no arquivo (dicionario/RLE) e o record_id costuma ter um
    punhado de valores, entao o que pesa de fato e um int64 por linha.

    Devolve (por_registro, faixa, erro), onde por_registro e
    {record_id: {inicio: quantas linhas}} somado sobre todos os caminhos - e
    por isso que a funcao aceita lista: as partes de uma corrida interrompida
    sao N arquivos que juntos formam a saida."""
    por_registro: dict[str, dict[int, int]] = defaultdict(lambda: defaultdict(int))
    faixa: dict[str, list] = {}
    for caminho in caminhos:
        try:
            import pyarrow.parquet as pq
            import pyarrow.compute as pc
            tabela = pq.read_table(str(caminho), columns=[
                "record_id", "start_1based", *COLUNAS_PARAMETRO])
        except Exception as exc:
            return None, None, f"{Path(caminho).name}: nao consegui ler ({exc})"
        for col in COLUNAS_PARAMETRO:
            if col not in tabela.column_names:
                continue
            c = tabela[col]
            lo, hi = pc.min(c).as_py(), pc.max(c).as_py()
            if lo is None:
                continue              # parte vazia: nada a dizer
            if col not in faixa:
                faixa[col] = [lo, hi]
            else:
                faixa[col][0] = min(faixa[col][0], lo)
                faixa[col][1] = max(faixa[col][1], hi)
        registros = tabela["record_id"].to_pylist()
        inicios = tabela["start_1based"].to_pylist()
        if len(registros) != len(inicios):
            return None, None, (f"{Path(caminho).name}: record_id e "
                                "start_1based com tamanhos diferentes")
        for reg, ini in zip(registros, inicios):
            por_registro[reg][int(ini)] += 1
    return por_registro, faixa, None


def janelas_do_arquivo(caminho: Path, n_refs: int):
    """Veredito de um arquivo FINAL: (janelas, estado, detalhe).

    Confere, por REGISTRO do FASTA (um cromossomo pode ter mais de um):
      - cada janela aparece exatamente n_refs vezes  -> INCOMPLETO / DUPLICADO
      - os inicios formam 1, 1+d, 1+2d, ... sem furos -> BURACO
    """
    por_registro, faixa, erro = conta_janelas([caminho], n_refs)
    if erro:
        return None, "ILEGIVEL", f"nao consegui ler as colunas: {erro}"

    total_janelas = 0
    passo_visto = faixa.get("step", [None, None])[0]
    for reg, contas in sorted(por_registro.items()):
        total_janelas += len(contas)
        menos = [i for i, n in contas.items() if n < n_refs]
        mais = [i for i, n in contas.items() if n > n_refs]
        if menos:
            return (total_janelas, "INCOMPLETO",
                    f"{reg}: {len(menos)} janela(s) com menos de {n_refs} "
                    f"referencia(s), a primeira em {min(menos)}")
        if mais:
            return (total_janelas, "DUPLICADO",
                    f"{reg}: {len(mais)} janela(s) com mais de {n_refs} "
                    f"linha(s), a primeira em {min(mais)}")
        chaves = sorted(contas)
        if passo_visto and len(chaves) > 1:
            d = int(passo_visto)
            esperados = range(chaves[0], chaves[0] + d * len(chaves), d)
            if chaves != list(esperados):
                # acha o primeiro furo, que e o que ajuda a entender
                furo = next((b for a, b in zip(chaves, chaves[1:]) if b - a != d),
                            chaves[-1])
                return (total_janelas, "BURACO",
                        f"{reg}: os inicios nao avancam de {d} em {d} "
                        f"(furo perto de {furo})")
    return total_janelas, None, faixa


def veredito_das_partes(parts_dir: Path, n_refs: int, esperado: int | None):
    """As partes de uma corrida interrompida ja formam a saida inteira?

    Devolve (estado, detalhe, janelas_completas).

      PARTE_PRONTA  todas as janelas que o cromossomo comporta estao ali, cada
                    uma com uma linha por referencia. Nao ha NADA a calcular:
                    falta so concatenar, e concatenar nao precisa de sketch
                    nenhum - por isso vai para a lista do consolidar, e nao
                    para a do sliding.
      PARTE_SUJA    ha par (janela, referencia) repetido nas partes. O sliding
                    RECUSA retomar dai ("duplicate comparison") - re-submeter
                    so produz a mesma morte. Nao se apaga por conta propria:
                    quem decide jogar fora trabalho parcial e voce.
      RESTO         falta janela: e trabalho legitimo pela metade, o sliding
                    retoma dali.

    Sem numero esperado nao se afirma que esta pronto: fica RESTO, que e o
    caminho conservador (o sliding confere de novo e completa o que faltar)."""
    from pathlib import Path as _P
    partes = sorted(_P(parts_dir).glob("part-*.parquet"))
    if not partes:
        return "RESTO", "pasta .parts vazia", 0
    por_registro, faixa, erro = conta_janelas(partes, n_refs)
    if erro:
        return "RESTO", f"parte ilegivel ({erro})", 0

    completas = 0
    sobrando = 0
    for contas in por_registro.values():
        for n in contas.values():
            if n == n_refs:
                completas += 1
            elif n > n_refs:
                sobrando += 1
    if sobrando:
        return ("PARTE_SUJA",
                f"{sobrando} janela(s) repetida(s) nas {len(partes)} parte(s); "
                "o sliding recusa retomar daqui", completas)
    if esperado and completas == esperado:
        return ("PARTE_PRONTA",
                f"{completas} janela(s) completas em {len(partes)} parte(s): "
                "falta so concatenar", completas)
    if esperado:
        return ("RESTO",
                f"{completas} de {esperado} janela(s) em {len(partes)} parte(s)",
                completas)
    return "RESTO", f"{completas} janela(s) em {len(partes)} parte(s)", completas


# ============================================================ camada 3 =====
def comprimentos_do_fasta(caminho: Path) -> dict[str, int] | None:
    """{record_id: comprimento} lendo SO os comprimentos.

    Nenhum k-mer e montado e nenhuma sequencia fica na memoria: soma linha a
    linha. Num FASTA de algumas centenas de MB isso e questao de segundos, e o
    resultado vai para o cache, entao e pago uma vez por arquivo."""
    try:
        abrir = gzip.open if str(caminho).endswith((".gz", ".bgz")) else open
        comprimentos: dict[str, int] = {}
        atual = None
        with abrir(caminho, "rb") as fh:
            for linha in fh:
                if linha.startswith(b">"):
                    # o id e o primeiro campo do cabecalho, como no sliding
                    atual = linha[1:].split()[0].decode("utf-8", "replace") \
                        if len(linha) > 1 else ""
                    comprimentos.setdefault(atual, 0)
                elif atual is not None:
                    comprimentos[atual] += len(linha.strip())
        return comprimentos
    except OSError:
        return None


def janelas_de(comprimento: int, w: int, step: int) -> int:
    """Mesma conta do sliding: quantas janelas cabem num registro."""
    if comprimento < w:
        return 0
    return 1 + ((comprimento - w) // step)


class CacheJanelas:
    """Cache de janelas esperadas por FASTA, validado por tamanho e mtime.

    A chave inclui tamanho, mtime, w e step: trocar o STEP no config.sh, ou
    substituir um FASTA, invalida a linha sozinho - o cache nao pode ser o
    motivo de uma conferencia errada."""

    def __init__(self, caminho: Path | None):
        self.caminho = caminho
        self.dados: dict[tuple, tuple[int, int]] = {}
        if caminho and caminho.exists():
            for linha in caminho.read_text(encoding="utf-8").splitlines():
                p = linha.split("\t")
                if len(p) == 6:
                    try:
                        self.dados[(p[0], int(p[1]), int(p[2]), int(p[3]))] = \
                            (int(p[4]), int(p[5]))
                    except ValueError:
                        pass
        self.sujo = False
        self.lidos = 0

    def esperado(self, fasta: Path, w: int, step: int):
        """(janelas, registros) esperados, ou None se o FASTA nao abrir."""
        try:
            st = fasta.stat()
        except OSError:
            return None
        # w e step entram na chave: trocar o STEP invalida o cache sozinho
        chave = (str(fasta), st.st_size, int(st.st_mtime), w * 1_000_000 + step)
        if chave in self.dados:
            return self.dados[chave]
        comprimentos = comprimentos_do_fasta(fasta)
        if comprimentos is None:
            return None
        total = sum(janelas_de(c, w, step) for c in comprimentos.values())
        self.dados[chave] = (total, len(comprimentos))
        self.sujo = True
        self.lidos += 1
        return self.dados[chave]

    def grava(self) -> None:
        if not (self.caminho and self.sujo):
            return
        try:
            self.caminho.parent.mkdir(parents=True, exist_ok=True)
            with self.caminho.open("w", encoding="utf-8") as fh:
                for (caminho, tam, mt, wstep), (jan, regs) in sorted(self.dados.items()):
                    fh.write("%s\t%d\t%d\t%d\t%d\t%d\n"
                             % (caminho, tam, mt, wstep, jan, regs))
        except OSError as exc:
            aviso("cache", f"nao consegui gravar {self.caminho}: {exc}")


def escreve_plano_por_catalogo(destino: Path, pendentes: list) -> dict:
    """Quebra a lista de pendentes em PASSADAS de um catalogo cada.

    O plano e o mesmo do ./kamces sliding (stages/plano_catalogo.py): um grupo
    por (k, scaled, LISTA DE REFERENCIAS), do catalogo mais leve para o mais
    pesado. A lista de referencias na chave e o que impede um refazer de duas
    arvores (--all) de calcular uma delas contra os catalogos da outra."""
    import plano_catalogo
    return plano_catalogo.escreve_plano(destino, [e["linha"] for e in pendentes])


# ================================================================ main =====
def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--manifesto", type=Path, required=True,
                    help="O manifesto ideal do sliding (5 colunas).")
    ap.add_argument("--pendentes", type=Path, required=True,
                    help="Onde gravar as linhas a refazer.")
    ap.add_argument("--apagar", action="store_true",
                    help="Apaga o que esta quebrado e as pastas .parts orfas. "
                         "Sem isto, so relata.")
    ap.add_argument("--estados", nargs="+", default=list(RUINS),
                    help=f"Quais estados entram na lista. Padrao: {' '.join(RUINS)}")
    ap.add_argument("--rapido", action="store_true",
                    help="So o rodape do Parquet. Nao le colunas nem FASTA.")
    ap.add_argument("--exato", action="store_true",
                    help="Tambem le os comprimentos dos FASTA para saber o "
                         "numero exato de janelas de cada cromossomo.")
    ap.add_argument("--window-size", type=int, default=None,
                    help="w esperado (do config). Usado na conferencia de "
                         "parametros e no calculo do --exato.")
    ap.add_argument("--step", type=int, default=None,
                    help="passo esperado (do config).")
    ap.add_argument("--cache-janelas", type=Path, default=None,
                    help="TSV com as janelas esperadas por FASTA.")
    ap.add_argument("--plano-por-catalogo", type=Path, default=None,
                    help="Pasta onde gravar o plano de passadas de UM catalogo "
                         "por vez (uma lista por k x scaled x referencia, mais "
                         "as listas de consolidacao e um plano.json).")
    ap.add_argument("--consolidar-lista", type=Path, default=None,
                    help="Onde gravar as saidas cujas partes ja estao "
                         "completas: falta so concatenar, sem carregar "
                         "sketch nenhum.")
    ap.add_argument("--limite-apagar", type=float, default=25.0,
                    help="Freio de mao: por cento dos arquivos existentes que a "
                         "limpeza pode apagar sem --forcar. Padrao 25.")
    ap.add_argument("--forcar", action="store_true",
                    help="Solta o freio de mao do --limite-apagar.")
    a = ap.parse_args()

    if not a.manifesto.exists():
        print(f"ERROR [checar] manifesto nao existe: {a.manifesto}", file=sys.stderr)
        return 1
    desconhecidos = [e for e in a.estados if e not in RUINS]
    if desconhecidos:
        print(f"ERROR [checar] estado(s) invalido(s): {', '.join(desconhecidos)}."
              f" Validos: {', '.join(RUINS)}", file=sys.stderr)
        return 1
    if a.rapido and a.exato:
        print("ERROR [checar] --rapido e --exato se excluem", file=sys.stderr)
        return 1

    nivel = "rapida (so rodape)" if a.rapido else (
        "exata (rodape + colunas + FASTA)" if a.exato else
        "funda (rodape + colunas)")
    log("conferencia", f"nivel: {nivel}")

    # ---------------------------------------------------------------- leitura
    entradas = []
    for bruto in a.manifesto.read_text(encoding="utf-8").splitlines():
        if not bruto.strip():
            continue
        campos = bruto.split("\t")
        if len(campos) < 4:
            print(f"ERROR [checar] linha com menos de 4 campos: {bruto[:80]}",
                  file=sys.stderr)
            return 1
        refs = campos[4] if len(campos) >= 5 else ""
        n_refs = len([x for x in refs.split(",") if x]) or 1
        # A JANELA DA LINHA (colunas 6 e 7). Um manifesto antigo, sem elas,
        # cai no --window-size/--step (o config).
        w = int(campos[5]) if len(campos) >= 6 and campos[5].isdigit() else a.window_size
        d = int(campos[6]) if len(campos) >= 7 and campos[6].isdigit() else a.step
        entradas.append({"linha": bruto, "fasta": Path(campos[0]),
                         "destino": Path(campos[1]),
                         "k": campos[2], "scaled": campos[3], "n_refs": n_refs,
                         "w": w, "d": d, "detalhe": ""})
    log("plano", f"{len(entradas)} combinacao(oes) no manifesto ideal")
    if a.exato and any(not (e["w"] and e["d"]) for e in entradas):
        print("ERROR [checar] --exato precisa da janela: colunas 6 e 7 do "
              "manifesto, ou --window-size e --step", file=sys.stderr)
        return 1
    janelas_vistas = sorted({(e["w"], e["d"]) for e in entradas}, key=str)
    if len(janelas_vistas) > 1:
        log("janela", "varias janelas no manifesto: "
                      + ", ".join(f"w={w} d={d}" for w, d in janelas_vistas))

    def chave_cromossomo(e):
        # O numero de janelas depende so do cromossomo e da JANELA (w, d):
        # e o mesmo para todo k, todo scaled e todas as arvores - mas nao
        # entre duas janelas diferentes do mesmo cromossomo.
        return (e["destino"].parent.name, e["w"], e["d"])

    # ------------------------------------------- camadas 0, 1 e 2 por arquivo
    for e in entradas:
        d = e["destino"]
        parts = Path(str(d) + ".parts")
        e["parts"] = parts.is_dir()
        e["janelas"] = None
        if not d.exists():
            if not e["parts"]:
                e["estado"] = "AUSENTE"
                continue
            if a.rapido:
                # nivel rapido nao abre parte nenhuma
                e["estado"] = "RESTO"
                continue
            # LE AS PARTES AGORA, uma vez. O veredito final depende do numero
            # esperado de janelas, que so se sabe depois da 2a passada - entao
            # aqui guarda a contagem e o unico veredito que nao depende dela
            # (PARTE_SUJA), e a 3a passada resolve o resto.
            est_p, det_p, completas = veredito_das_partes(
                Path(str(d) + ".parts"), e["n_refs"], None)
            e["estado"] = est_p
            e["detalhe"] = det_p
            e["janelas"] = completas or None
            e["das_partes"] = True
            continue
        try:
            tam = d.stat().st_size
        except OSError:
            e["estado"] = "ILEGIVEL"; continue
        if tam == 0:
            e["estado"] = "VAZIO"; continue

        pf = abre_parquet(d)
        if pf is None:
            e["estado"] = "ILEGIVEL"; continue
        try:
            colunas = set(pf.schema_arrow.names)
            n_linhas = pf.metadata.num_rows
        except Exception:
            e["estado"] = "ILEGIVEL"; continue

        faltando = [c for c in COLUNAS_MINIMAS if c not in colunas]
        if faltando:
            e["estado"] = "ESQUEMA"
            e["detalhe"] = "faltam colunas: " + ", ".join(faltando[:4])
            continue
        if a.rapido and n_linhas % e["n_refs"] != 0:
            # No nivel rapido isto e tudo o que se sabe: o total nao fecha.
            e["estado"] = "ESTRANHO"
            e["detalhe"] = f"{n_linhas} linha(s), {e['n_refs']} referencia(s)"
            continue

        esperado_par = {"ksize": e["k"], "common_scaled": e["scaled"]}
        if e["w"]:
            esperado_par["window_size"] = e["w"]
        if e["d"]:
            esperado_par["step"] = e["d"]

        if a.rapido:
            faixa = parametros_do_rodape(pf)
            if faixa:
                erro = confere_parametros(faixa, esperado_par)
                if erro:
                    e["estado"] = "PARAMETRO"; e["detalhe"] = erro; continue
            e["janelas"] = n_linhas // e["n_refs"]
            e["estado"] = "OK"
            continue

        janelas, estado, extra = janelas_do_arquivo(d, e["n_refs"])
        if estado:
            e["estado"] = estado
            e["detalhe"] = extra if isinstance(extra, str) else ""
            e["janelas"] = janelas
            continue
        erro = confere_parametros(extra, esperado_par)
        if erro:
            e["estado"] = "PARAMETRO"; e["detalhe"] = erro; continue
        if janelas * e["n_refs"] != n_linhas:
            e["estado"] = "ESTRANHO"
            e["detalhe"] = (f"{n_linhas} linha(s) para {janelas} janela(s) x "
                            f"{e['n_refs']} referencia(s)")
            continue
        e["janelas"] = janelas
        e["estado"] = "OK"          # provisorio: o CURTO sai da comparacao

    # ------------------------------------------ camada 3 (ou o melhor irmao)
    cache = CacheJanelas(a.cache_janelas)
    exato_por_fasta: dict[tuple, int] = {}
    ja_tentados: set = set()

    def chave_fasta(e):
        return (str(e["fasta"]), e["w"], e["d"])

    if a.exato:
        for e in entradas:
            chave = chave_fasta(e)
            if chave in ja_tentados:
                continue
            ja_tentados.add(chave)
            resp = cache.esperado(e["fasta"], e["w"], e["d"])
            if resp is None:
                aviso("exato", f"nao consegui ler {e['fasta']} - este cromossomo "
                               "cai na conta do melhor irmao")
                continue
            if resp[0] == 0:
                # FASTA vazio, ou com registros menores que a janela: nao da
                # para exigir zero janela de um arquivo que TEM janelas - isso
                # seria apagar dados por causa de um FASTA trocado de lugar.
                # Avisa e deixa a conta do melhor irmao decidir.
                aviso("exato", f"{e['fasta'].name}: 0 janela(s) esperada(s) "
                               f"(vazio, ou registros menores que w={e['w']})"
                               " - cai na conta do melhor irmao")
                continue
            exato_por_fasta[chave] = resp[0]
        cache.grava()
        if cache.lidos:
            log("exato", f"{cache.lidos} FASTA lido(s) para contar janelas; "
                         f"{len(exato_por_fasta)} cromossomo(s) com numero exato")
        else:
            log("exato", f"{len(exato_por_fasta)} cromossomo(s) com numero exato "
                         "(todos do cache)")

    # o melhor irmao continua valendo para quem nao tem numero exato
    irmao: dict[tuple, int] = defaultdict(int)
    for e in entradas:
        # inclui as janelas contadas nas PARTES: se a corrida interrompida foi
        # a que chegou mais longe, e dela que sai o melhor palpite
        if e["janelas"]:
            chave = chave_cromossomo(e)
            irmao[chave] = max(irmao[chave], e["janelas"])

    # As partes: com o numero esperado em maos, o que estava como RESTO pode
    # ser PARTE_PRONTA - todas as janelas ali, faltando so concatenar.
    for e in entradas:
        if not e.get("das_partes") or e["estado"] != "RESTO":
            continue
        alvo = exato_por_fasta.get(chave_fasta(e))
        fonte = "FASTA"
        if alvo is None:
            alvo = irmao.get(chave_cromossomo(e), 0)
            fonte = "irmao"
        if alvo and e["janelas"] == alvo:
            e["estado"] = "PARTE_PRONTA"
            e["detalhe"] = (f"{e['janelas']} janela(s) completas nas partes "
                            f"(= as {alvo} esperadas pelo {fonte}): falta so "
                            "concatenar")
        elif alvo:
            e["detalhe"] = (f"{e['janelas'] or 0} de {alvo} janela(s) nas "
                            f"partes (pelo {fonte})")

    curtos = 0
    for e in entradas:
        if e["estado"] != "OK" or not e["janelas"]:
            continue
        alvo = exato_por_fasta.get(chave_fasta(e))
        fonte = "FASTA"
        if alvo is None:
            alvo = irmao.get(chave_cromossomo(e), 0)
            fonte = "irmao"
        if alvo and e["janelas"] < alvo:
            e["estado"] = "CURTO"
            e["detalhe"] = (f"{e['janelas']} janela(s), {alvo} esperada(s) "
                            f"(pelo {fonte})")
            curtos += 1
        elif alvo and e["janelas"] > alvo and fonte == "FASTA":
            e["estado"] = "DUPLICADO"
            e["detalhe"] = (f"{e['janelas']} janela(s), mais que as {alvo} que "
                            "o FASTA comporta")

    # ------------------------------------------------------------- relatorio
    contagem: dict[str, int] = defaultdict(int)
    for e in entradas:
        contagem[e["estado"]] += 1
    log("estado", "  ".join(f"{k}={contagem[k]}" for k in
                            ["OK", *RUINS, *FORA_DO_SLIDING] if contagem[k]))

    # uma linha de exemplo por estado ruim: o numero sozinho nao diz o que houve
    for est in (*RUINS, *FORA_DO_SLIDING):
        if not contagem[est]:
            continue
        exemplo = next((e for e in entradas
                        if e["estado"] == est and e["detalhe"]), None)
        if exemplo is not None:
            log("exemplo", f"{est}: {exemplo['destino'].name} - "
                           f"{exemplo['detalhe']}")

    mostra = exato_por_fasta if exato_por_fasta else irmao

    def rotulo_janela(c) -> str:
        nome = Path(c[0]).name
        return nome if len(janelas_vistas) <= 1 else f"{nome}(w={c[1]},d={c[2]})"

    if mostra:
        amostra = sorted(mostra.items(), key=lambda x: str(x[0]))[:6]
        log("janelas", ("esperadas (FASTA)" if exato_por_fasta else
                        "por cromossomo (melhor irmao)") + ": " +
            ", ".join(f"{rotulo_janela(c)}={n}" for c, n in amostra) +
            (" ..." if len(mostra) > 6 else ""))
    if not a.exato and not a.rapido:
        log("ressalva", "sem --exato, um cromossomo com TODOS os arquivos "
                        "curtos pela mesma quantidade nao e sinalizado")

    # --------------------------------------------------------------- limpeza
    # O --estados restringe as DUAS coisas: o que se apaga e o que se refaz.
    # Se apagasse tudo e refizesse so a categoria pedida, um `--estados VAZIO`
    # deixaria os ILEGIVEL e os CURTO apagados e FORA da lista - ou seja, um
    # buraco no lugar de um arquivo ruim, que so a proxima corrida veria (como
    # AUSENTE).
    quer = set(a.estados)
    alvos = [e for e in entradas
             if e["estado"] in APAGAVEIS and e["estado"] in quer]
    existentes = sum(1 for e in entradas
                     if e["estado"] != "AUSENTE" and e["estado"] != "RESTO")

    if a.apagar and alvos and existentes:
        fatia = 100.0 * len(alvos) / existentes
        if fatia > a.limite_apagar and not a.forcar:
            print("", file=sys.stderr)
            print("!" * 70, file=sys.stderr)
            print(f" FREIO DE MAO: a limpeza apagaria {len(alvos)} de "
                  f"{existentes} arquivos existentes ({fatia:.1f}%),", file=sys.stderr)
            print(f" acima do limite de {a.limite_apagar:.0f}%.", file=sys.stderr)
            print("", file=sys.stderr)
            print(" Isso costuma ser um parametro trocado no config.sh (STEP,",
                  file=sys.stderr)
            print(" WINDOW_SIZE), que condena a arvore inteira de uma vez - e nao",
                  file=sys.stderr)
            print(" um punhado de arquivos truncados. Confira os exemplos acima.",
                  file=sys.stderr)
            print("", file=sys.stderr)
            print(" Para apagar mesmo assim: --forcar (no refazer, --forcar).",
                  file=sys.stderr)
            print(" Para so olhar: --varrer.", file=sys.stderr)
            print("!" * 70, file=sys.stderr)
            return 1
        apagados = 0
        for e in alvos:
            try:
                e["destino"].unlink()
                log("apaga", f"{e['estado']}: {e['destino']}")
                apagados += 1
            except OSError as exc:
                aviso("apaga", f"nao consegui apagar {e['destino']}: {exc}")
        # .parts orfa: ou o final ja existe e ela nao serve mais, ou o final
        # acabou de ser apagado. Nos dois casos ela so confunde a retomada.
        for e in entradas:
            if not e["parts"]:
                continue
            if e["estado"] in APAGAVEIS or e["estado"] == "OK":
                p = Path(str(e["destino"]) + ".parts")
                try:
                    shutil.rmtree(p); log("apaga", f"parts orfa: {p}"); apagados += 1
                except OSError as exc:
                    aviso("apaga", f"nao consegui apagar {p}: {exc}")
        log("limpeza", f"{apagados} arquivo(s)/pasta(s) removido(s)")
    elif alvos:
        log("limpeza", f"{len(alvos)} arquivo(s) quebrado(s); nada apagado "
                       "(rode com --apagar)")
    else:
        log("limpeza", "nada a apagar")

    # ------------------------------------------------- lista do consolidar
    prontas = [e for e in entradas if e["estado"] == "PARTE_PRONTA"]
    if a.consolidar_lista is not None:
        a.consolidar_lista.parent.mkdir(parents=True, exist_ok=True)
        a.consolidar_lista.write_text(
            "".join(e["linha"] + "\n" for e in prontas), encoding="utf-8")
    if prontas:
        log("consolidar", f"{len(prontas)} saida(s) com TODAS as janelas nas "
                          "partes: nada a recalcular, falta so concatenar")
        if a.consolidar_lista is None:
            aviso("consolidar", "sem --consolidar-lista elas ficam de fora: o "
                                "sliding refaria a carga das referencias so "
                                "para concatenar")

    sujas = [e for e in entradas if e["estado"] == "PARTE_SUJA"]
    if sujas:
        print("", flush=True)
        print("!" * 70, flush=True)
        print(f" {len(sujas)} pasta(s) .parts com par (janela, referencia) "
              "REPETIDO.", flush=True)
        print(" O sliding recusa retomar dai - ele aborta com \"duplicate "
              "comparison\" -", flush=True)
        print(" entao re-submeter nao resolve, e por isso elas NAO entram na "
              "lista.", flush=True)
        print(" Elas tambem NAO sao apagadas: quem decide jogar fora trabalho "
              "parcial", flush=True)
        print(" e voce. Para refazer do zero uma delas:", flush=True)
        print(f"   rm -rf {sujas[0]['destino']}.parts", flush=True)
        print(" e rode o refazer de novo (ela vira AUSENTE).", flush=True)
        print("!" * 70, flush=True)

    # -------------------------------------------------------------- pendentes
    pendentes = [e for e in entradas
                 if e["estado"] in quer and e["estado"] not in FORA_DO_SLIDING]
    pend = [e["linha"] for e in pendentes]
    if a.plano_por_catalogo is not None and pendentes:
        escreve_plano_por_catalogo(a.plano_por_catalogo, pendentes)
    a.pendentes.parent.mkdir(parents=True, exist_ok=True)
    a.pendentes.write_text("".join(x + "\n" for x in pend), encoding="utf-8")
    log("saida", f"{len(pend)} tarefa(s) a refazer em {a.pendentes}")
    if contagem["OK"]:
        log("integridade", f"{contagem['OK']} arquivo(s) conferido(s) e "
                           f"intacto(s) no nivel {nivel.split(' ')[0]}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
