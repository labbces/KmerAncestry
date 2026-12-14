#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ruptura.py - OS PONTOS DE TROCA DO SINAL, com o ruptures (./kamces rupture).

Le os TSV do ./kamces signal (o diff = contencao de spontaneum menos a de
officinarum, janelas sem sobreposicao) e, registro a registro, acha onde a
MEDIA do diff muda: busca Pelt com custo L2, pela implementacao em C do
ruptures (KernelCPD com nucleo linear, que e o mesmo custo L2).

A PENALIDADE. O custo L2 cresce com a variancia do sinal, que muda de um
registro para outro. Para um mesmo valor valer em todos, o diff de cada
registro e dividido por uma estimativa robusta do ruido,
    sigma = 1,4826 * MAD(diferencas entre janelas vizinhas) / raiz(2),
que nao e afetada pelas trocas de media (so os pares que cruzam uma troca
mudam). Com o sinal nessa escala, a penalidade e
    pen = beta * ln(n)        (n = janelas com valor no registro)
e beta = 2 e a do BIC. --pen recebe uma LISTA de beta: o ajuste e feito uma
vez e cada beta da a sua segmentacao, para a calibracao (na R570) escolher.

--min-seg: o menor segmento, em pb (convertido em janelas do sinal; no
minimo 2, o padrao do ruptures). Janelas NA (sem hash) ficam fora do ajuste.

Saida: um TSV por sinal, <nome do sinal sem _sinal>_rupturas.tsv, uma linha
por segmento e por beta:
  record_id, beta, pen, n_trocas, segmento, start, end, n_janelas,
  media_officinarum, media_spontaneum, media_diff, rotulo
start e end: o primeiro segmento comeca no inicio da primeira janela e o
ultimo termina no fim da ultima; entre dois segmentos, o limite fica no meio
do caminho entre os centros das janelas vizinhas (como na pintura vencedora).
Com janelas sem sobreposicao, isso e exatamente o fim de uma e o inicio da
outra; com sobreposicao, os segmentos nao se sobrepoem.
rotulo = spontaneum se a media do diff e positiva, officinarum se negativa,
empate se zero. n_trocas = segmentos do registro menos 1, naquele beta.

    python3 ruptura.py --pasta RUPTURAS_DIR/sinal/<conjunto>/Chr01_Hap1 \\
        --saida RUPTURAS_DIR/pontos/<conjunto>/Chr01_Hap1 --pen 1 2 5 10 20 \\
        [--min-seg 2000000] [--ks 50] [--scaleds 500] [--w 1000000 --d 1000]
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

COLUNAS = ["record_id", "beta", "pen", "n_trocas", "segmento", "start", "end", "n_janelas",
           "media_officinarum", "media_spontaneum", "media_diff", "rotulo"]
NOME = re.compile(r"^(?P<base>.+_k(?P<k>\d+)_sc(?P<sc>\d+)_w(?P<W>\d+)_d(?P<D>\d+)_p(?P<P>\d+))"
                  r"_sinal\.tsv$")
EMPATE = "empate"


class Recusado(Exception):
    """Um sinal que nao da para segmentar; os outros da pasta continuam."""


def log(etapa: str, msg: str, nivel: str = "INFO") -> None:
    print(f"{nivel} [{etapa}] {msg}", flush=True)


def parse_args(argv=None):
    p = argparse.ArgumentParser(description="Pontos de troca do sinal (diff) com o ruptures.")
    p.add_argument("--pasta", required=True,
                   help="pasta de um cromossomo na arvore do signal, ou um TSV dele")
    p.add_argument("--saida", required=True, help="pasta onde os TSV sao escritos")
    p.add_argument("--pen", type=float, nargs="+", required=True,
                   help="os beta da penalidade (pen = beta * ln n, no sinal padronizado)")
    p.add_argument("--min-seg", type=int, default=0,
                   help="o menor segmento, em pb (0 = duas janelas do sinal, o minimo)")
    p.add_argument("--ks", type=int, nargs="+", help="so estes k")
    p.add_argument("--scaleds", type=int, nargs="+", help="so estes scaled")
    p.add_argument("--w", type=int, help="so os sinais desta janela do sliding (pb)")
    p.add_argument("--d", type=int, help="o passo da janela do sliding (pb); vai com --w")
    args = p.parse_args(argv)
    if (args.w is None) != (args.d is None):
        p.error("--w e --d vao juntos")
    if any(b <= 0 for b in args.pen):
        p.error("--pen: beta tem de ser positivo")
    if args.min_seg < 0:
        p.error("--min-seg nao pode ser negativo")
    return args


def arquivos_de(args) -> list:
    pasta = Path(args.pasta)
    if pasta.is_file():
        if NOME.match(pasta.name) is None:
            raise Recusado(f"{pasta.name} nao tem o nome de um sinal do ./kamces signal")
        return [pasta]
    if not pasta.is_dir():
        raise Recusado(f"{pasta} nao existe")
    escolhidos = []
    for p in sorted(pasta.glob("*_sinal.tsv")):
        m = NOME.match(p.name)
        if m is None or p.name.startswith("."):
            continue
        if args.ks and int(m["k"]) not in args.ks:
            continue
        if args.scaleds and int(m["sc"]) not in args.scaleds:
            continue
        if args.w is not None and (int(m["W"]), int(m["D"])) != (args.w, args.d):
            continue
        escolhidos.append(p)
    if not escolhidos:
        raise Recusado(f"nenhum sinal do pedido em {pasta}")
    return escolhidos


def le_sinal(arq: Path) -> list:
    """[(registro, inicio, fim, cont_of, cont_sp, diff)], arrays por registro, na
    ordem do arquivo."""
    import numpy as np

    regs: dict = {}
    with arq.open(encoding="utf-8", newline="") as fh:
        leitor = csv.DictReader(fh, delimiter="\t")
        faltam = [c for c in ("record_id", "start", "end", "cont_officinarum",
                              "cont_spontaneum", "diff") if c not in (leitor.fieldnames or ())]
        if faltam:
            raise Recusado(f"faltam as colunas {', '.join(faltam)} (e um sinal do ./kamces signal?)")
        for r in leitor:
            if r["diff"] in ("", "NA"):
                continue
            regs.setdefault(r["record_id"], []).append(
                (int(r["start"]), int(r["end"]), float(r["cont_officinarum"]),
                 float(r["cont_spontaneum"]), float(r["diff"])))
    saida = []
    for rec, linhas in regs.items():
        a = np.array(linhas, dtype=np.float64)
        if len(a) > 1 and (np.diff(a[:, 0]) <= 0).any():
            raise Recusado(f"as janelas de {rec} nao estao em ordem de inicio")
        saida.append((rec, a[:, 0].astype(np.int64), a[:, 1].astype(np.int64),
                      a[:, 2], a[:, 3], a[:, 4]))
    return saida


def sigma_robusto(x) -> float:
    """O desvio do ruido pela MAD das diferencas entre vizinhas (as trocas de
    media mexem so nos poucos pares que as cruzam)."""
    import numpy as np

    if len(x) < 3:
        return 0.0
    d = np.diff(x)
    s = 1.4826 * float(np.median(np.abs(d - np.median(d)))) / math.sqrt(2)
    if s == 0.0:                                  # sinal quase constante: o desvio comum
        s = float(np.std(x))
    return s


def segmenta(z, betas, min_size: int) -> dict:
    """{beta: [fins dos segmentos]} com o Pelt (custo L2) do ruptures."""
    import ruptures as rpt

    n = len(z)
    if n < 2 * min_size:                          # nao cabe nem uma troca
        return {b: [n] for b in betas}
    algo = rpt.KernelCPD(kernel="linear", min_size=min_size, jump=1).fit(z.reshape(-1, 1))
    return {b: list(algo.predict(pen=b * math.log(n))) for b in betas}


def limite(ini, fim, i: int) -> int:
    """O fim do segmento que termina antes da janela i: o meio do caminho entre
    o centro da janela i-1 e o da janela i."""
    c0 = (int(ini[i - 1]) + int(fim[i - 1])) / 2
    c1 = (int(ini[i]) + int(fim[i])) / 2
    return int(math.floor((c0 + c1) / 2))


def rotulo(media: float) -> str:
    return "spontaneum" if media > 0 else "officinarum" if media < 0 else EMPATE


def processa(arq: Path, saida: Path, args) -> list:
    m = NOME.match(arq.name)
    passo = int(m["P"])
    min_size = max(2, math.ceil(args.min_seg / passo))
    destino = saida / f"{m['base']}_rupturas.tsv"
    destino.parent.mkdir(parents=True, exist_ok=True)
    tmp = destino.with_name(f".{destino.name}.{os.getpid()}.tmp")
    resumo = []
    try:
        with tmp.open("w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(COLUNAS)
            for rec, ini, fim, cof, csp, diff in le_sinal(arq):
                n = len(diff)
                if n == 0:
                    continue
                s = sigma_robusto(diff)
                if s > 0:
                    fins = segmenta(diff / s, args.pen, min_size)
                else:                              # sinal constante: um segmento so
                    fins = {b: [n] for b in args.pen}
                trocas = []
                for b in args.pen:
                    pen = b * math.log(n) if n > 1 else 0.0
                    ini_seg = 0
                    for j, f in enumerate(fins[b], 1):
                        md = float(diff[ini_seg:f].mean())
                        x0 = int(ini[0]) if ini_seg == 0 else limite(ini, fim, ini_seg) + 1
                        x1 = int(fim[-1]) if f == n else limite(ini, fim, f)
                        w.writerow((rec, repr(b), f"{pen:.6g}", len(fins[b]) - 1, j,
                                    x0, x1, f - ini_seg,
                                    repr(float(cof[ini_seg:f].mean())),
                                    repr(float(csp[ini_seg:f].mean())), repr(md), rotulo(md)))
                        ini_seg = f
                    trocas.append(f"beta {b:g}: {len(fins[b]) - 1}")
                resumo.append(f"{rec}: {n:,} janelas, sigma {s:.3g}, min {min_size} janela(s); "
                              f"trocas por beta -> {', '.join(trocas)}")
        os.replace(tmp, destino)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise
    return resumo + [f"-> {destino}"]


def roda(args) -> int:
    saida = Path(args.saida)
    arquivos = arquivos_de(args)
    log("inicio", f"{len(arquivos)} sinal(is) de {args.pasta}; Pelt + L2 (KernelCPD linear); "
                  f"beta {' '.join(f'{b:g}' for b in args.pen)}; min-seg {args.min_seg:,} pb")
    falhas = 0
    for arq in arquivos:
        try:
            for linha in processa(arq, saida, args):
                log(arq.name, linha)
        except Recusado as exc:
            falhas += 1
            log(arq.name, f"RECUSADO: {exc}", "ERROR")
        except (OSError, ValueError) as exc:
            falhas += 1
            log(arq.name, f"RECUSADO: nao deu para ler ({type(exc).__name__}: {exc})", "ERROR")
    if falhas:
        log("fim", f"{falhas} de {len(arquivos)} sinal(is) recusado(s) (veja acima)", "ERROR")
        return 1
    log("fim", f"{len(arquivos)} arquivo(s) de rupturas em {saida}")
    return 0


def main(argv=None) -> int:
    args = parse_args(argv)
    try:
        import ruptures  # noqa: F401
    except ImportError:
        log("rupture", "o pacote ruptures nao esta instalado: ./kamces setup ... ruptures "
                       "(veja o README, secao do rupture)", "ERROR")
        return 1
    try:
        return roda(args)
    except Recusado as exc:
        log("rupture", str(exc), "ERROR")
        return 1
    except KeyboardInterrupt:
        log("rupture", "interrompido (usuario ou fila)", "ERROR")
        return 130
    except Exception as exc:                      # noqa: BLE001
        log("inesperado", f"{type(exc).__name__}: {exc}", "ERROR")
        traceback.print_exc()
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
