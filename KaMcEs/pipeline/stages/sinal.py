#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
sinal.py - O SINAL DA SEGMENTACAO: a diferenca de contencao entre
S. spontaneum e S. officinarum em cada janela (./kamces signal).

    diff = contencao(spontaneum) - contencao(officinarum)

Positivo = a janela se parece mais com spontaneum; negativo = com officinarum.
Uma troca de ancestralidade vira uma mudanca de MEDIA do diff, que e o que o
./kamces rupture (ruptures, custo L2) procura.

SEM SOBREPOSICAO (pedido do Yuri, 14/12). Com janela de 1 Mb e passo de 1 kb,
duas janelas vizinhas sao 99,9% a mesma sequencia, e os custos do ruptures
supoem amostras quase independentes: com o sinal autocorrelacionado, a
penalidade nao segura e sobram pontos de troca. Por isso o sinal fica com uma
janela a cada --passo-sinal pb (padrao: o proprio tamanho da janela, ou seja,
janelas lado a lado, sem sobreposicao), a partir da primeira de cada registro.
--passo-sinal igual ao passo do sliding guarda todas.

Entrada: os .parquet do sliding (uma linha por janela x catalogo). Cada
janela tem de ter um catalogo de spontaneum e um de officinarum (a raiz do
nome do catalogo, pela regra do inteiro.py); os outros sao ignorados.

Saida: um TSV por .parquet, <nome do parquet>_p<passo>_sinal.tsv, com as
colunas
  record_id, window_size, step, ksize, scaled, start, end,
  cont_officinarum, cont_spontaneum, diff, window_hash_count
NA no diff (e nas contencoes) quando a janela nao tem hash ou o valor nao e
numero: o rupture pula essas janelas. Escrito num temporario e renomeado no
fim.

    python3 sinal.py --pasta INDEXES_DIR_repetitivo/Chr01_Hap1 --saida SAIDA/Chr01_Hap1 \\
        [--w 1000000 --d 1000] [--ks 50] [--scaleds 500] [--passo-sinal 1000000] \\
        [--especies officinarum robustum spontaneum barberi]
"""
from __future__ import annotations

import argparse
import csv
import os
import sys
import traceback
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pre_rolling_mode as prm            # noqa: E402  (a escolha e a leitura dos .parquet)
from inteiro import especie_de            # noqa: E402  (a raiz do nome do catalogo)

A, B = "spontaneum", "officinarum"        # diff = A - B
COLUNAS = ["record_id", "window_size", "step", "ksize", "scaled", "start", "end",
           f"cont_{B}", f"cont_{A}", "diff", "window_hash_count"]
Recusado = prm.Recusado
log = prm.log


def parse_args(argv=None):
    p = argparse.ArgumentParser(description="O sinal da segmentacao: contencao de "
                                            "spontaneum menos a de officinarum, por janela.")
    p.add_argument("--pasta", required=True,
                   help="pasta de um cromossomo na arvore do sliding, ou um .parquet")
    p.add_argument("--saida", required=True, help="pasta onde os TSV sao escritos")
    p.add_argument("--w", type=int, help="so os *_w<w>_d<d>.parquet desta janela (pb)")
    p.add_argument("--d", type=int, help="o passo da janela (pb); vai junto com --w")
    p.add_argument("--ks", type=int, nargs="+", help="so estes k (padrao: todos)")
    p.add_argument("--scaleds", type=int, nargs="+", help="so estes scaled (padrao: todos)")
    p.add_argument("--especies", nargs="+", default=["officinarum", "robustum", "spontaneum",
                                                     "barberi"],
                   help="as especies (o SPECIES do config): a raiz do nome de cada catalogo")
    p.add_argument("--passo-sinal", type=int, default=0,
                   help="uma janela a cada N pb (padrao 0 = o tamanho da janela: sem "
                        "sobreposicao); tem de ser multiplo do passo do sliding")
    args = p.parse_args(argv)
    if (args.w is None) != (args.d is None):
        p.error("--w e --d vao juntos")
    if args.passo_sinal < 0:
        p.error("--passo-sinal nao pode ser negativo")
    for e in (A, B):
        if e not in args.especies:
            p.error(f"{e} nao esta no --especies ({' '.join(args.especies)})")
    return args


def matriz(dados: dict, especies) -> dict:
    """As janelas em ordem (registro, inicio) e, para cada uma, a contencao de
    spontaneum e a de officinarum. Recusa o arquivo se faltar linha de algum
    catalogo, como o pre-rolling-mode."""
    import numpy as np

    n = dados["linhas"]
    rec, registros = dados["record_id"]
    ref, catalogos = dados["reference_name"]
    if n == 0:
        raise Recusado("o arquivo nao tem linhas")
    n_cat = len(catalogos)
    if n % n_cat != 0:
        raise Recusado(f"{n} linhas nao e multiplo de {n_cat} catalogos (Parquet truncado?)")
    constantes = {}
    for col in prm.CONSTANTES:
        v = dados[col]
        if v.min() != v.max():
            raise Recusado(f"{col} varia dentro do arquivo ({v.min()} a {v.max()})")
        constantes[col] = int(v[0])
    raiz = [especie_de(c, especies) for c in catalogos]
    cols = {}
    for e in (A, B):
        achados = [i for i, r in enumerate(raiz) if r == e]
        if len(achados) != 1:
            raise Recusado(f"{'nenhum' if not achados else 'mais de um'} catalogo de {e} neste "
                           f"arquivo (ha: {', '.join(catalogos)})")
        cols[e] = achados[0]

    ordem = np.lexsort((ref, dados["start"], rec))
    n_jan = n // n_cat
    Reg, Ini, Cat, Fim = (x[ordem].reshape(n_jan, n_cat)
                          for x in (rec, dados["start"], ref, dados["end"]))
    if ((Reg != Reg[:, :1]).any() or (Ini != Ini[:, :1]).any() or (Fim != Fim[:, :1]).any()
            or (Cat != np.arange(n_cat)).any()):
        raise Recusado(f"nem toda janela tem uma linha de cada um dos {n_cat} catalogos "
                       "(Parquet truncado ou duplicado?)")
    M = dados["window_containment_in_reference"][ordem].astype(np.float64).reshape(n_jan, n_cat)
    hc = (dados["window_hash_count"][ordem].reshape(n_jan, n_cat)[:, 0]
          if dados["window_hash_count"] is not None else np.full(n_jan, -1))
    return {"registro": np.array(registros, dtype=object)[Reg[:, 0]],
            "start": Ini[:, 0], "end": Fim[:, 0], "hash": hc,
            A: M[:, cols[A]], B: M[:, cols[B]], "constantes": constantes,
            "catalogos": (catalogos[cols[A]], catalogos[cols[B]])}


def poda(m: dict, passo: int) -> "np.ndarray":
    """Os indices das janelas que ficam: a cada `passo` pb, a partir da primeira
    janela de cada registro."""
    import numpy as np

    c = m["constantes"]
    if passo % c["step"] != 0:
        raise Recusado(f"--passo-sinal {passo} nao e multiplo do passo do sliding ({c['step']})")
    reg, ini = m["registro"], m["start"]
    novo = np.r_[True, reg[1:] != reg[:-1]]
    primeiro = np.maximum.accumulate(np.where(novo, np.arange(len(ini)), 0))
    return np.flatnonzero((ini - ini[primeiro]) % passo == 0)


def grava(caminho: Path, m: dict, idx) -> dict:
    """Escreve o TSV das janelas idx; devolve o resumo para o log."""
    import numpy as np

    c = m["constantes"]
    a, b, hc = m[A][idx], m[B][idx], m["hash"][idx]
    ok = np.isfinite(a) & np.isfinite(b) & (hc != 0)
    diff = np.where(ok, a - b, np.nan)
    caminho.parent.mkdir(parents=True, exist_ok=True)
    tmp = caminho.with_name(f".{caminho.name}.{os.getpid()}.tmp")

    def num(v):
        return "NA" if v != v else repr(float(v))
    try:
        with tmp.open("w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(COLUNAS)
            for r, s, e, vb, va, d, h, o in zip(m["registro"][idx].tolist(), m["start"][idx].tolist(),
                                                m["end"][idx].tolist(), b.tolist(), a.tolist(),
                                                diff.tolist(), hc.tolist(), ok.tolist()):
                w.writerow((r, c["window_size"], c["step"], c["ksize"], c["scaled"], s, e,
                            num(vb) if o else "NA", num(va) if o else "NA", num(d),
                            "NA" if h < 0 else h))
        os.replace(tmp, caminho)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise
    d_ok = diff[ok]
    return {"n": int(len(idx)), "na": int((~ok).sum()),
            "pos": int((d_ok > 0).sum()), "neg": int((d_ok < 0).sum()),
            "media": float(d_ok.mean()) if d_ok.size else float("nan")}


def roda(args) -> int:
    saida = Path(args.saida)
    arquivos = prm.arquivos_de(args)
    log("inicio", f"{len(arquivos)} arquivo(s) de {args.pasta} -> {saida}; "
                  f"diff = contencao({A}) - contencao({B})")
    falhas = 0
    for arq in arquivos:
        try:
            m = matriz(prm.le_parquet(arq), args.especies)
            passo = args.passo_sinal or m["constantes"]["window_size"]
            idx = poda(m, passo)
            destino = saida / f"{arq.name[:-len('.parquet')]}_p{passo}_sinal.tsv"
            r = grava(destino, m, idx)
        except Recusado as exc:
            falhas += 1
            log(arq.name, f"RECUSADO: {exc}", "ERROR")
            continue
        except Exception as exc:                # noqa: BLE001  (Parquet ilegivel)
            falhas += 1
            log(arq.name, f"RECUSADO: nao deu para ler ({type(exc).__name__}: {exc})", "ERROR")
            continue
        log(arq.name, f"{len(m['start']):,} janelas no Parquet -> {r['n']:,} no sinal "
                      f"(uma a cada {passo:,} pb); catalogos {m['catalogos'][0]} - "
                      f"{m['catalogos'][1]}; diff > 0 em {r['pos']:,}, < 0 em {r['neg']:,}, "
                      f"NA em {r['na']:,}; media {r['media']:.4g} -> {destino}")
    if falhas:
        log("fim", f"{falhas} de {len(arquivos)} arquivo(s) recusado(s) (veja acima)", "ERROR")
        return 1
    log("fim", f"{len(arquivos)} sinal(is) em {saida}")
    return 0


def main(argv=None) -> int:
    args = parse_args(argv)
    try:
        return roda(args)
    except Recusado as exc:
        log("signal", str(exc), "ERROR")
        return 1
    except KeyboardInterrupt:
        log("signal", "interrompido (usuario ou fila)", "ERROR")
        return 130
    except Exception as exc:                    # noqa: BLE001
        log("inesperado", f"{type(exc).__name__}: {exc}", "ERROR")
        traceback.print_exc()
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
