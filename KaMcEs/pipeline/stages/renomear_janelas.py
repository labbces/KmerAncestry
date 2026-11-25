#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
renomear_janelas.py - poe a janela (_w{w}_d{d}) no nome das saidas antigas
do sliding.

Ate out/2026 a saida era {cromossomo}_k{k}_sc{N}.parquet, sem a janela; agora
e {cromossomo}_k{k}_sc{N}_w{w}_d{d}.parquet. Este script le o w e o d GRAVADOS
em cada arquivo - as colunas window_size e step, pelas estatisticas do rodape
quando existem, senao lendo as duas colunas - e renomeia. Nada e recalculado,
e o nome novo sai do que o arquivo diz, nao do config.sh.

    python3 renomear_janelas.py --arvores ARVORE [ARVORE ...] [--aplicar]

Sem --aplicar, so mostra o que faria. As pastas .parts (corridas
interrompidas) vao junto, pelo w e d das partes.

FICA DE FORA, com aviso:
  misturado   o w ou o d varia DENTRO do arquivo (duas corridas no mesmo
              arquivo): o refazer classifica como PARAMETRO e refaz
  ilegivel    o rodape nao abre, ou faltam as colunas window_size/step
  vazio       0 linhas: nao ha o que ler
  discorda    a pasta .parts e o arquivo final ao lado dizem janelas
              diferentes
  ocupado     o nome novo ja existe
"""
from __future__ import annotations

import argparse
import os
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from checar_sliding import abre_parquet, parametros_do_rodape   # noqa: E402

R_FINAL = re.compile(r"^(?P<base>.+_k\d+_sc\d+)\.parquet$")
R_PARTS = re.compile(r"^(?P<base>.+_k\d+_sc\d+)\.parquet\.parts$")
R_JA_TEM = re.compile(r"_w\d+_d\d+\.parquet(?:\.parts)?$")


def log(etapa: str, msg: str) -> None:
    print(f"INFO [{etapa}] {msg}", flush=True)


def aviso(etapa: str, msg: str) -> None:
    print(f"AVISO [{etapa}] {msg}", flush=True)


def janela_do_parquet(caminho: Path):
    """('ok', (w, d)) ou (estado, detalhe) para um arquivo .parquet."""
    pf = abre_parquet(caminho)
    if pf is None:
        return "ilegivel", "o rodape nao abre"
    try:
        nomes = set(pf.schema_arrow.names)
        n = pf.metadata.num_rows
    except Exception:
        return "ilegivel", "o rodape nao abre"
    if not {"window_size", "step"} <= nomes:
        return "ilegivel", "sem as colunas window_size/step"
    if n == 0:
        return "vazio", "0 linhas"
    faixa = parametros_do_rodape(pf)
    if not faixa or "window_size" not in faixa or "step" not in faixa:
        # sem estatisticas no rodape: le as duas colunas (constantes, baratas)
        try:
            import pyarrow.compute as pc
            tab = pf.read(columns=["window_size", "step"])
            faixa = {}
            for col in ("window_size", "step"):
                mm = pc.min_max(tab.column(col))
                faixa[col] = [mm["min"].as_py(), mm["max"].as_py()]
        except Exception as exc:
            return "ilegivel", f"nao consegui ler window_size/step ({exc})"
    (wlo, whi), (dlo, dhi) = faixa["window_size"], faixa["step"]
    if wlo is None or dlo is None:
        return "ilegivel", "window_size/step vazios"
    if wlo != whi or dlo != dhi:
        return "misturado", f"w {wlo}..{whi}, d {dlo}..{dhi}"
    return "ok", (int(wlo), int(dlo))


def janela_das_partes(pasta: Path):
    """A janela de uma pasta .parts: todas as partes tem de concordar."""
    partes = sorted(p for p in pasta.glob("part-*.parquet") if not p.name.startswith("."))
    if not partes:
        return "vazio", "pasta .parts sem partes"
    vistas = set()
    for p in partes:
        est, val = janela_do_parquet(p)
        if est == "vazio":
            continue
        if est != "ok":
            return est, f"{p.name}: {val}"
        vistas.add(val)
    if not vistas:
        return "vazio", "so partes vazias"
    if len(vistas) > 1:
        return "misturado", "partes de janelas diferentes: " + ", ".join(
            f"w={w} d={d}" for w, d in sorted(vistas))
    return "ok", vistas.pop()


def planeja(arvores):
    """As renomeacoes (origem, destino) e os casos que ficam de fora."""
    renomear, fora = [], []
    ja_tinham = 0
    janelas = Counter()
    for arvore in arvores:
        arvore = Path(arvore)
        if not arvore.is_dir():
            aviso("arvore", f"nao existe: {arvore}")
            continue
        for crom in sorted(p for p in arvore.iterdir() if p.is_dir()):
            itens = defaultdict(dict)     # base -> {"final": Path, "parts": Path}
            for p in sorted(crom.iterdir()):
                if p.name.startswith("."):
                    continue
                if R_JA_TEM.search(p.name):
                    ja_tinham += 1
                    continue
                m = R_FINAL.match(p.name)
                if m and p.is_file():
                    itens[m["base"]]["final"] = p
                    continue
                m = R_PARTS.match(p.name)
                if m and p.is_dir():
                    itens[m["base"]]["parts"] = p
            for base, par in sorted(itens.items()):
                ver = {}
                for tipo, caminho in par.items():
                    ver[tipo] = (janela_do_parquet(caminho) if tipo == "final"
                                 else janela_das_partes(caminho))
                oks = {v[1] for v in ver.values() if v[0] == "ok"}
                ruins = {t: v for t, v in ver.items() if v[0] != "ok"}
                if len(oks) > 1:
                    for caminho in par.values():
                        fora.append((caminho, "discorda", "o final e as .parts dizem "
                                     + " e ".join(f"w={w} d={d}" for w, d in sorted(oks))))
                    continue
                if not oks:
                    for tipo, (est, det) in ruins.items():
                        fora.append((par[tipo], est, det))
                    continue
                w, d = oks.pop()
                janelas[(w, d)] += 1
                for tipo, caminho in par.items():
                    if tipo in ruins:
                        # o outro lado tem janela: este (vazio/ilegivel) fica de fora
                        fora.append((caminho, ruins[tipo][0], ruins[tipo][1]))
                        continue
                    sufixo = ".parquet" if tipo == "final" else ".parquet.parts"
                    destino = caminho.with_name(f"{base}_w{w}_d{d}{sufixo}")
                    if destino.exists():
                        fora.append((caminho, "ocupado", f"{destino.name} ja existe"))
                        continue
                    renomear.append((caminho, destino))
    return renomear, fora, ja_tinham, janelas


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--arvores", type=Path, nargs="+", required=True,
                    help="As arvores de indices do sliding (INDEXES_DIR e irmas).")
    ap.add_argument("--aplicar", action="store_true",
                    help="Renomeia de verdade. Sem isto, so mostra o plano.")
    a = ap.parse_args()

    renomear, fora, ja_tinham, janelas = planeja(a.arvores)
    for arvore in a.arvores:
        n = sum(1 for o, _d in renomear if Path(arvore) in o.parents)
        log("arvore", f"{arvore}: {n} a renomear")
    if janelas:
        log("janelas", "gravadas nos arquivos: " + ", ".join(
            f"w={w} d={d} ({n} saida(s))" for (w, d), n in janelas.most_common()))
    log("plano", f"{len(renomear)} a renomear; {ja_tinham} ja tinham a janela no nome; "
                 f"{len(fora)} de fora")
    for origem, destino in renomear[:5]:
        log("exemplo", f"{origem.parent.name}/{origem.name} -> {destino.name}")
    if fora:
        por_estado = Counter(est for _c, est, _d in fora)
        log("fora", "  ".join(f"{est}={n}" for est, n in sorted(por_estado.items())))
        for est in sorted(por_estado):
            caminho, _e, det = next(x for x in fora if x[1] == est)
            aviso("fora", f"{est}: {caminho.parent.name}/{caminho.name} - {det}")
    if not a.aplicar:
        if renomear:
            log("fim", "nada foi renomeado. Para renomear: ./kamces renomear-janelas --aplicar")
        return 0

    feitos, falhas = 0, 0
    for origem, destino in renomear:
        try:
            if destino.exists():
                raise OSError(f"{destino.name} apareceu no meio")
            os.rename(origem, destino)
            feitos += 1
        except OSError as exc:
            falhas += 1
            aviso("renomear", f"{origem}: {exc}")
    log("fim", f"{feitos} renomeado(s){f', {falhas} falha(s)' if falhas else ''}")
    return 1 if falhas else 0


if __name__ == "__main__":
    raise SystemExit(main())
