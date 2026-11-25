#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
normalizados.py - poe os catalogos NORMALIZADOS (normalizacao digital) no
padrao de nomes do KaMcEs, por ligacao simbolica.

Os normalizados sao feitos fora do KaMcEs e chegam como

    {especie}_k{K}_sc{N}_normalized.sig      (em CATALOGS_NORM_DIR)

O sliding, o cache, o refs e o hist acham cada catalogo pelo nome
{rotulo}_{k}_scaled{N}.sig, dentro de CATALOGS_DIR. Em vez de ensinar um
segundo padrao a cada um, este script cria em CATALOGS_DIR uma ligacao com o
nome canonico:

    {especie}_normalizado_{k}_scaled{N}.sig  ->  .../{especie}_k{K}_sc{N}_normalized.sig

O rotulo fica {especie}_normalizado - distinto do {especie} dos completos, o
que importa para a cache .npy (que e por rotulo) e para a legenda dos
graficos. Os originais nao sao tocados: a ligacao e so um nome.

Idempotente. Uma ligacao que ja aponta para o lugar certo fica; uma que aponta
para outro lugar e refeita; um ARQUIVO de verdade com o nome canonico nunca e
substituido (aviso). Ligacoes cujo alvo sumiu sao removidas.

    python3 normalizados.py --origem DIR --destino CATALOGS_DIR --especies "a b c"
    python3 normalizados.py ... --remover      # tira as ligacoes deste script
"""
from __future__ import annotations

import argparse
import os
import re
import sys
from pathlib import Path

# officinarum_k31_sc200_normalized.sig (aceita tambem _scaled200 e _normalizado)
R_ORIGEM = re.compile(
    r"^(?P<sp>.+?)_k(?P<k>\d+)_(?:sc|scaled)(?P<sc>\d+)_normali[sz](?:ed|ado)\.sig$")


def destino_de(pasta: Path, sp: str, k: int, sc: int) -> Path:
    return pasta / f"{sp}_normalizado_{k}_scaled{sc}.sig"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--origem", type=Path, required=True,
                    help="A pasta dos normalizados (CATALOGS_NORM_DIR).")
    ap.add_argument("--destino", type=Path, required=True,
                    help="CATALOGS_DIR, onde ficam as ligacoes.")
    ap.add_argument("--especies", required=True,
                    help="O SPECIES do config: so estas especies sao ligadas.")
    ap.add_argument("--remover", action="store_true",
                    help="Remove as ligacoes que apontam para --origem e sai.")
    ap.add_argument("--quieto", action="store_true",
                    help="So fala quando cria, refaz ou remove alguma coisa.")
    a = ap.parse_args()

    especies = [x for x in re.split(r"[\s,]+", a.especies) if x]
    origem = a.origem.resolve() if a.origem.exists() else a.origem
    if not a.destino.is_dir():
        print(f"ERROR [normalizados] CATALOGS_DIR nao existe: {a.destino}", file=sys.stderr)
        return 1

    # as ligacoes deste script: nome canonico e alvo dentro da origem
    nossas = []
    for p in a.destino.glob("*_normalizado_*_scaled*.sig"):
        if p.is_symlink():
            alvo = Path(os.readlink(p))
            if not alvo.is_absolute():
                alvo = (p.parent / alvo)
            if str(alvo).startswith(str(origem) + os.sep) or alvo.parent == origem:
                nossas.append(p)

    if a.remover:
        for p in nossas:
            p.unlink()
        print(f"INFO [normalizados] {len(nossas)} ligacao(oes) removida(s) de {a.destino}",
              file=sys.stderr)
        return 0

    if not a.origem.is_dir():
        print(f"ERROR [normalizados] a pasta dos normalizados nao existe: {a.origem}\n"
              "  Confira o CATALOGS_NORM_DIR no config.sh.", file=sys.stderr)
        return 1

    achados, ignorados, fora = {}, [], []
    for arq in sorted(a.origem.iterdir()):
        if not arq.is_file():
            continue
        m = R_ORIGEM.match(arq.name)
        if not m:
            if arq.suffix == ".sig":
                ignorados.append(arq.name)
            continue
        sp, k, sc = m["sp"], int(m["k"]), int(m["sc"])
        if sp not in especies:
            fora.append(arq.name)
            continue
        if (sp, k, sc) in achados:
            print(f"ERROR [normalizados] dois arquivos para {sp} k={k} scaled={sc}: "
                  f"{achados[(sp, k, sc)].name} e {arq.name}", file=sys.stderr)
            return 1
        achados[(sp, k, sc)] = arq

    criadas = refeitas = ok = 0
    conflitos = []
    for (sp, k, sc), arq in sorted(achados.items()):
        dst = destino_de(a.destino, sp, k, sc)
        alvo = arq.resolve()
        if dst.is_symlink():
            if Path(os.readlink(dst)) == alvo:
                ok += 1
                continue
            dst.unlink()
            refeitas += 1
        elif dst.exists():
            conflitos.append(dst.name)
            continue
        else:
            criadas += 1
        dst.symlink_to(alvo)

    # ligacao cujo alvo sumiu (catalogo apagado ou renomeado na origem)
    orfas = [p for p in nossas if not p.exists()]
    for p in orfas:
        p.unlink()

    fala = not a.quieto or criadas or refeitas or orfas or conflitos
    if fala:
        ks = sorted({k for _s, k, _c in achados})
        scs = sorted({sc for _s, _k, sc in achados})
        sps = [s for s in especies if any(x[0] == s for x in achados)]
        print(f"INFO [normalizados] {len(achados)} catalogo(s) em {a.origem}: "
              f"{', '.join(sps) or 'nenhuma especie'}; k={ks}; scaled={scs}",
              file=sys.stderr)
        print(f"INFO [normalizados] ligacoes em {a.destino}: {criadas} criada(s), "
              f"{refeitas} refeita(s), {ok} ja certa(s), {len(orfas)} orfa(s) removida(s)",
              file=sys.stderr)
    if conflitos:
        print(f"AVISO [normalizados] {len(conflitos)} nome(s) ja existem como arquivo de "
              f"verdade e nao foram tocados (ex.: {conflitos[0]})", file=sys.stderr)
    # com --quieto (o ./kamces), os avisos saem junto com a primeira ligacao ou
    # com o erro de nao achar nada - e quando eles explicam o que aconteceu
    if ignorados and (fala or not achados):
        print(f"AVISO [normalizados] {len(ignorados)} .sig fora do padrao "
              f"{{especie}}_k{{K}}_sc{{N}}_normalized.sig (ex.: {ignorados[0]})",
              file=sys.stderr)
    if fora and (fala or not achados):
        print(f"AVISO [normalizados] {len(fora)} de especie fora do SPECIES "
              f"(ex.: {fora[0]})", file=sys.stderr)
    if not achados:
        print(f"ERROR [normalizados] nenhum {{especie}}_k{{K}}_sc{{N}}_normalized.sig em "
              f"{a.origem}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
