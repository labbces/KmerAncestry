#!/usr/bin/env python3
"""
Varre a pasta de zips por acesso e conserta o que estiver faltando ou quebrado.

O manysketch pode falhar num acesso e deixar tres tipos de sujeira:
  - o zip nunca apareceu                        (AUSENTE)
  - o zip existe com 0 bytes                    (VAZIO)
  - sobrou o temporario .{...}.parcial.zip      (PARCIAL)

Os dois ultimos nao servem para nada e sao apagados aqui. Depois, a conserto
tem duas fases, e a ordem importa:

  1. GARANTIR O SCALED MAIS FINO. So ele exige ler os FASTQ, que e a parte
     cara. Esta fase lista os acessos que ainda precisam disso.
  2. DERIVAR OS DEMAIS. Um sketch scaled=N guarda os hashes < MAX/N, entao o
     pedaco do scaled=50 abaixo de MAX/200 E o scaled=200. `sourmash sig
     downsample` produz os grossos a partir do fino, sem rede nenhuma.

    python3 reparar_zips.py --varrer  ...   # relatorio + limpeza + pendentes
    python3 reparar_zips.py --derivar ...   # gera os scaled grossos
"""
from __future__ import annotations

import argparse
import os
import re
import subprocess
import sys
import zipfile
from pathlib import Path

AQUI = Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI))


class PipelineError(RuntimeError):
    pass


def log(etapa, msg):
    print(f"INFO [{etapa}] {msg}", file=sys.stderr, flush=True)


def lista_int(valores, rotulo):
    saida, vistos = [], set()
    for bruto in valores:
        for pedaco in re.split(r"[,\s]+", bruto):
            pedaco = pedaco.strip()
            if not pedaco:
                continue
            try:
                n = int(pedaco)
            except ValueError as exc:
                raise PipelineError(f"{rotulo} nao inteiro: {pedaco}") from exc
            if n not in vistos:
                saida.append(n); vistos.add(n)
    if not saida:
        raise PipelineError(f"{rotulo} vazio")
    return saida


def lista_especies(valores):
    saida, vistos = [], set()
    for bruto in valores:
        for pedaco in re.split(r"[,\s]+", bruto):
            nome = pedaco.strip().lower()
            if nome and nome not in vistos:
                saida.append(nome); vistos.add(nome)
    return saida


def zip_de(zips: Path, sp: str, ac: str, k: int, sc: int) -> Path:
    return zips / f"{sp}_{ac}_k{k}_scaled{sc}.zip"


def serve(caminho: Path) -> bool:
    """O zip existe E abre? Um manysketch interrompido deixa arquivo truncado:
    ele tem tamanho, passa num teste de `-s`, e so estoura la na frente, no
    `sig merge`. O is_zipfile le o indice no fim do arquivo - custa quase nada
    e pega justamente esse caso."""
    try:
        return caminho.stat().st_size > 0 and zipfile.is_zipfile(caminho)
    except OSError:
        return False


def limpa_sujeira(zips: Path) -> tuple[int, int]:
    """Apaga zips de 0 bytes e temporarios .parcial.zip. Devolve (vazios, parciais)."""
    vazios = parciais = 0
    # Os temporarios primeiro: o Path.glob("*.zip") tambem enxerga nomes que
    # comecam com ponto, e sem esta ordem um ".{...}.parcial.zip" de 0 byte
    # seria contado como "vazio", que e outra coisa.
    for caminho in sorted(zips.glob(".*.parcial.zip")):
        log("limpa", f"temporario de corrida morta, apagando: {caminho.name}")
        caminho.unlink(); parciais += 1
    for caminho in sorted(zips.glob("*.zip")):
        if caminho.name.startswith("."):
            continue
        if not serve(caminho):
            tam = caminho.stat().st_size
            motivo = "vazio" if tam == 0 else f"truncado ({tam} bytes, nao abre)"
            log("limpa", f"{motivo}, apagando: {caminho.name}")
            caminho.unlink(); vazios += 1
    return vazios, parciais


def main() -> int:
    p = argparse.ArgumentParser(description="Varre e conserta os zips por acesso.")
    p.add_argument("--zips-dir", type=Path, required=True)
    p.add_argument("--species", nargs="+", required=True)
    p.add_argument("--ks", nargs="+", required=True)
    p.add_argument("--scaled", nargs="+", required=True)
    p.add_argument("--varrer", action="store_true")
    p.add_argument("--derivar", action="store_true")
    p.add_argument("--pendentes", type=Path, default=None,
                   help="--varrer grava aqui as linhas especie<TAB>acesso que "
                        "ainda precisam do scaled mais fino.")
    p.add_argument("--sem-limpeza", action="store_true",
                   help="Nao apaga vazios nem temporarios.")
    a = p.parse_args()

    try:
        from catalogs import samples_for_species
        especies = lista_especies(a.species)
        ks = lista_int(a.ks, "--ks")
        scaleds = sorted(lista_int(a.scaled, "--scaled"))
        fino = scaleds[0]
        grossos = scaleds[1:]
        zips = a.zips_dir
        if not zips.is_dir():
            raise PipelineError(f"pasta de zips nao existe: {zips}")

        if not a.sem_limpeza:
            vazios, parciais = limpa_sujeira(zips)
            log("limpa", f"{vazios} vazio(s) e {parciais} temporario(s) removidos")

        acessos = {sp: samples_for_species(sp, "skip") for sp in especies}

        # ---------------------------------------------------------- varredura
        falta_fino, falta_grosso, ok = [], [], 0
        for sp in especies:
            for ac in acessos[sp]:
                for k in ks:
                    if serve(zip_de(zips, sp, ac, k, fino)):
                        ok += 1
                    else:
                        falta_fino.append((sp, ac, k))
                    for sc in grossos:
                        if serve(zip_de(zips, sp, ac, k, sc)):
                            ok += 1
                        else:
                            falta_grosso.append((sp, ac, k, sc))

        total = sum(len(v) for v in acessos.values()) * len(ks) * len(scaleds)
        log("varredura", f"{total} zip(s) esperados; {ok} em ordem")
        log("varredura", f"faltam {len(falta_fino)} no scaled={fino} (exige ler FASTQ)")
        log("varredura", f"faltam {len(falta_grosso)} nos scaled {grossos} (derivaveis)")

        acessos_pendentes = sorted({(sp, ac) for sp, ac, _ in falta_fino})
        if acessos_pendentes:
            log("varredura",
                f"{len(acessos_pendentes)} acesso(s) precisam voltar para o manysketch:")
            for sp, ac in acessos_pendentes[:20]:
                ks_faltando = sorted(k for s, x, k in falta_fino if s == sp and x == ac)
                print(f"  {sp:<13}{ac}  k={ks_faltando}", file=sys.stderr)
            if len(acessos_pendentes) > 20:
                print(f"  ... e mais {len(acessos_pendentes) - 20}", file=sys.stderr)

        if a.pendentes is not None:
            a.pendentes.parent.mkdir(parents=True, exist_ok=True)
            with a.pendentes.open("w", encoding="utf-8") as fh:
                for sp, ac in acessos_pendentes:
                    fh.write(f"{sp}\t{ac}\n")
            log("varredura", f"lista em {a.pendentes}")

        if a.varrer and not a.derivar:
            return 0

        # ---------------------------------------------------------- derivacao
        if not a.derivar:
            return 0
        if not grossos:
            log("derivar", "so ha um scaled na lista; nada a derivar")
            return 0

        feitos = falhas = sem_base = 0
        for sp, ac, k, sc in falta_grosso:
            base = zip_de(zips, sp, ac, k, fino)
            if not serve(base):
                sem_base += 1
                continue
            alvo = zip_de(zips, sp, ac, k, sc)
            temp = zips / f".{alvo.stem}.{os.getpid()}.parcial.zip"
            if temp.exists():
                temp.unlink()
            cmd = ["sourmash", "sig", "downsample", "--scaled", str(sc),
                   "-k", str(k), str(base), "-o", str(temp)]
            r = subprocess.run(cmd, capture_output=True, text=True)
            if r.returncode != 0 or not serve(temp):
                falhas += 1
                log("erro", f"{alvo.name}: {r.stderr.strip()[-200:]}")
                temp.unlink(missing_ok=True)
                continue
            os.replace(temp, alvo)
            feitos += 1
            if feitos % 50 == 0:
                log("derivar", f"{feitos} gravado(s)...")
        log("derivar", f"{feitos} zip(s) derivado(s) do scaled={fino}, "
                       f"{sem_base} sem base, {falhas} com erro")
        return 1 if falhas else 0
    except PipelineError as exc:
        print(f"ERROR [reparar-zips] {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
