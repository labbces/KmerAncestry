#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
filtrar_sig.py - corta os k-mers de baixa abundancia de um catalogo (.sig).

E o `sourmash sig filter -m MINIMO`, feito em fluxo pelo sigfluxo.py: fica so
o hash com abundancia >= MINIMO, e a memoria nao depende do tamanho do
catalogo. Abundancia e contagem exata do k-mer (o FracMinHash escolhe o hash
pelo VALOR, nao pela contagem), entao filtrar o esboco da exatamente o mesmo
que filtrar os k-mers antes de esbocar.

    python3 filtrar_sig.py --entrada officinarum_31_scaled100.sig \\
        --saida officinarum_filtrado_31_scaled100.sig --minimo 6 [--ksize 31]

    python3 filtrar_sig.py --confere-sourmash [--tmp DIR]

O --confere-sourmash e o pre-voo do filtrar.job: esboca uma assinatura de
teste com o proprio sourmash, filtra com o `sourmash sig filter` e com este
filtro, e exige que hashes, abundancias, nome e md5 saiam IDENTICOS. Se a
versao do sourmash instalada gravar o .sig de outro jeito, o job morre aqui -
antes de escrever um catalogo filtrado errado.
"""
from __future__ import annotations

import argparse
import random
import subprocess
import sys
import tempfile
from pathlib import Path

AQUI = Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI))

import sigfluxo                                  # noqa: E402


def log(etapa: str, msg: str) -> None:
    print(f"INFO [{etapa}] {msg}", flush=True)


def erro(etapa: str, msg: str) -> int:
    print(f"ERROR [{etapa}] {msg}", file=sys.stderr, flush=True)
    return 1


def confere_sourmash(pasta: Path) -> list:
    """Lista de problemas (vazia = este filtro e o sig filter concordam)."""
    import sourmash
    from sourmash import MinHash, SourmashSignature

    rng = random.Random(20261002)
    mh = MinHash(n=0, ksize=21, scaled=1, track_abundance=True)
    abund = {}
    while len(abund) < 4000:
        abund[rng.getrandbits(64) or 1] = rng.choice((1, 1, 1, 2, 2, 3, 4, 6, 9, 10, 25, 300))
    mh.set_abundances(abund)
    entrada = pasta / "teste_kamces.sig"
    with open(entrada, "wt") as fp:
        sourmash.save_signatures([SourmashSignature(mh, name="kamces_teste_filtro")], fp)

    ref = pasta / "ref_sourmash.sig"
    cmd = [sys.executable, "-m", "sourmash", "sig", "filter", "-m", "4",
           str(entrada), "-o", str(ref)]
    proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          universal_newlines=True)
    if proc.returncode != 0 or not ref.exists():
        return [f"o proprio `sourmash sig filter` falhou: {proc.stdout.strip()[-400:]}"]

    nosso = pasta / "nosso.sig"
    # blocos minusculos e de tamanho primo: as listas cruzam centenas de
    # fronteiras de leitura, que e onde um erro de fluxo apareceria
    sigfluxo.filtra(entrada, nosso, 4, bloco=257, lote=97)

    a = list(sourmash.load_file_as_signatures(str(ref)))
    b = list(sourmash.load_file_as_signatures(str(nosso)))
    if len(a) != 1 or len(b) != 1:
        return [f"numero de assinaturas: sig filter {len(a)}, este filtro {len(b)}"]
    a, b = a[0], b[0]
    problemas = []
    if dict(a.minhash.hashes) != dict(b.minhash.hashes):
        problemas.append("hashes ou abundancias diferentes")
    if a.md5sum() != b.md5sum():
        problemas.append(f"md5 diferente: {a.md5sum()} x {b.md5sum()}")
    m = sigfluxo.R_MD5.search(nosso.read_bytes())
    gravado = m.group(0).split(b":")[1].strip(b' "').decode() if m else ""
    if gravado != b.md5sum():
        problemas.append(f"md5 GRAVADO ({gravado}) nao e o que o sourmash calcula ({b.md5sum()})")
    if a.name != b.name:
        problemas.append(f"nome diferente: {a.name!r} x {b.name!r}")
    if (a.minhash.ksize, a.minhash.scaled) != (b.minhash.ksize, b.minhash.scaled):
        problemas.append("ksize ou scaled diferentes")
    if not problemas:
        log("pre-voo", f"sourmash {getattr(sourmash, 'VERSION', '?')}: este filtro e o "
                       f"`sig filter -m 4` concordam ({len(b.minhash.hashes)} de {len(abund)} "
                       "hashes, abundancias, nome e md5)")
    return problemas


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--entrada", type=Path, help="O catalogo (.sig, JSON do sourmash).")
    ap.add_argument("--saida", type=Path, help="O catalogo filtrado.")
    ap.add_argument("--minimo", type=int, help="Fica so abundancia >= MINIMO (o -m).")
    ap.add_argument("--maximo", type=int, default=None,
                    help="E <= MAXIMO (o -M). Padrao: sem teto.")
    ap.add_argument("--ksize", type=int, default=None,
                    help="Confere que o catalogo e deste k antes de filtrar.")
    ap.add_argument("--confere-sourmash", action="store_true",
                    help="Pre-voo: compara com o `sourmash sig filter` e sai.")
    ap.add_argument("--tmp", type=Path, default=None,
                    help="Pasta para o pre-voo (padrao: $TMPDIR).")
    a = ap.parse_args()

    if a.confere_sourmash:
        try:
            with tempfile.TemporaryDirectory(dir=a.tmp) as d:
                problemas = confere_sourmash(Path(d))
        except ImportError:
            return erro("pre-voo", "sourmash nao importa neste python - confira os modulos")
        if problemas:
            for p in problemas:
                erro("pre-voo", p)
            return erro("pre-voo", "este filtro NAO concorda com o sourmash sig filter; "
                                   "nada foi filtrado")
        return 0

    if a.entrada is None or a.saida is None or a.minimo is None:
        ap.error("--entrada, --saida e --minimo sao obrigatorios (ou --confere-sourmash)")
    if not a.entrada.is_file():
        return erro("filtro", f"nao existe: {a.entrada}")
    if a.entrada.resolve() == a.saida.resolve():
        return erro("filtro", "a saida nao pode ser a propria entrada")
    if a.minimo < 1:
        return erro("filtro", f"--minimo {a.minimo}: precisa ser >= 1")
    if a.ksize is not None:
        k = sigfluxo.ksize_de(a.entrada)
        if k != a.ksize:
            return erro("filtro", f"{a.entrada.name} tem ksize={k}, e o pedido era k={a.ksize}")
    faixa = f">= {a.minimo}" + (f" e <= {a.maximo}" if a.maximo is not None else "")
    log("filtro", f"{a.entrada.name}: fica abundancia {faixa}")
    try:
        est = sigfluxo.filtra(a.entrada, a.saida, a.minimo, a.maximo)
    except sigfluxo.ErroSig as exc:
        return erro("filtro", f"{a.entrada.name}: {exc}")
    pct = 100.0 * est["mantidos"] / est["total"] if est["total"] else 0.0
    log("filtro", f"{est['total']} hashes -> {est['mantidos']} ({pct:.1f}% ficam); "
                  f"md5 {est['md5']}")
    log("saida", str(a.saida))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
