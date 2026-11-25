#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
exclusivos.py - o catalogo EXCLUSIVO de uma especie: os hashes dela que nao
aparecem em nenhuma das outras.

E a cadeia de `sourmash sig subtract`

    officinarum - robustum   = A        (temporario)
    A           - spontaneum = B        (temporario)
    B           - barberi    = officinarum exclusivo

feita EM FLUXO e numa passada so. O sourmash grava a lista "mins" em ordem
crescente, entao subtrair e um merge de listas ordenadas: a memoria fica
constante, de qualquer tamanho de catalogo. A ordem dos subtraendos nao muda o
resultado, e o log diz quanto cada passo tirou - o tamanho de A, de B e do
final, como se os temporarios existissem.

POR QUE NAO O `sig subtract` DIRETO. Ele carrega o catalogo inteiro pela API
do sourmash, ~64 bytes por hash: 18 GB por tarefa em scaled 200 e mais de
70 GB em scaled 50.

As abundancias que ficam sao as do minuendo (o `sig subtract --flatten
-A minuendo`), e o md5 e recalculado do jeito do sourmash.

    python3 exclusivos.py --entrada officinarum_uniformizado_filtrado_31_scaled200.sig \\
        --subtrai robustum_uniformizado_filtrado_31_scaled200.sig \\
                  spontaneum_filtrado_31_scaled200.sig \\
                  barberi_uniformizado_filtrado_31_scaled200.sig \\
        --saida officinarum_uniformizado_filtrado_exclusivos_31_scaled200.sig \\
        --nome officinarum_uniformizado_filtrado_exclusivos [--resumo passos.tsv]

    python3 exclusivos.py --confere-sourmash [--tmp DIR]
    python3 exclusivos.py --mostra-resumo PASTA [--tabela exclusivos_por_tipo.tsv
                                                 --raizes "officinarum robustum ..."]

O --tabela junta os resumos (um TSV por exclusivo) numa tabela so, por especie
e TIPO de catalogo (completo, uniformizado, metade, quarto, normalizado):
    especie tipo k scaled hashes_filtrado kmers_filtrado hashes_exclusivos
    kmers_exclusivos pct_exclusivos catalogo
hashes = o que o esboco tem; kmers = hashes x scaled, a estimativa dos k-mers
distintos (o FracMinHash guarda 1 em cada scaled, sem olhar a abundancia).

O --confere-sourmash e o pre-voo do exclusivos.job: monta assinaturas de teste
com o proprio sourmash, roda a cadeia de `sourmash sig subtract` com os
temporarios A e B, roda esta subtracao, e exige hashes, abundancias, md5 e o
tamanho de cada passo IDENTICOS. Se o sourmash instalado discordar, o job
morre ali - antes de escrever um exclusivo errado.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import os
import random
import re
import subprocess
import sys
import tempfile
from itertools import chain, compress, islice
from pathlib import Path

AQUI = Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI))

import sigfluxo                                  # noqa: E402
from sigfluxo import ErroSig                     # noqa: E402

LOTE = 1 << 16                  # hashes do minuendo por lote
R_SEED = re.compile(rb'"seed"\s*:\s*(\d+)')
R_MAXH = re.compile(rb'"max_hash"\s*:\s*(\d+)')
R_NUM = re.compile(rb'"num"\s*:\s*(\d+)')
R_MOL = re.compile(rb'"molecule"\s*:\s*"([^"\\]*)"')
R_NOME = re.compile(rb'"name"\s*:\s*"(?:[^"\\]|\\.)*"')
R_ROTULO = re.compile(r"_(\d+)_scaled(\d+)$")
CAMPOS_RESUMO = ["catalogo", "k", "scaled", "passo", "subtrai", "tirou", "restam",
                 "pct_restam"]


def log(etapa: str, msg: str) -> None:
    print(f"INFO [{etapa}] {msg}", flush=True)


def erro(etapa: str, msg: str) -> int:
    print(f"ERROR [{etapa}] {msg}", file=sys.stderr, flush=True)
    return 1


def rotulo_de(caminho) -> str:
    """officinarum_uniformizado_filtrado_31_scaled200.sig -> o nome sem _{k}_scaled{N}."""
    stem = Path(caminho).name
    if stem.endswith(".sig"):
        stem = stem[:-4]
    return R_ROTULO.sub("", stem)


# --------------------------------------------------------------- o arquivo --
class Sig:
    """Onde estao as listas de um .sig e o que esta escrito fora delas."""

    def __init__(self, caminho, bloco: int | None = None):
        self.caminho = Path(caminho)
        self.achados, self.tam = sigfluxo.localiza(self.caminho, bloco or sigfluxo.BLOCO_BUSCA)
        # os trechos FORA das listas, em ordem: (ini, fim)
        listas = sorted(self.achados.items(), key=lambda kv: kv[1][0])
        self.ordem = []          # ("texto", ini, fim) | ("mins"|"abundances", ini, fim)
        pos = 0
        for nome, (ini, fim) in listas:
            self.ordem.append(("texto", pos, ini))
            self.ordem.append((nome, ini, fim))
            pos = fim
        self.ordem.append(("texto", pos, self.tam))
        texto = b"".join(self._trecho(a, b) for t, a, b in self.ordem if t == "texto")
        self.ksize = self._um(sigfluxo.R_KSIZE, texto, "ksize")
        self.seed = self._um(R_SEED, texto, "seed")
        self.max_hash = self._um(R_MAXH, texto, "max_hash")
        self.num = self._um(R_NUM, texto, "num")
        mol = R_MOL.findall(texto)
        self.molecule = mol[0].decode().lower() if len(mol) == 1 else None
        self.com_abund = "abundances" in self.achados

    def _trecho(self, a: int, b: int) -> bytes:
        if b - a > sigfluxo.TEXTO_MAX:
            raise ErroSig(f"{self.caminho.name}: trecho fora das listas grande demais "
                          "(formato inesperado)")
        with open(self.caminho, "rb") as fh:
            fh.seek(a)
            return fh.read(b - a)

    def _um(self, regex, texto: bytes, campo: str) -> int:
        achou = regex.findall(texto)
        if len(achou) != 1:
            raise ErroSig(f"{self.caminho.name}: campo {campo} ausente ou repetido")
        return int(achou[0])

    def compativel(self, outro: "Sig") -> str | None:
        """None se da para subtrair `outro` deste; senao, o motivo."""
        for campo in ("ksize", "seed", "max_hash", "num", "molecule"):
            a, b = getattr(self, campo), getattr(outro, campo)
            if a != b:
                return f"{campo} {a} x {b}"
        return None


# --------------------------------------------------------- listas em ordem --
def _em_ordem(arr, ultimo, quem: str):
    """Confere que o lote e estritamente crescente e continua o anterior."""
    if arr.size:
        if (ultimo is not None and arr[0] <= ultimo) or \
                (arr.size > 1 and not bool((arr[1:] > arr[:-1]).all())):
            raise ErroSig(f"{quem}: a lista 'mins' nao esta em ordem crescente "
                          "(ou tem hash repetido) - nao parece um .sig do sourmash")
        return arr[-1]
    return ultimo


class Cursor:
    """Um subtraendo lido em ordem: responde quais hashes de um lote ele tem.

    Os lotes do minuendo chegam em ordem crescente; o cursor guarda so o pedaco
    do subtraendo que passa do ultimo hash perguntado."""

    def __init__(self, sig: Sig, bloco: int):
        import numpy as np
        self.np = np
        self.nome = sig.caminho.name
        self.fh = open(sig.caminho, "rb")
        ini, fim = sig.achados["mins"]
        self.it = sigfluxo.blocos(self.fh, ini, fim, bloco)
        self.buf = np.empty(0, dtype=np.uint64)
        self.ultimo = None
        self.acabou = False

    def fecha(self):
        self.fh.close()

    def _proximo(self):
        np = self.np
        for partes in self.it:
            arr = np.fromiter(map(int, partes), dtype=np.uint64, count=len(partes))
            self.ultimo = _em_ordem(arr, self.ultimo, self.nome)
            if arr.size:
                return arr
        self.acabou = True
        return None

    def contem(self, a):
        np = self.np
        if a.size == 0:
            return np.zeros(0, dtype=bool)
        alvo = a[-1]
        pedacos = [self.buf] if self.buf.size else []
        ult = self.buf[-1] if self.buf.size else None
        while not self.acabou and (ult is None or ult < alvo):
            novo = self._proximo()
            if novo is None:
                break
            pedacos.append(novo)
            ult = novo[-1]
        if not pedacos:
            self.buf = np.empty(0, dtype=np.uint64)
            return np.zeros(a.size, dtype=bool)
        w = pedacos[0] if len(pedacos) == 1 else np.concatenate(pedacos)
        idx = np.searchsorted(w, a)
        tem = (idx < w.size) & (w[np.minimum(idx, w.size - 1)] == a)
        # o resto do minuendo e maior que `alvo`: so isso precisa ficar
        self.buf = w[np.searchsorted(w, alvo, side="right"):]
        return tem


# ------------------------------------------------------------- a subtracao --
def _escapa_json(s: str) -> bytes:
    return s.replace("\\", "\\\\").replace('"', '\\"').encode("utf-8")


def subtrai(entrada, subtraendos, saida, nome: str | None = None,
            bloco: int | None = None, lote: int = LOTE) -> dict:
    """Grava em `saida` os hashes de `entrada` que nao estao em NENHUM dos
    `subtraendos`, com as abundancias da entrada.

    Devolve {"total", "tirou": [por subtraendo, na ordem], "final", "md5",
    "ksize"}. "tirou"[i] conta so o que o passo i tirou do que sobrou dos
    anteriores - a cadeia com temporarios, sem os temporarios.

    Escreve em temporarios ao lado (.{nome}.*.parcial) e troca no fim: um job
    que morre no meio nunca deixa um .sig pela metade com o nome final."""
    import numpy as np

    entrada, saida = Path(entrada), Path(saida)
    if not subtraendos:
        raise ErroSig("nenhum subtraendo")
    bloco = bloco or sigfluxo.BLOCO
    alvo = Sig(entrada)
    if alvo.num != 0:
        raise ErroSig(f"{entrada.name}: num={alvo.num}; so assinaturas scaled (num=0)")
    subs = [Sig(s) for s in subtraendos]
    for s in subs:
        if s.caminho.resolve() == entrada.resolve():
            raise ErroSig(f"{s.caminho.name} e o proprio minuendo")
        motivo = alvo.compativel(s)
        if motivo:
            raise ErroSig(f"{s.caminho.name} nao e compativel com {entrada.name}: {motivo}")

    pasta = saida.parent
    tmp_h = pasta / f".{saida.name}.mins.parcial"
    tmp_a = pasta / f".{saida.name}.abund.parcial"
    tmp_s = pasta / f".{saida.name}.parcial"
    md5 = hashlib.md5(str(alvo.ksize).encode())
    tirou = [0] * len(subs)
    n_total = n_final = n_abund = 0
    cursores = []
    try:
        cursores = [Cursor(s, bloco) for s in subs]
        mi, mf = alvo.achados["mins"]
        with open(entrada, "rb") as fa, open(entrada, "rb") as fb, \
                open(tmp_h, "wb") as oh, open(tmp_a, "wb") as oa:
            hashes = chain.from_iterable(sigfluxo.blocos(fa, mi, mf, bloco))
            abunds = None
            if alvo.com_abund:
                ai, af = alvo.achados["abundances"]
                abunds = chain.from_iterable(sigfluxo.blocos(fb, ai, af, bloco))
            ultimo = None
            sep_h = sep_a = b""
            while True:
                hs = list(islice(hashes, lote))
                if not hs:
                    break
                ab = list(islice(abunds, lote)) if abunds is not None else None
                if ab is not None and len(ab) != len(hs):
                    raise ErroSig(f"{entrada.name}: 'mins' e 'abundances' tem tamanhos diferentes")
                arr = np.fromiter(map(int, hs), dtype=np.uint64, count=len(hs))
                ultimo = _em_ordem(arr, ultimo, entrada.name)
                fora = np.zeros(arr.size, dtype=bool)
                for i, cur in enumerate(cursores):
                    tem = cur.contem(arr)
                    tirou[i] += int((tem & ~fora).sum())
                    fora |= tem
                manter = (~fora).tolist()
                n_total += len(hs)
                ficam = list(compress(hs, manter))
                if ficam:
                    n_final += len(ficam)
                    md5.update(b"".join(ficam))
                    oh.write(sep_h + b",".join(ficam))
                    sep_h = b","
                    if ab is not None:
                        fab = list(compress(ab, manter))
                        n_abund += len(fab)
                        oa.write(sep_a + b",".join(fab))
                        sep_a = b","
            if abunds is not None and next(abunds, None) is not None:
                raise ErroSig(f"{entrada.name}: 'mins' e 'abundances' tem tamanhos diferentes")
        if alvo.com_abund and n_abund != n_final:
            raise ErroSig(f"subtracao inconsistente: {n_final} hashes e {n_abund} abundancias")

        # MONTAGEM: o texto do minuendo, com as listas trocadas, o md5 novo e
        # (se pedido) o nome novo. A ordem dos campos e a do proprio arquivo.
        md5_hex = md5.hexdigest()
        novo_md5 = b'"md5sum":"' + md5_hex.encode() + b'"'
        novo_nome = b'"name":"' + _escapa_json(nome) + b'"' if nome else None
        n_md5 = n_nome = 0
        with open(tmp_s, "wb") as out, open(entrada, "rb") as fe:
            for tipo, a, b in alvo.ordem:
                if tipo == "texto":
                    fe.seek(a)
                    txt = fe.read(b - a)
                    if sigfluxo.R_MD5.search(txt):
                        txt = sigfluxo.R_MD5.sub(lambda _m: novo_md5, txt, count=1)
                        n_md5 += 1
                    if novo_nome is not None and R_NOME.search(txt):
                        txt = R_NOME.sub(lambda _m: novo_nome, txt, count=1)
                        n_nome += 1
                    out.write(txt)
                else:
                    with open(tmp_h if tipo == "mins" else tmp_a, "rb") as fp:
                        while True:
                            pedaco = fp.read(sigfluxo.BLOCO_BUSCA)
                            if not pedaco:
                                break
                            out.write(pedaco)
            out.flush()
            os.fsync(out.fileno())
        if n_md5 != 1:
            raise ErroSig(f"{entrada.name}: campo md5sum ausente ou repetido")
        if novo_nome is not None and n_nome > 1:
            raise ErroSig(f"{entrada.name}: campo name repetido")
        os.replace(tmp_s, saida)
    except BaseException:
        try:
            tmp_s.unlink()
        except OSError:
            pass
        raise
    finally:
        for c in cursores:
            c.fecha()
        for t in (tmp_h, tmp_a):
            try:
                t.unlink()
            except OSError:
                pass
    return {"total": n_total, "tirou": tirou, "final": n_final, "md5": md5_hex,
            "ksize": alvo.ksize, "scaled_max_hash": alvo.max_hash}


# ------------------------------------------------------------------ resumo --
def grava_resumo(caminho, catalogo, k, scaled, total, rotulos, tirou) -> None:
    caminho = Path(caminho)
    caminho.parent.mkdir(parents=True, exist_ok=True)
    tmp = caminho.with_name("." + caminho.name + ".parcial")
    restam = total
    with open(tmp, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(CAMPOS_RESUMO)
        w.writerow([catalogo, k, scaled, 0, "", 0, total, "100.00"])
        for i, (rot, t) in enumerate(zip(rotulos, tirou), start=1):
            restam -= t
            pct = 100.0 * restam / total if total else 0.0
            w.writerow([catalogo, k, scaled, i, rot, t, restam, f"{pct:.2f}"])
    os.replace(tmp, caminho)


# A tabela por especie e tipo: o tipo sai do nome do exclusivo, como no hist
NIVEL_DO_TIPO = {"normal": "completo", "uniformizado": "uniformizado", "metade": "metade",
                 "quarto": "quarto", "normalizado": "normalizado"}
ORDEM_TIPO = ("completo", "uniformizado", "metade", "quarto", "normalizado")
CAMPOS_TABELA = ["especie", "tipo", "k", "scaled", "hashes_filtrado", "kmers_filtrado",
                 "hashes_exclusivos", "kmers_exclusivos", "pct_exclusivos", "catalogo"]


def especie_e_tipo(catalogo: str, raizes) -> tuple[str, str]:
    """'officinarum_normalizado_filtrado_exclusivos' -> ('officinarum',
    'normalizado'); 'barberi_filtrado_exclusivos' -> ('barberi', 'completo')."""
    import hist_kmers                            # o mesmo classificador do hist
    base = catalogo
    for fim in ("_filtrado_exclusivos", "_exclusivos"):
        if base.endswith(fim):
            base = base[: -len(fim)]
            break
    info = hist_kmers.classifica(base, list(raizes)) if raizes else None
    if info is None:
        sp, _, resto = base.partition("_")
        tipo = hist_kmers.SUFIXO_TIPO.get("_" + resto if resto else "", "?")
        return sp, NIVEL_DO_TIPO.get(tipo, resto or "completo")
    return info[0], NIVEL_DO_TIPO.get(info[1], info[1])


def le_resumos(pasta):
    """{(catalogo, k, scaled): [passos]} dos TSVs de resumo (um por exclusivo)."""
    pasta = Path(pasta)
    por = {}
    for arq in (sorted(pasta.glob("*.tsv")) if pasta.is_dir() else []):
        with open(arq, newline="") as fh:
            leitor = csv.DictReader(fh, delimiter="\t")
            if not set(CAMPOS_RESUMO) <= set(leitor.fieldnames or ()):
                continue                         # nao e um resumo de exclusivo
            for r in leitor:
                por.setdefault((r["catalogo"], int(r["k"]), int(r["scaled"])), []).append(r)
    return por


def linhas_da_tabela(por, raizes):
    linhas = []
    for (cat, k, sc), rs in por.items():
        rs = sorted(rs, key=lambda r: int(r["passo"]))
        total, final = int(rs[0]["restam"]), int(rs[-1]["restam"])
        sp, tipo = especie_e_tipo(cat, raizes)
        linhas.append({"especie": sp, "tipo": tipo, "k": k, "scaled": sc,
                       "hashes_filtrado": total, "kmers_filtrado": total * sc,
                       "hashes_exclusivos": final, "kmers_exclusivos": final * sc,
                       "pct_exclusivos": f"{100.0 * final / total:.2f}" if total else "0.00",
                       "catalogo": cat, "_passos": rs})
    ordem_sp = {s: i for i, s in enumerate(raizes or ())}
    linhas.sort(key=lambda r: (ordem_sp.get(r["especie"], 99), r["especie"],
                               ORDEM_TIPO.index(r["tipo"]) if r["tipo"] in ORDEM_TIPO else 9,
                               r["k"], r["scaled"]))
    return linhas


def grava_tabela(caminho, linhas) -> None:
    caminho = Path(caminho)
    caminho.parent.mkdir(parents=True, exist_ok=True)
    tmp = caminho.with_name("." + caminho.name + ".parcial")
    with open(tmp, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=CAMPOS_TABELA, delimiter="\t",
                           lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(linhas)
    os.replace(tmp, caminho)


def br(n) -> str:
    return f"{n:,}".replace(",", ".")


def mostra_resumo(pasta, tabela=None, raizes=(), quieto=False) -> int:
    """A tabela de todos os exclusivos ja feitos, por especie e tipo, e o que
    sobra depois de cada subtracao. Com tabela, grava tambem o TSV."""
    por = le_resumos(pasta)
    linhas = linhas_da_tabela(por, raizes)
    if tabela is not None:
        grava_tabela(tabela, linhas)
    if quieto:
        return 0
    if not linhas:
        print(f"nenhum exclusivo pronto em {pasta}")
        return 0
    print(f"{'especie':<12} {'tipo':<12} {'k':>3} {'scaled':>6} {'k-mers filtrado':>16} "
          f"{'k-mers exclusivos':>18} {'%':>7}   passos (hashes que sobram depois de cada um)")
    for r in linhas:
        passos = "  ".join(f"-{rotulo_curto(p['subtrai'])} {br(int(p['restam']))}"
                           for p in r["_passos"][1:])
        print(f"{r['especie']:<12} {r['tipo']:<12} {r['k']:>3} {r['scaled']:>6} "
              f"{br(r['kmers_filtrado']):>16} {br(r['kmers_exclusivos']):>18} "
              f"{r['pct_exclusivos']:>6}%   {passos}")
    print(f"\n{len(linhas)} exclusivo(s); k-mers = hashes do esboco x scaled. "
          f"Um TSV por exclusivo em {pasta}")
    if tabela is not None:
        print(f"tabela por especie e tipo: {tabela}")
    return 0


def rotulo_curto(r: str) -> str:
    """robustum_uniformizado_filtrado -> robustum."""
    return r.split("_", 1)[0] if r else r


# ----------------------------------------------------------------- pre-voo --
def _roda(cmd) -> tuple[int, str]:
    proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          universal_newlines=True)
    return proc.returncode, proc.stdout


def confere_sourmash(pasta: Path) -> list:
    """Lista de problemas (vazia = esta subtracao e o sig subtract concordam)."""
    import sourmash
    from sourmash import MinHash, SourmashSignature

    rng = random.Random(20261007)
    universo = []
    vistos = set()
    while len(universo) < 9000:
        h = rng.getrandbits(64) or 1
        if h not in vistos:
            vistos.add(h)
            universo.append(h)

    def assina(nome, hashes):
        mh = MinHash(n=0, ksize=21, scaled=1, track_abundance=True)
        mh.set_abundances({h: rng.choice((1, 2, 2, 3, 5, 8, 13, 40, 300)) for h in hashes})
        caminho = pasta / f"{nome}.sig"
        with open(caminho, "wt") as fp:
            sourmash.save_signatures([SourmashSignature(mh, name=nome)], fp)
        return caminho, dict(mh.hashes)

    minuendo, abund_m = assina("minuendo", universo[:5000])
    subs = [assina(f"sub{i}", rng.sample(universo, 2600))[0] for i in range(1, 4)]

    rc, saida = _roda([sys.executable, "-m", "sourmash", "sig", "subtract", "--help"])
    com_A = rc == 0 and "--abundances-from" in saida

    # A CADEIA, como no pedido: minuendo - sub1 = A; A - sub2 = B; B - sub3 = final
    passos, atual = [], minuendo
    for i, s in enumerate(subs, start=1):
        prox = pasta / f"passo{i}.sig"
        cmd = [sys.executable, "-m", "sourmash", "sig", "subtract", "--flatten"]
        if i == len(subs) and com_A:
            cmd += ["-A", str(minuendo)]
        cmd += ["-o", str(prox), str(atual), str(s)]
        rc, saida = _roda(cmd)
        if rc != 0 or not prox.exists():
            return [f"o proprio `sourmash sig subtract` falhou no passo {i}: "
                    f"{saida.strip()[-400:]}"]
        passos.append(prox)
        atual = prox

    nosso = pasta / "nosso.sig"
    nome = "kamces_teste_exclusivo"
    # blocos minusculos e de tamanho primo: as listas cruzam centenas de
    # fronteiras de leitura, que e onde um erro de fluxo apareceria
    est = subtrai(minuendo, subs, nosso, nome=nome, bloco=257, lote=97)

    def carrega(p):
        sigs = list(sourmash.load_file_as_signatures(str(p)))
        if len(sigs) != 1:
            raise ErroSig(f"{p.name}: {len(sigs)} assinaturas")
        return sigs[0]

    problemas = []
    tamanhos = [len(carrega(p).minhash) for p in passos]
    ref, b = carrega(passos[-1]), carrega(nosso)
    if set(ref.minhash.hashes) != set(b.minhash.hashes):
        problemas.append("hashes diferentes do sig subtract")
    esperado = {h: abund_m[h] for h in ref.minhash.hashes}
    if com_A and dict(ref.minhash.hashes) != esperado:
        problemas.append("o proprio sig subtract -A nao devolveu as abundancias do minuendo")
    if dict(b.minhash.hashes) != esperado:
        problemas.append("abundancias diferentes das do minuendo")
    if ref.md5sum() != b.md5sum():
        problemas.append(f"md5 diferente: {ref.md5sum()} x {b.md5sum()}")
    m = sigfluxo.R_MD5.search(nosso.read_bytes())
    gravado = m.group(0).split(b":")[1].strip(b' "').decode() if m else ""
    if gravado != b.md5sum():
        problemas.append(f"md5 GRAVADO ({gravado}) nao e o que o sourmash calcula ({b.md5sum()})")
    restam, ac = [], est["total"]
    for t in est["tirou"]:
        ac -= t
        restam.append(ac)
    if restam != tamanhos:
        problemas.append(f"tamanho depois de cada passo: sig subtract {tamanhos}, este {restam}")
    if b.name != nome:
        problemas.append(f"nome gravado {b.name!r}, pedido {nome!r}")
    if (ref.minhash.ksize, ref.minhash.scaled) != (b.minhash.ksize, b.minhash.scaled):
        problemas.append("ksize ou scaled diferentes")
    if not problemas:
        sem_a = "" if com_A else "; sem -A nesta versao, abundancias conferidas contra o minuendo"
        log("pre-voo", f"sourmash {getattr(sourmash, 'VERSION', '?')}: a cadeia de "
                       f"`sig subtract` e esta subtracao concordam ({est['total']} -> "
                       f"{' -> '.join(map(str, tamanhos))} hashes; abundancias e md5{sem_a})")
    return problemas


# -------------------------------------------------------------------- main --
def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--entrada", type=Path, help="O catalogo da especie (.sig).")
    ap.add_argument("--subtrai", type=Path, nargs="+",
                    help="Os catalogos das outras especies, na ordem da cadeia.")
    ap.add_argument("--saida", type=Path, help="O catalogo exclusivo.")
    ap.add_argument("--nome", default=None, help="Nome gravado na assinatura.")
    ap.add_argument("--ksize", type=int, default=None,
                    help="Confere que os catalogos sao deste k antes de subtrair.")
    ap.add_argument("--resumo", type=Path, default=None,
                    help="TSV com o tamanho depois de cada passo.")
    ap.add_argument("--confere-sourmash", action="store_true",
                    help="Pre-voo: compara com a cadeia de `sourmash sig subtract` e sai.")
    ap.add_argument("--tmp", type=Path, default=None,
                    help="Pasta para o pre-voo (padrao: $TMPDIR).")
    ap.add_argument("--mostra-resumo", type=Path, default=None, metavar="PASTA",
                    help="Imprime a tabela de tamanhos dos exclusivos ja feitos e sai.")
    ap.add_argument("--tabela", type=Path, default=None,
                    help="Com --mostra-resumo: grava a tabela por especie e tipo neste TSV.")
    ap.add_argument("--raizes", nargs="*", default=[],
                    help="O SPECIES do config: de que especie e cada exclusivo.")
    ap.add_argument("--quieto", action="store_true",
                    help="Com --mostra-resumo e --tabela: so grava, sem imprimir.")
    a = ap.parse_args()

    if a.mostra_resumo is not None:
        raizes = [x for v in a.raizes for x in re.split(r"[,+\s]+", v) if x]
        try:
            return mostra_resumo(a.mostra_resumo, a.tabela, raizes, a.quieto)
        except BrokenPipeError:          # ./kamces exclusivos --resumo | head
            os.dup2(os.open(os.devnull, os.O_WRONLY), sys.stdout.fileno())
            return 0

    if a.confere_sourmash:
        try:
            with tempfile.TemporaryDirectory(dir=a.tmp) as d:
                problemas = confere_sourmash(Path(d))
        except ImportError:
            return erro("pre-voo", "sourmash nao importa neste python - confira os modulos")
        except ErroSig as exc:
            return erro("pre-voo", str(exc))
        if problemas:
            for p in problemas:
                erro("pre-voo", p)
            return erro("pre-voo", "esta subtracao NAO concorda com o sourmash sig subtract; "
                                   "nada foi gravado")
        return 0

    if a.entrada is None or a.saida is None or not a.subtrai:
        ap.error("--entrada, --subtrai e --saida sao obrigatorios (ou --confere-sourmash)")
    for p in [a.entrada] + list(a.subtrai):
        if not p.is_file():
            return erro("exclusivos", f"nao existe: {p}")
    if a.saida.resolve() in {p.resolve() for p in [a.entrada] + list(a.subtrai)}:
        return erro("exclusivos", "a saida nao pode ser um dos catalogos de entrada")
    if a.ksize is not None:
        for p in [a.entrada] + list(a.subtrai):
            k = sigfluxo.ksize_de(p)
            if k != a.ksize:
                return erro("exclusivos", f"{p.name} tem ksize={k}, e o pedido era k={a.ksize}")

    rot = rotulo_de(a.entrada)
    rots = [rotulo_de(p) for p in a.subtrai]
    log("exclusivos", f"{rot} - " + " - ".join(rots))
    try:
        est = subtrai(a.entrada, a.subtrai, a.saida, nome=a.nome)
    except ErroSig as exc:
        return erro("exclusivos", str(exc))

    total, restam = est["total"], est["total"]
    log("passo", f"{rot}: {total} hashes")
    for r, t in zip(rots, est["tirou"]):
        restam -= t
        pct = 100.0 * restam / total if total else 0.0
        log("passo", f"  - {r}: tirou {t}, restam {restam} ({pct:.2f}%)")
    pct = 100.0 * est["final"] / total if total else 0.0
    log("exclusivos", f"{est['final']} de {total} hashes sao exclusivos ({pct:.2f}%); "
                      f"md5 {est['md5']}")
    if a.resumo is not None:
        m = R_ROTULO.search(Path(a.entrada).stem)
        k = a.ksize if a.ksize is not None else est["ksize"]
        scaled = int(m.group(2)) if m else ""
        grava_resumo(a.resumo, a.nome or rotulo_de(a.saida), k, scaled, total, rots,
                     est["tirou"])
        log("resumo", str(a.resumo))
    log("saida", str(a.saida))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
