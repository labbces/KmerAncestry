#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
resumo_44.py - resume, no cluster, tudo o que a secao 4.4 precisa com a regra
nova da pintura (maior entre prop_spontaneum e prop_officinarum).

So LE as saidas do KaMcEs (sliding, pre-rolling-mode, rolling-mode, CentIER e
tidk); nada delas e alterado. Grava so dentro de --saida.

  resumo_44.py conferir --rolling ROLLING_DIR --pre PRE_ROLLING_DIR
      o que ja existe e o que falta rodar (CSV com e sem as colunas prop_)
  resumo_44.py tarefa --manifesto M --linha N --saida DIR [--cen P] [--tel P]
      um cromossomo (o resumo_44.job chama)
  resumo_44.py juntar --saida DIR
      junta as partes em DIR/final/ e confere

Saidas (em final/):
  janelas.tsv           por registro x k: janelas vencidas por cada especie (pre-rolling-mode)
  duas_especies.tsv     por registro x k x vencedora entre as 4: quem ganharia so entre
                        spontaneum e officinarum (contencao do Parquet do sliding)
  blocos.tsv.gz         rolling-mode sem passo: cada bloco, com as quatro proporcoes
  passo1.tsv            rolling-mode d = 1: composicao de cada barra (a da pintura)
  passo1_segmentos.tsv.gz  d = 1: trechos contiguos da especie majoritaria
  tamanhos.tsv          tamanho e N de cada registro do FASTA
  marcas.tsv            centromeros (CentIER) e janelas do tidk com 50 ou mais repeticoes
  catalogos.tsv         os catalogos (reference_name) que estao em cada Parquet
  problemas.tsv         o que faltou ou nao bateu
"""
import argparse
import csv
import glob
import gzip
import math
import os
import re
import sys
import traceback
from pathlib import Path

CONJUNTOS = {"repetitivo": [50], "valid_repetitivo": [19, 31, 50]}   # k de cada um
SC, JANELA, PCTS = 500, "w1000000_d1000", [5, 10, 20, 25, 30]
W_PB = 1_000_000
ESP = ["spontaneum", "officinarum", "robustum", "barberi"]
ROT4 = ESP + ["empate", "NA"]
TIDK_MIN = 50
CAB = {
    "janelas": ["conjunto", "cromossomo", "registro", "k", "scaled", "janelas", "fim"] + ROT4,
    "duas_especies": ["conjunto", "cromossomo", "registro", "k", "scaled", "vencedora4", "janelas",
                      "spontaneum_maior", "officinarum_maior", "iguais", "mediana_sp_menos_of"],
    "blocos": ["conjunto", "cromossomo", "registro", "k", "scaled", "pct", "w", "d", "start", "end", "x0", "x1",
               "species4", "vote_fraction"] + [f"prop_{e}" for e in ESP] + ["rotulo"],
    "passo1": ["conjunto", "cromossomo", "registro", "k", "scaled", "pct", "w", "janelas_maiores", "comprimento",
               "n_spontaneum", "n_officinarum", "n_empate", "n_NA", "n_moda4_robustum", "n_moda4_barberi",
               "area_spontaneum", "area_officinarum", "area_empate", "area_NA", "segmentos"],
    "passo1_segmentos": ["conjunto", "cromossomo", "registro", "k", "scaled", "pct", "inicio", "fim", "rotulo"],
    "tamanhos": ["conjunto", "cromossomo", "registro", "bases", "N"],
    "marcas": ["conjunto", "cromossomo", "registro", "tipo", "inicio", "fim", "repeticoes", "fim_do_registro", "arquivo"],
    "catalogos": ["conjunto", "cromossomo", "arquivo", "reference_name"],
    "problemas": ["conjunto", "cromossomo", "problema"],
}
COMPACTA = {"blocos", "passo1_segmentos"}
NOME_ROL = re.compile(r"^(?P<base>.+)_k(?P<k>\d+)_sc(?P<sc>\d+)_rolling_mode_w(?P<p>\d+)pct_d(?P<d>1|\d+pct)\.csv$")


def tem_prop(arq):
    with open(arq, encoding="utf-8") as f:
        c = f.readline().strip().split(",")
    return "prop_spontaneum" in c and "prop_officinarum" in c


# ------------------------------------------------------------------ conferir --
def conferir(a):
    print(f"{'conjunto':18s} {'k':>3s} {'modo':10s} {'cromossomos':>11s} {'CSV':>5s} {'com prop_':>9s}  situacao")
    ok = True
    for conj, ks in CONJUNTOS.items():
        raiz = Path(a.rolling) / conj
        pre = Path(a.pre) / conj
        esperado = len([p for p in pre.glob("*") if p.is_dir()]) if pre.is_dir() else 0
        if not esperado:
            print(f"{conj:18s}  sem pre-rolling-mode em {pre}")
            ok = False
            continue
        for k in ks:
            for modo in ("sem passo", "d = 1"):
                if modo == "d = 1" and k != 50:
                    continue
                crs, n, com = set(), 0, 0
                for arq in raiz.glob(f"*/{JANELA}/*_k{k}_sc{SC}_rolling_mode_w*pct_d*.csv"):
                    m = NOME_ROL.match(arq.name)
                    if not m or int(m["p"]) not in PCTS or (m["d"] == "1") != (modo == "d = 1"):
                        continue
                    n += 1
                    if tem_prop(arq):
                        com += 1
                        crs.add(arq.parent.parent.name)
                cheio = com == esperado * len(PCTS)
                ok &= cheio
                print(f"{conj:18s} {k:3d} {modo:10s} {len(crs):5d} de {esperado:3d} {n:5d} {com:9d}  "
                      + ("ok" if cheio else "FALTA: rodar o rolling-mode"))
    print("\ntudo pronto" if ok else "\nha rolling-mode para rodar (veja FALTA acima)")
    return 0 if ok else 1


# -------------------------------------------------------------------- tarefa --
class Saidas:
    def __init__(self, pasta, conj, nome):
        self.p, self.conj, self.nome, self.l = Path(pasta) / "partes", conj, nome, {t: [] for t in CAB}

    def poe(self, t, *v):
        self.l[t].append((self.conj, self.nome) + v)

    def problema(self, txt):
        print("PROBLEMA:", txt, flush=True)
        self.poe("problemas", txt)

    def grava(self):
        self.p.mkdir(parents=True, exist_ok=True)
        for t, ls in self.l.items():
            fim = self.p / f"{t}.{self.conj}.{self.nome}.tsv.gz"
            tmp = fim.with_name("." + fim.name + f".{os.getpid()}")
            with gzip.open(tmp, "wt", encoding="utf-8", newline="") as f:
                w = csv.writer(f, delimiter="\t", lineterminator="\n")
                w.writerows(ls)
            os.replace(tmp, fim)


def num(x):
    return "NA" if x is None or x != x else f"{x:.6g}"


def le_pre(arq):
    import numpy as np
    import pyarrow.csv as pc
    t = pc.read_csv(arq, convert_options=pc.ConvertOptions(
        include_columns=["record_id", "start", "end", "species"], strings_can_be_null=False))
    rec = np.asarray(t["record_id"].to_pylist(), dtype=object)
    esp = np.asarray(t["species"].to_pylist(), dtype=object)
    return rec, t["start"].to_numpy(), t["end"].to_numpy(), esp


def registros(rec):
    """Os registros na ordem em que aparecem."""
    return list(dict.fromkeys(rec.tolist()))


def faz_janelas(s, pre, nome, k):
    import numpy as np
    arq = Path(pre) / f"{nome}_k{k}_sc{SC}_{JANELA}.csv"
    if not arq.is_file():
        s.problema(f"sem o pre-rolling-mode {arq.name}")
        return None
    rec, ini, fim, esp = le_pre(str(arq))
    esp = np.where(esp == "", "NA", esp)
    contas = {}
    for r in registros(rec):
        q = rec == r
        c = {e: int((esp[q] == e).sum()) for e in ROT4}
        if sum(c.values()) != int(q.sum()):
            s.problema(f"{arq.name} {r}: especie desconhecida em {int(q.sum()) - sum(c.values())} janelas")
        contas[r] = c
        s.poe("janelas", r, k, SC, int(q.sum()), int(fim[q].max()), *[c[e] for e in ROT4])
    return contas


def faz_parquet(s, pasta, nome, k, contas):
    """Vencedora entre as 4 x vencedora so entre spontaneum e officinarum."""
    import numpy as np
    import pyarrow as pa
    import pyarrow.parquet as pq
    arq = Path(pasta) / f"{nome}_k{k}_sc{SC}_{JANELA}.parquet"
    if not arq.is_file():
        s.problema(f"sem o Parquet {arq.name}")
        return
    cols = set(pq.ParquetFile(str(arq)).schema_arrow.names)
    i_ini = "start_1based" if "start_1based" in cols else "start"
    pede = ["record_id", "reference_name", i_ini, "window_containment_in_reference"]
    tem_hash = "window_hash_count" in cols
    t = pq.read_table(str(arq), columns=pede + (["window_hash_count"] if tem_hash else []))

    def codigos(c):
        col = t.column(c)
        if pa.types.is_dictionary(col.type):
            col = col.cast(pa.string())
        d = col.combine_chunks().dictionary_encode()
        if isinstance(d, pa.ChunkedArray):
            d = d.combine_chunks()
        return d.indices.to_numpy(zero_copy_only=False).astype(np.int64), [str(x) for x in d.dictionary.to_pylist()]

    rec, recs = codigos("record_id")
    ref, refs = codigos("reference_name")
    for r in refs:
        s.poe("catalogos", arq.name, r)
    raiz = [next((e for e in ESP if r == e or r.startswith(e + "_")), r) for r in refs]
    if sorted(raiz) != sorted(ESP):
        s.problema(f"{arq.name}: catalogos {refs} nao sao um de cada especie")
        return
    n = t.num_rows
    ini = t.column(i_ini).to_numpy()
    cont = t.column("window_containment_in_reference").to_numpy().astype(float)
    ordem = np.lexsort((ref, ini, rec))
    if n % 4 or (ref[ordem].reshape(-1, 4) != np.arange(4)).any():
        s.problema(f"{arq.name}: nem toda janela tem os 4 catalogos")
        return
    M = cont[ordem].reshape(-1, 4)
    R = rec[ordem].reshape(-1, 4)[:, 0]
    ruim = (~np.isfinite(M)).any(1)
    if tem_hash:
        ruim |= t.column("window_hash_count").to_numpy()[ordem].reshape(-1, 4)[:, 0] == 0
    X = np.where(np.isfinite(M), M, -np.inf)
    topo = X.max(1)
    nt = (X == topo[:, None]).sum(1)
    pos = np.array([ESP.index(e) for e in raiz])
    v4 = pos[X.argmax(1)]
    v4 = np.where(nt > 1, 4, v4)
    v4 = np.where(ruim, 5, v4)
    sp, of = M[:, raiz.index("spontaneum")], M[:, raiz.index("officinarum")]
    for ir, r in enumerate(recs):
        q = R == ir
        for iv, v in enumerate(ROT4):
            z = q & (v4 == iv)
            m = int(z.sum())
            if contas is not None and contas.get(r, {}).get(v, 0) != m:
                s.problema(f"{arq.name} {r}: {v} = {m} no Parquet e {contas.get(r, {}).get(v, 0)} no pre-rolling-mode")
            if not m:
                continue
            if v == "NA":
                s.poe("duas_especies", r, k, SC, v, m, 0, 0, 0, "NA")
                continue
            s.poe("duas_especies", r, k, SC, v, m, int((sp[z] > of[z]).sum()), int((of[z] > sp[z]).sum()),
                  int((sp[z] == of[z]).sum()), num(float(np.median(sp[z] - of[z]))))


def le_rolling(arq):
    import numpy as np
    import pyarrow as pa
    import pyarrow.csv as pc
    f = pa.float64()
    i = pa.int64()
    t = pc.read_csv(arq, convert_options=pc.ConvertOptions(
        column_types={"record_id": pa.string(), "species": pa.string(), "w": i, "d": i, "start": i, "end": i,
                      "vote_fraction": f, **{f"prop_{e}": f for e in ESP}},
        include_columns=["record_id", "w", "d", "start", "end", "species", "vote_fraction"] + [f"prop_{e}" for e in ESP],
        null_values=["NA", ""], strings_can_be_null=False))
    d = {c: np.asarray(t[c].to_pylist(), dtype=object) if c in ("record_id", "species")
         else t[c].to_numpy() for c in t.column_names}
    sp, of = d["prop_spontaneum"].astype(float), d["prop_officinarum"].astype(float)
    nulo = np.isnan(sp) | np.isnan(of)
    # 0 spontaneum, 1 officinarum, 2 empate, 3 NA: a regra da pintura
    rot = np.where(sp > of, 0, np.where(of > sp, 1, 2))
    d["rot"] = np.where(nulo, np.where(d["species"] == "empate", 2, 3), rot)
    return d


ROT = ["spontaneum", "officinarum", "empate", "NA"]


def faz_rolling(s, pasta, nome, k, modo_d1):
    import numpy as np
    base = Path(pasta) / JANELA
    for p in PCTS:
        arq = base / f"{nome}_k{k}_sc{SC}_rolling_mode_w{p}pct_d{'1' if modo_d1 else f'{p}pct'}.csv"
        if not arq.is_file():
            s.problema(f"sem o rolling-mode {arq.name}")
            continue
        if not tem_prop(arq):
            s.problema(f"rolling-mode antigo, sem as colunas prop_: {arq.name}")
            continue
        d = le_rolling(str(arq))
        for r in registros(d["record_id"]):
            q = np.where(d["record_id"] == r)[0]
            a, b, rot = d["start"][q], d["end"][q], d["rot"][q]
            L = int(b[-1])
            if not modo_d1:
                # os limites pintados: o meio do caminho entre os centros vizinhos
                x = [0]
                for j in range(len(q) - 1):
                    c1, c0 = b[j] - (W_PB - 1) / 2, a[j + 1] + (W_PB - 1) / 2
                    x.append(int(math.floor((c1 + c0) / 2 + 0.5)))
                x.append(L)
                for j, i in enumerate(q):
                    s.poe("blocos", r, k, SC, p, int(d["w"][i]), int(d["d"][i]), int(a[j]), int(b[j]), x[j], x[j + 1],
                          d["species"][i], num(float(d["vote_fraction"][i])), *[num(float(d[f"prop_{e}"][i])) for e in ESP],
                          ROT[rot[j]])
                continue
            # d = 1: em cada ponto, quantas janelas maiores de cada rotulo o cobrem
            fimp = b + 1
            pts = np.unique(np.concatenate((a, fimp)))
            x0, comp = pts[:-1], np.diff(pts)
            conta = np.vstack([np.searchsorted(np.sort(a[rot == z]), x0, "right")
                               - np.searchsorted(np.sort(fimp[rot == z]), x0, "right") for z in range(4)])
            esp = conta[0] + conta[1]
            com = esp > 0
            fr_sp = np.where(com, conta[0] / np.maximum(esp, 1), 0.0)
            area = [float((comp * fr_sp).sum()), float((comp * np.where(com, 1 - fr_sp, 0)).sum()),
                    float(comp[~com & (conta[2] > 0)].sum()), float(comp[~com & (conta[2] == 0)].sum())]
            maior = np.where(com, np.where(conta[0] > conta[1], 0, np.where(conta[1] > conta[0], 1, 2)),
                             np.where(conta[2] > 0, 2, 3))
            corte = np.concatenate(([0], np.where(np.diff(maior) != 0)[0] + 1))
            fins = np.concatenate((corte[1:], [len(maior)]))
            for c0, c1 in zip(corte, fins):
                s.poe("passo1_segmentos", r, k, SC, p, int(x0[c0]), int(x0[c1 - 1] + comp[c1 - 1]), ROT[maior[c0]])
            s.poe("passo1", r, k, SC, p, int(d["w"][q[0]]), len(q), L, *[int((rot == z).sum()) for z in range(4)],
                  int((d["species"][q] == "robustum").sum()), int((d["species"][q] == "barberi").sum()),
                  *[num(x) for x in area], len(corte))


def faz_fasta(s, fasta):
    if not fasta or not os.path.isfile(fasta):
        s.problema(f"FASTA nao encontrado ({fasta or 'vazio'})")
        return
    ab = gzip.open if fasta.endswith(".gz") else open
    nome, n, m = None, 0, 0
    with ab(fasta, "rt") as f:
        for l in f:
            if l.startswith(">"):
                if nome is not None:
                    s.poe("tamanhos", nome, n, m)
                nome, n, m = l[1:].split()[0], 0, 0
            else:
                l = l.strip()
                n += len(l)
                m += l.count("N") + l.count("n")
    if nome is not None:
        s.poe("tamanhos", nome, n, m)


def caminho(padrao, fasta):
    b = os.path.basename(fasta)
    b = b[:-3] if b.endswith(".gz") else b
    cr = b.rsplit(".", 1)[0]
    return sorted(glob.glob(padrao.replace("{cromossomo}", cr).replace("{pasta_fasta}", os.path.dirname(fasta))))


def faz_marcas(s, fasta, cen, tel):
    if not fasta:
        return
    achou = caminho(cen, fasta) if cen else []
    if not achou:
        s.problema("sem arquivo do CentIER")
    for arq in achou:
        with open(arq, encoding="utf-8") as f:
            for l in f:
                c = l.split()
                if len(c) >= 3 and not c[0].startswith("#"):
                    s.poe("marcas", c[0], "centromero", c[1], c[2], "", "", os.path.basename(arq))
    achou = caminho(tel, fasta) if tel else []
    if not achou:
        s.problema("sem arquivo do tidk")
    for arq in achou:
        with open(arq, encoding="utf-8") as f:
            cab = f.readline().rstrip("\r\n")
            sep = "\t" if "\t" in cab else ","
            nm = [x.strip() for x in cab.split(sep)]
            ii, iw, fw, rv = (nm.index(x) for x in ("id", "window", "forward_repeat_number", "reverse_repeat_number"))
            por = {}
            for l in f:
                c = l.rstrip("\r\n").split(sep)
                if len(c) > max(ii, iw, fw, rv):
                    por.setdefault(c[ii], []).append((int(c[iw]), int(c[fw]) + int(c[rv])))
        for r, js in por.items():
            js.sort()
            ini = 0
            for fim, n in js:
                if n >= TIDK_MIN:
                    s.poe("marcas", r, "tidk", ini, fim, n, js[-1][0], os.path.basename(arq))
                ini = fim


def tarefa(a):
    linhas = Path(a.manifesto).read_text(encoding="utf-8").splitlines()
    conj, nome, pre, rolling, parquet, fasta = (linhas[a.linha - 1].split("\t") + [""] * 6)[:6]
    s = Saidas(a.saida, conj, nome)
    print(f"{conj} {nome}", flush=True)
    passos = []
    for k in CONJUNTOS[conj]:
        contas = {}

        def jan(k=k, contas=contas):
            contas.update(x=faz_janelas(s, pre, nome, k))
        passos += [(f"janelas k={k}", jan),
                   (f"parquet k={k}", lambda k=k, contas=contas: faz_parquet(s, parquet, nome, k, contas.get("x"))),
                   (f"blocos k={k}", lambda k=k: faz_rolling(s, rolling, nome, k, False))]
        if k == 50:
            passos.append(("passo 1", lambda k=k: faz_rolling(s, rolling, nome, k, True)))
    passos += [("fasta", lambda: faz_fasta(s, fasta)), ("marcas", lambda: faz_marcas(s, fasta, a.cen, a.tel))]
    for rotulo, f in passos:                # um passo com erro nao derruba os outros
        try:
            f()
            print("  ok", rotulo, flush=True)
        except Exception as e:              # noqa: BLE001
            traceback.print_exc()
            s.problema(f"{rotulo}: {type(e).__name__}: {e}")
    s.grava()
    print("fim", flush=True)
    return 0


# -------------------------------------------------------------------- juntar --
def juntar(a):
    saida = Path(a.saida)
    fim = saida / "final"
    fim.mkdir(parents=True, exist_ok=True)
    dados = {}
    for t, cab in CAB.items():
        arqs = sorted((saida / "partes").glob(f"{t}.*.tsv.gz"))
        ls = []
        for q in arqs:
            with gzip.open(q, "rt", encoding="utf-8", newline="") as f:
                ls += list(csv.reader(f, delimiter="\t"))
        dados[t] = ls
        nome = fim / (f"{t}.tsv.gz" if t in COMPACTA else f"{t}.tsv")
        ab = gzip.open if t in COMPACTA else open
        with ab(nome, "wt", encoding="utf-8", newline="") as f:
            w = csv.writer(f, delimiter="\t", lineterminator="\n")
            w.writerow(cab)
            w.writerows(ls)
        print(f"{nome.name:26s} {len(arqs):4d} partes {len(ls):8d} linhas {nome.stat().st_size / 1e6:8.2f} MB")
    if a.manifesto:
        feitos = {tuple(q.name.split(".", 2)[1:]) for q in (saida / "partes").glob("janelas.*.tsv.gz")}
        feitos = {(c, n[: -len(".tsv.gz")]) for c, n in feitos}
        falta = [l.split("\t")[:2] for l in Path(a.manifesto).read_text(encoding="utf-8").splitlines()
                 if tuple(l.split("\t")[:2]) not in feitos]
        print(f"\ncromossomos sem resultado: {len(falta)}", ["/".join(x) for x in falta][:20])
    print("\nconferencia rapida (blocos, k = 50):")
    for conj in CONJUNTOS:
        for p in PCTS:
            c = {}
            for l in dados["blocos"]:
                if l[0] == conj and l[3] == "50" and l[5] == str(p):
                    c[l[-1]] = c.get(l[-1], 0) + int(l[11]) - int(l[10])
            t = sum(c.values())
            if t:
                print(f"  {conj:18s} moda {p:2d}%  {t / 1e9:6.3f} Gb  "
                      + "  ".join(f"{e} {100 * c.get(e, 0) / t:.2f}%" for e in ROT if c.get(e)))
    print(f"\nproblemas: {len(dados['problemas'])}")
    for l in dados["problemas"][:30]:
        print("  ", " | ".join(l))
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("conferir")
    p.add_argument("--rolling", required=True)
    p.add_argument("--pre", required=True)
    p = sp.add_parser("tarefa")
    p.add_argument("--manifesto", required=True)
    p.add_argument("--linha", type=int, required=True)
    p.add_argument("--saida", required=True)
    p.add_argument("--cen", default="")
    p.add_argument("--tel", default="")
    p = sp.add_parser("juntar")
    p.add_argument("--saida", required=True)
    p.add_argument("--manifesto", default="")
    a = ap.parse_args()
    return {"conferir": conferir, "tarefa": tarefa, "juntar": juntar}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
