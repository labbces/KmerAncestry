#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
tabela_catalogos.py - numeros de cada catalogo da Figura 10 (completo,
uniformizado e normalizado), para a tabela pedida pelo professor Diego:
leituras, bases e k-mers de cada catalogo.

So LE: os .sig do KaMcEs e os FASTQ da normalizacao digital. Grava so dentro
de --saida.

  tabela_catalogos.py conferir  --saida DIR    o que vai ser lido e o que falta
  tabela_catalogos.py tarefa    --saida DIR --linha N   uma linha do manifesto
  tabela_catalogos.py juntar    --saida DIR    junta as partes em DIR/final/

O QUE SAI DE CADA COISA
  .sig  (sigfluxo.conta_abundancias, em fluxo e memoria constante):
        hashes      = k-mers distintos guardados no catalogo (1 a cada scaled)
        soma_abund  = soma das abundancias = ocorrencias desses k-mers nas leituras
        As estimativas para o conjunto inteiro sao hashes x scaled e
        soma_abund x scaled (o FracMinHash guarda, em media, 1/scaled).
        Ao contrario do hist.tsv, nao ha teto de abundancia: os repetitivos
        de abundancia > 10.000 entram.
  FASTQ da normalizacao: leituras e bases (zcat -f | awk), arquivo por arquivo.

Leituras e bases do completo e do uniformizado NAO sao contadas aqui: os FASTQ
brutos foram apagados depois do manysketch. Elas vem do SraRunTable (no
computador, junto com a tabela).

Variaveis (todas com padrao; o rodar_tabela.sh repassa):
  KS_TAB="50"  SC_TAB="500"      k e scaled dos catalogos (os da Figura 10)
  NORM_FASTQ_DIRS                pastas onde procurar os FASTQ normalizados
                                 (padrao: a pasta acima de CATALOGS_NORM_DIR)
  NORM_FASTQ_GLOBS               padroes dos FASTQ normalizados
                                 (padrao: "*.keep *.keep.gz *normaliz*.f*q* *norm.f*q*")
"""
import argparse
import csv
import os
import re
import subprocess
import sys
from pathlib import Path

CAB_MANIFESTO = ["tipo", "especie", "fonte", "k", "scaled", "arquivo"]
CAB_PARTE = ["tipo", "especie", "fonte", "k", "scaled", "arquivo", "hashes", "soma_abund",
             "leituras", "bases", "erro"]
EXT_FASTQ = re.compile(r"\.(f(ast)?q|keep)(\.gz)?$", re.I)


def env(nome, padrao=""):
    v = os.environ.get(nome, "")
    return v if v.strip() else padrao


def especies():
    return env("SPECIES", "officinarum robustum spontaneum barberi").split()


def sig_de(tipo, sp, k, sc):
    """O .sig de um catalogo, com os nomes do KaMcEs, ou None."""
    cat, norm = Path(env("CATALOGS_DIR")), Path(env("CATALOGS_NORM_DIR"))
    ref = env("UNIFORME_REF", "spontaneum")
    if tipo == "completo":
        cands = [cat / f"{sp}_{k}_scaled{sc}.sig"]
    elif tipo == "uniformizado":
        cands = [cat / f"{sp}_uniformizado_{k}_scaled{sc}.sig"]
        if sp == ref:                       # a referencia: o completo E o uniformizado
            cands.append(cat / f"{sp}_{k}_scaled{sc}.sig")
    else:
        cands = [cat / f"{sp}_normalizado_{k}_scaled{sc}.sig",
                 norm / f"{sp}_k{k}_sc{sc}_normalized.sig",
                 norm / f"{sp}_k{k}_scaled{sc}_normalized.sig"]
    for c in cands:
        if c.exists():
            return c
    return None


def fastqs_normalizados():
    """[(especie ou '', arquivo, bytes)] dos FASTQ que casam os padroes."""
    padrao_dir = str(Path(env("CATALOGS_NORM_DIR", ".")).parent)
    pastas = [Path(p) for p in env("NORM_FASTQ_DIRS", padrao_dir).split()]
    globs = env("NORM_FASTQ_GLOBS", "*.keep *.keep.gz *normaliz*.f*q* *norm.f*q*").split()
    vistos, saida = set(), []
    for d in pastas:
        if not d.is_dir():
            continue
        for g in globs:
            for p in d.rglob(g):
                if not p.is_file() or p in vistos or p.suffix == ".sig":
                    continue
                if not EXT_FASTQ.search(p.name):
                    continue
                vistos.add(p)
                caminho = str(p).lower()
                sp = next((s for s in especies() if s.lower() in caminho), "")
                saida.append((sp, p, p.stat().st_size))
    return sorted(saida, key=lambda x: (x[0], str(x[1])))


def outros_fastq():
    """FASTQ nas mesmas pastas que NAO casaram os padroes (para o conferir)."""
    padrao_dir = str(Path(env("CATALOGS_NORM_DIR", ".")).parent)
    pegos = {p for _, p, _ in fastqs_normalizados()}
    out = []
    for d in [Path(p) for p in env("NORM_FASTQ_DIRS", padrao_dir).split()]:
        if d.is_dir():
            out += [p for p in d.rglob("*") if p.is_file() and EXT_FASTQ.search(p.name) and p not in pegos]
    return sorted(out)


def manifesto(saida):
    ks, scs = env("KS_TAB", "50").split(), env("SC_TAB", "500").split()
    linhas, faltam = [], []
    for k in ks:
        for sc in scs:
            for tipo in ("completo", "uniformizado", "normalizado"):
                for sp in especies():
                    s = sig_de(tipo, sp, k, sc)
                    if s is None:
                        faltam.append(f"{tipo} {sp} k={k} scaled={sc}")
                    else:
                        linhas.append([tipo, sp, "sig", k, sc, str(s)])
    sem_especie = []
    for sp, p, _ in fastqs_normalizados():
        if sp:
            linhas.append(["normalizado", sp, "fastq", "", "", str(p)])
        else:
            sem_especie.append(p)
    saida.mkdir(parents=True, exist_ok=True)
    with open(saida / "manifesto.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(CAB_MANIFESTO)
        w.writerows(linhas)
    return linhas, faltam, sem_especie


def gb(n):
    return f"{n / 1e9:.1f} GB"


def conferir(a):
    linhas, faltam, sem_especie = manifesto(a.saida)
    print(f"manifesto: {a.saida / 'manifesto.tsv'} ({len(linhas)} linhas)\n")
    print("CATALOGOS (.sig):")
    for t, sp, fonte, k, sc, arq in linhas:
        if fonte == "sig":
            print(f"  {t:13s} {sp:12s} k={k} sc={sc}  {arq}  ({gb(Path(arq).stat().st_size)})")
    for x in faltam:
        print(f"  FALTA {x}")
    print("\nFASTQ DA NORMALIZACAO (vao ser contados):")
    tot = {}
    for t, sp, fonte, k, sc, arq in linhas:
        if fonte == "fastq":
            tam = Path(arq).stat().st_size
            tot[sp] = tot.get(sp, 0) + tam
            print(f"  {sp:12s} {arq}  ({gb(tam)})")
    if not tot:
        print("  NENHUM. Ajuste NORM_FASTQ_DIRS e/ou NORM_FASTQ_GLOBS e rode o conferir de novo.")
    for sp in especies():
        if sp not in tot:
            print(f"  sem FASTQ normalizado para {sp}")
    for p in sem_especie:
        print(f"  SEM ESPECIE NO CAMINHO (ignorado): {p}")
    outros = outros_fastq()
    if outros:
        print("\nOUTROS FASTQ nas mesmas pastas (NAO entram; se algum for o normalizado, ajuste NORM_FASTQ_GLOBS):")
        for p in outros[:60]:
            print(f"  {p}  ({gb(p.stat().st_size)})")
        if len(outros) > 60:
            print(f"  ... e mais {len(outros) - 60}")
    print("\nConfira acima se cada especie tem os 3 catalogos e o(s) FASTQ certo(s) antes do submeter.")


def conta_sig(arq):
    sys.path.insert(0, str(Path(env("KAMCES_DIR", ".")) / "stages"))
    import sigfluxo                                   # noqa: E402  (o do KaMcEs)
    lido = sigfluxo.conta_abundancias(arq)
    if lido is None:
        raise RuntimeError("sem abundancias (track_abundance desligado)")
    cont, n = lido
    soma = sum(ab * v for ab, v in cont.items())
    assert sum(cont.values()) == n, (sum(cont.values()), n)
    return n, soma


def conta_fastq(arq):
    """Leituras e bases: a 2a linha de cada 4. Confere que o arquivo tem 4 linhas por leitura."""
    cmd = f"zcat -f -- '{arq}' | awk 'NR%4==2{{n++; b+=length($0)}} END{{printf \"%d %d %d\\n\", n, b, NR}}'"
    r = subprocess.run(["bash", "-o", "pipefail", "-c", cmd], capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(r.stderr.strip()[-500:])
    n, b, nr = map(int, r.stdout.split())
    if nr % 4:
        raise RuntimeError(f"{nr} linhas, nao e multiplo de 4 (FASTA? arquivo cortado?)")
    return n, b


def tarefa(a):
    with open(a.saida / "manifesto.tsv", encoding="utf-8") as f:
        linhas = list(csv.DictReader(f, delimiter="\t"))
    m = linhas[a.linha - 1]
    out = dict(m, hashes="", soma_abund="", leituras="", bases="", erro="")
    try:
        if m["fonte"] == "sig":
            out["hashes"], out["soma_abund"] = conta_sig(m["arquivo"])
        else:
            out["leituras"], out["bases"] = conta_fastq(m["arquivo"])
    except Exception as exc:                       # a parte registra o erro; o juntar avisa
        out["erro"] = f"{type(exc).__name__}: {exc}".replace("\t", " ").replace("\n", " ")
    (a.saida / "partes").mkdir(exist_ok=True)
    with open(a.saida / "partes" / f"{a.linha:04d}.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, CAB_PARTE, delimiter="\t")
        w.writeheader()
        w.writerow(out)
    print("\t".join(str(out[c]) for c in CAB_PARTE))
    return 1 if out["erro"] else 0


def juntar(a):
    with open(a.saida / "manifesto.tsv", encoding="utf-8") as f:
        n = sum(1 for _ in f) - 1
    final = a.saida / "final"
    final.mkdir(exist_ok=True)
    linhas, problemas = [], []
    for i in range(1, n + 1):
        p = a.saida / "partes" / f"{i:04d}.tsv"
        if not p.exists():
            problemas.append(f"linha {i}: sem parte (tarefa nao rodou ou morreu)")
            continue
        with open(p, encoding="utf-8") as f:
            r = next(csv.DictReader(f, delimiter="\t"))
        if r["erro"]:
            problemas.append(f"linha {i}: {r['arquivo']}: {r['erro']}")
        linhas.append(r)
    with open(final / "catalogos_detalhe.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, CAB_PARTE, delimiter="\t")
        w.writeheader()
        w.writerows(linhas)
    # resumo: um por tipo x especie (x k x scaled nos .sig)
    res = {}
    for r in linhas:
        if r["erro"]:
            continue
        if r["fonte"] == "sig":
            ch = (r["tipo"], r["especie"], r["k"], r["scaled"])
            x = res.setdefault(ch, {"hashes": 0, "soma_abund": 0, "arquivos_fastq": 0, "leituras": 0, "bases": 0})
            x["hashes"], x["soma_abund"] = int(r["hashes"]), int(r["soma_abund"])
    fq = {}
    for r in linhas:
        if r["fonte"] == "fastq" and not r["erro"]:
            x = fq.setdefault(r["especie"], [0, 0, 0])
            x[0] += 1
            x[1] += int(r["leituras"])
            x[2] += int(r["bases"])
    cab = ["tipo", "especie", "k", "scaled", "hashes", "soma_abund", "kmers_distintos_estimados",
           "ocorrencias_estimadas", "arquivos_fastq", "leituras", "bases"]
    with open(final / "catalogos_resumo.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(cab)
        for (t, sp, k, sc), x in sorted(res.items()):
            nf, lei, bas = fq.get(sp, ["", "", ""]) if t == "normalizado" else ["", "", ""]
            w.writerow([t, sp, k, sc, x["hashes"], x["soma_abund"], x["hashes"] * int(sc),
                        x["soma_abund"] * int(sc), nf, lei, bas])
        com_sig = {sp for (t, sp, _, _) in res if t == "normalizado"}
        for sp, (nf, lei, bas) in sorted(fq.items()):
            if sp not in com_sig:                      # FASTQ contado, mas sem o .sig normalizado
                w.writerow(["normalizado", sp, "", "", "", "", "", "", nf, lei, bas])
    with open(final / "problemas.txt", "w", encoding="utf-8") as f:
        f.write("\n".join(problemas) + ("\n" if problemas else "nenhum\n"))
    print(open(final / "catalogos_resumo.tsv", encoding="utf-8").read())
    print("problemas:", len(problemas))
    for p in problemas:
        print("  ", p)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("modo", choices=["conferir", "tarefa", "juntar"])
    ap.add_argument("--saida", type=Path, required=True)
    ap.add_argument("--linha", type=int)
    a = ap.parse_args()
    if a.modo == "conferir":
        conferir(a)
    elif a.modo == "tarefa":
        sys.exit(tarefa(a))
    else:
        juntar(a)


if __name__ == "__main__":
    main()
