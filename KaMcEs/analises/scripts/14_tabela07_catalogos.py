# -*- coding: utf-8 -*-
"""Tabela 7: leituras, bases e k-mers de cada catálogo (k = 50, scaled = 500).

Leituras e bases do completo e do uniformizado: SraRunTable (dados/sra_runinfo.tsv; cada par conta como duas
leituras), porque os FASTQ brutos foram apagados depois do manysketch. Os acessos do uniformizado são os da
Tabela 4. O normalizado e os k-mers vêm do cluster (cluster/tabela_catalogos/ -> dados/tabela_catalogos/).

Saída: tabelas/tabela07_catalogos.csv
"""
import csv

from comum import DADOS, TABELAS

UNIFORMIZADO = {
    "barberi": "SRR32637094 SRR32637548 SRR32673125 SRR32744469 SRR32744572 SRR32745133",
    "robustum": "SRR12934169 SRR32743552 SRR32744014 SRR32744015 SRR32744016 SRR32744347 SRR32744339 SRR32744463",
    "spontaneum": "SRR12935194 SRR32743804 SRR32743805 SRR32744255 SRR32744256 SRR32744241 SRR32744242 SRR32744254",
    "officinarum": "SRR13165725 SRR13165728 SRR32632778 SRR32633743 SRR32634002 SRR32740712",
}
ESPECIES = ["barberi", "officinarum", "robustum", "spontaneum"]

sra = {r["run"]: r for r in csv.DictReader(open(DADOS / "sra_runinfo.tsv", encoding="utf-8"), delimiter="\t")}
res = {(r["tipo"], r["especie"]): r for r in
       csv.DictReader(open(DADOS / "tabela_catalogos" / "catalogos_resumo.tsv", encoding="utf-8"), delimiter="\t")}


def br(x, d):
    return f"{x:,.{d}f}".replace(",", "X").replace(".", ",").replace("X", ".")


linhas = []
for tipo in ("completo", "uniformizado", "normalizado"):
    for sp in ESPECIES:
        if tipo == "completo":
            runs = [a for a, r in sra.items() if r["scientificName"].endswith(sp)]
        elif tipo == "uniformizado":
            runs = UNIFORMIZADO[sp].split()
        if tipo == "normalizado":
            lei, bas = int(res[(tipo, sp)]["leituras"]), int(res[(tipo, sp)]["bases"])
        else:
            lei = 2 * sum(int(sra[a]["spots"]) for a in runs)
            bas = sum(int(sra[a]["bases"]) for a in runs)
        r = res[(tipo, sp)]
        linhas.append({"Tipo": tipo.capitalize(), "Espécie": "S. " + sp, "Leituras (milhões)": br(lei / 1e6, 1),
                       "Bases (Gbp)": br(bas / 1e9, 2), "K-mers distintos no catálogo (milhões)": br(int(r["hashes"]) / 1e6, 1),
                       "K-mers distintos estimados (bilhões)": br(int(r["kmers_distintos_estimados"]) / 1e9, 1),
                       "K-mers totais estimados (bilhões)": br(int(r["ocorrencias_estimadas"]) / 1e9, 1)})
with open(TABELAS / "tabela07_catalogos.csv", "w", newline="", encoding="utf-8-sig") as f:
    w = csv.DictWriter(f, linhas[0].keys(), delimiter=";")
    w.writeheader()
    w.writerows(linhas)
print("tabela07_catalogos.csv", len(linhas), "linhas")
