#!/usr/bin/env python3
"""
Deriva assinaturas de scaled grosso a partir das finas que ja estao em disco.

POR QUE ISTO EXISTE. Um sketch com ``scaled=N`` guarda exatamente os hashes
menores que ``MAX_HASH / N``. Logo o pedaco de um sketch scaled=50 abaixo de
``MAX_HASH / 200`` E, hash a hash, o sketch scaled=200 do mesmo material -
identidade, nao aproximacao. Entao, uma vez que exista o .sig mais fino de um
(especie, k), TODOS os scaled mais grossos daquele par saem dele em segundos,
lendo disco, sem abrir uma conexao de rede e sem gastar um segundo de fila.

O `catalogs` ja faz isso dentro de uma corrida. Este script faz para as
corridas que ja aconteceram: e a diferenca entre re-streamar 300 GB de FASTQ e
rodar meio minuto no no de login.

    ./kamces derivar --simular    # so diz o que daria para derivar
    ./kamces derivar              # deriva

O que ele NAO faz: inventar um scaled mais fino do que o que existe. Para isso
nao tem jeito, tem que ler os FASTQ - e ele diz exatamente quais pares ficaram
nessa situacao.
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path


# O nome pode ter sufixo: officinarum_valid, officinarum_uniformizado. Com
# [a-z]+ o inventario simplesmente NAO ENXERGAVA esses catalogos, e o derivar
# dizia que nao havia nada a fazer.
PADRAO = re.compile(r"^(?P<especie>[A-Za-z][A-Za-z0-9_]*?)_(?P<k>\d+)_(?:scaled|s)(?P<scaled>\d+)\.sig$")


class PipelineError(RuntimeError):
    """Problema esperado e explicavel."""


def log(etapa: str, mensagem: str) -> None:
    print(f"INFO [{etapa}] {mensagem}", file=sys.stderr, flush=True)


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Deriva .sig de scaled grosso a partir dos finos ja gravados."
    )
    p.add_argument("--catalogs-dir", type=Path, required=True,
                   help="Pasta com os .sig (CATALOGS_DIR do config).")
    p.add_argument("--species", nargs="+", required=True,
                   help="Especies desejadas.")
    p.add_argument("--ks", nargs="+", required=True,
                   help="Valores de k desejados.")
    p.add_argument("--scaled", nargs="+", required=True,
                   help="Valores de scaled desejados.")
    p.add_argument("--simular", action="store_true",
                   help="So relata o plano; nao grava nada.")
    p.add_argument("--validar", action="store_true",
                   help="Nao grava nada: para cada scaled que existe em disco "
                        "E poderia ter sido derivado de um mais fino, deriva e "
                        "compara hash a hash com o arquivo real. E a prova, no "
                        "SEU sourmash e nos SEUS dados, de que derivar e "
                        "esbocar dao o mesmo objeto.")
    p.add_argument("--force", action="store_true",
                   help="Regrava combinacoes que ja existem.")
    return p.parse_args()


def lista_int(valores: list[str], rotulo: str) -> list[int]:
    """Aceita '7 19 31', '7,19,31' e as duas formas misturadas."""
    saida, vistos = [], set()
    for bruto in valores:
        for pedaco in re.split(r"[,\s]+", bruto):
            pedaco = pedaco.strip()
            if not pedaco:
                continue
            try:
                n = int(pedaco)
            except ValueError as exc:
                raise PipelineError(f"{rotulo} tem valor nao inteiro: {pedaco}") from exc
            if n <= 0:
                raise PipelineError(f"{rotulo} deve ser > 0: {n}")
            if n not in vistos:
                saida.append(n)
                vistos.add(n)
    if not saida:
        raise PipelineError(f"{rotulo} vazio")
    return saida


def lista_especies(valores: list[str]) -> list[str]:
    saida, vistos = [], set()
    for bruto in valores:
        for pedaco in re.split(r"[,\s]+", bruto):
            nome = pedaco.strip().lower()
            if nome and nome not in vistos:
                saida.append(nome)
                vistos.add(nome)
    if not saida:
        raise PipelineError("--species vazio")
    return saida


def importar_sourmash():
    try:
        import sourmash
        from sourmash import SourmashSignature, save_signatures
    except ImportError as exc:
        raise PipelineError(
            "sourmash e necessario. Carregue o modulo do cluster ou o venv "
            "do ./kamces setup."
        ) from exc
    return sourmash, SourmashSignature, save_signatures


def inventario(pasta: Path) -> dict[tuple[str, int], dict[int, Path]]:
    """Mapeia (especie, k) -> {scaled: caminho} do que ja existe em disco."""
    if not pasta.is_dir():
        raise PipelineError(f"--catalogs-dir nao existe: {pasta}")
    achados: dict[tuple[str, int], dict[int, Path]] = {}
    for caminho in sorted(pasta.glob("*.sig")):
        m = PADRAO.match(caminho.name)
        if not m or caminho.stat().st_size == 0:
            continue
        chave = (m["especie"], int(m["k"]))
        achados.setdefault(chave, {})[int(m["scaled"])] = caminho
    return achados


def caminho_saida(pasta: Path, especie: str, k: int, scaled: int) -> Path:
    return pasta / f"{especie}_{k}_scaled{scaled}.sig"


def plano_de_streaming(sem_base, scaleds):
    """O MINIMO que precisa passar pelos FASTQ.

    Para cada k, basta streamar o scaled MAIS FINO que falta: todos os outros
    daquele k saem dele por downsample depois. Streamar um k por vez mantem um
    unico sketch na memoria, que e o recurso que mata este estagio.
    """
    por_k: dict[int, set[int]] = {}
    especies_por_k: dict[int, set[str]] = {}
    for especie, k, sc, _base in sem_base:
        por_k.setdefault(k, set()).add(sc)
        especies_por_k.setdefault(k, set()).add(especie)
    return {k: (min(v), sorted(especies_por_k[k])) for k, v in sorted(por_k.items())}


def planeja(achados, especies, ks, scaleds, pasta, force):
    """Separa o que ja existe, o que da para derivar e o que exige os FASTQ."""
    existe, derivavel, sem_base = [], [], []
    for especie in especies:
        for k in ks:
            disco = achados.get((especie, k), {})
            base = min(disco) if disco else None
            for sc in scaleds:
                alvo = caminho_saida(pasta, especie, k, sc)
                if alvo.exists() and alvo.stat().st_size > 0 and not force:
                    existe.append((especie, k, sc))
                elif base is not None and base <= sc:
                    derivavel.append((especie, k, sc, base, disco[base]))
                else:
                    sem_base.append((especie, k, sc, base))
    return existe, derivavel, sem_base


def carrega_minhash(sourmash, caminho: Path, k: int):
    try:
        assinaturas = list(sourmash.load_file_as_signatures(
            str(caminho), ksize=k, select_moltype="DNA"))
    except Exception as exc:
        raise PipelineError(f"Nao consegui ler {caminho}: {exc}") from exc
    if len(assinaturas) != 1:
        raise PipelineError(
            f"{caminho} tem {len(assinaturas)} assinatura(s) com k={k}; "
            "este pipeline espera exatamente uma."
        )
    return assinaturas[0].minhash


def grava(minhash, especie: str, k: int, sc: int, alvo: Path,
          SourmashSignature, save_signatures) -> None:
    assinatura = SourmashSignature(
        minhash, name=f"{especie}_k{k}_s{sc}", filename=str(alvo))
    temporario = alvo.with_suffix(".sig.parcial")
    try:
        with temporario.open("wt", encoding="utf-8") as fh:
            save_signatures([assinatura], fh)
    except OSError as exc:
        temporario.unlink(missing_ok=True)
        raise PipelineError(f"Nao consegui gravar {alvo}: {exc}") from exc
    if temporario.stat().st_size == 0:
        temporario.unlink(missing_ok=True)
        raise PipelineError(f"Saida vazia para {alvo}")
    # So promove depois de fechar: um sinal no meio da escrita nao deixa
    # um .sig truncado com cara de bom para o proximo estagio.
    temporario.replace(alvo)


def valida(sourmash, achados, especies, ks, scaleds) -> int:
    """Confere a identidade do downsample contra os .sig ja esbocados.

    Nao precisa de nada novo: se voce tem scaled=200 e scaled=500 do mesmo
    (especie, k), da para derivar o 500 a partir do 200 e comparar com o 500
    que o sourmash esbocou lendo os FASTQ. Sao ou nao sao o mesmo conjunto de
    hashes - e a resposta e do seu cluster, nao minha.
    """
    pares = 0
    iguais = 0
    problemas: list[str] = []

    for especie in especies:
        for k in ks:
            disco = achados.get((especie, k), {})
            presentes = sorted(sc for sc in disco if sc in scaleds)
            if len(presentes) < 2:
                continue
            base_sc = presentes[0]
            fino = carrega_minhash(sourmash, disco[base_sc], k)
            for sc in presentes[1:]:
                pares += 1
                try:
                    derivado = fino.downsample(scaled=sc)
                except Exception as exc:
                    problemas.append(f"{especie} k={k} scaled={sc}: "
                                     f"downsample falhou: {exc}")
                    continue
                direto = carrega_minhash(sourmash, disco[sc], k)
                h_der = set(derivado.hashes)
                h_dir = set(direto.hashes)
                if h_der == h_dir:
                    iguais += 1
                    veredito = "IDENTICO"
                    extra = ""
                else:
                    so_der = len(h_der - h_dir)
                    so_dir = len(h_dir - h_der)
                    veredito = "DIFERENTE"
                    extra = f"  (+{so_der} / -{so_dir})"
                    problemas.append(
                        f"{especie} k={k}: derivado de scaled={base_sc} para "
                        f"{sc} tem {so_der} hash(es) a mais e {so_dir} a menos "
                        f"que o esbocado direto")
                print(f"  {especie:<12} k={k:<3} scaled={base_sc:<5}-> {sc:<5}"
                      f"{len(h_dir):>9} hashes  {veredito}{extra}",
                      file=sys.stderr)
                del derivado, direto
            del fino

    print(file=sys.stderr)
    if pares == 0:
        log("validar", "nenhum par comparavel: e preciso ter, do mesmo "
                       "(especie, k), pelo menos dois scaled em disco")
        return 0
    log("validar", f"{iguais}/{pares} par(es) identicos hash a hash")
    for linha in problemas:
        print(f"  ! {linha}", file=sys.stderr)
    if iguais == pares:
        log("validar", "derivar e esbocar produzem o MESMO conjunto neste "
                       "cluster, nesta versao do sourmash")
        return 0
    log("validar", "houve divergencia - NAO use o derivar antes de entender")
    return 1


def executa(args: argparse.Namespace) -> int:
    especies = lista_especies(args.species)
    ks = lista_int(args.ks, "--ks")
    scaleds = sorted(lista_int(args.scaled, "--scaled"))
    pasta = args.catalogs_dir

    achados = inventario(pasta)

    if args.validar:
        sourmash, _, _ = importar_sourmash()
        log("validar", f"conferindo o downsample contra os .sig de {pasta}")
        return valida(sourmash, achados, especies, ks, scaleds)

    existe, derivavel, sem_base = planeja(
        achados, especies, ks, scaleds, pasta, args.force)

    total = len(especies) * len(ks) * len(scaleds)
    log("plano", f"{total} combinacao(oes) pedidas em {pasta}")
    log("plano", f"{len(existe)} ja em disco")
    log("plano", f"{len(derivavel)} deriva(veis) de um sketch mais fino (sem rede)")
    log("plano", f"{len(sem_base)} exige(m) ler os FASTQ")

    if sem_base:
        print("\nprecisam de ./kamces catalogs (nao ha sketch mais fino):",
              file=sys.stderr)
        for especie, k, sc, base in sem_base:
            motivo = "nenhum sketch deste k" if base is None else \
                     f"o mais fino em disco e scaled={base}"
            print(f"  {especie:<12} k={k:<3} scaled={sc:<5} ({motivo})",
                  file=sys.stderr)

        # Nem toda essa lista precisa de uma passada pelos FASTQ. Por k, so o
        # scaled mais fino precisa; os outros derivam dele depois.
        plano = plano_de_streaming(sem_base, scaleds)
        n_passadas = len(plano)
        print(f"\nplano minimo: {n_passadas} submissao(oes), "
              f"1 sketch por tarefa (o resto deriva depois):", file=sys.stderr)
        comandos = [(f"KS={k} SCALEDS={sc} ./kamces catalogs",
                     f"{len(esp)} especie(s): {' '.join(esp)}")
                    for k, (sc, esp) in plano.items()]
        comandos.append(("./kamces derivar", "os scaled grossos, sem rede"))
        largura = max(len(c) for c, _ in comandos)
        for comando, nota in comandos:
            print(f"  {comando.ljust(largura)}   # {nota}", file=sys.stderr)
        derivaveis_depois = len(sem_base) - sum(len(e) for _, e in plano.values())
        if derivaveis_depois > 0:
            print(f"\n  ({derivaveis_depois} das {len(sem_base)} combinacoes acima "
                  f"saem do derivar depois dessas {n_passadas} submissao(oes) - "
                  f"nao streame elas)", file=sys.stderr)

    if not derivavel:
        log("fim", "nada a derivar")
        return 0

    if args.simular:
        print("\nseriam derivadas (--simular, nada foi gravado):", file=sys.stderr)
        for especie, k, sc, base, _ in derivavel:
            print(f"  {especie}_{k}_scaled{sc}.sig  <-  scaled={base}", file=sys.stderr)
        return 0

    sourmash, SourmashSignature, save_signatures = importar_sourmash()

    # Agrupa por arquivo de origem: cada base e lida do disco UMA vez e todos
    # os scaled que saem dela sao gravados antes de solta-la da memoria.
    por_base: dict[tuple[str, int, Path], list[int]] = {}
    for especie, k, sc, base, caminho in derivavel:
        por_base.setdefault((especie, k, caminho), []).append(sc)

    gravadas = 0
    for (especie, k, caminho), alvos in sorted(por_base.items()):
        log("base", f"lendo {caminho.name} para {len(alvos)} scaled: "
                    f"{sorted(alvos)}")
        fino = carrega_minhash(sourmash, caminho, k)
        base_scaled = int(getattr(fino, "scaled", 0) or 0)
        for sc in sorted(alvos):
            if sc == base_scaled:
                derivado = fino
            elif sc < base_scaled:
                raise PipelineError(
                    f"{caminho.name} tem scaled={base_scaled}; nao da para "
                    f"produzir scaled={sc} (mais fino) a partir dele."
                )
            else:
                try:
                    derivado = fino.downsample(scaled=sc)
                except Exception as exc:
                    raise PipelineError(
                        f"downsample de {caminho.name} para scaled={sc}: {exc}"
                    ) from exc
            alvo = caminho_saida(pasta, especie, k, sc)
            grava(derivado, especie, k, sc, alvo,
                  SourmashSignature, save_signatures)
            log("saida", f"{alvo.name}: {len(derivado)} hashes "
                         f"(de scaled={base_scaled})")
            gravadas += 1
            del derivado
        del fino

    log("fim", f"{gravadas} assinatura(s) derivada(s) sem tocar na rede")
    if sem_base:
        log("fim", f"ainda faltam {len(sem_base)}, que exigem ./kamces catalogs")
    return 0


def main() -> int:
    args = parse_args()
    try:
        return executa(args)
    except PipelineError as exc:
        print(f"ERROR [derivar] {exc}", file=sys.stderr, flush=True)
        return 1
    except KeyboardInterrupt:
        print("ERROR [derivar] interrompido", file=sys.stderr, flush=True)
        return 130
    except Exception as exc:
        print(f"ERROR [inesperado] {type(exc).__name__}: {exc}",
              file=sys.stderr, flush=True)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
