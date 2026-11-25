
"""
Build one sourmash signature per Saccharum species, k-mer size, and scaled value.

This script replaces the old bash + manysketch workflow with a direct Python
API workflow. It does not write temporary FASTQ files or manysketch CSV files:
each FASTQ.GZ is streamed, decompressed in memory, and fed directly into
``sourmash.MinHash`` objects.

Output filenames follow the requested pattern:

    species_k_scaledN.sig

For example:

    officinarum_31_scaled500.sig

With the default four species and k values 7, 19, and 31, each scaled value
produces 12 final ``.sig`` files.

UM ESBOCO POR k, NAO UM POR (k, scaled)
---------------------------------------
Um sketch MinHash com ``scaled=N`` guarda exatamente os hashes menores que
``MAX_HASH / N``. Logo o subconjunto de um sketch scaled=50 abaixo de
``MAX_HASH / 200`` E, hash a hash, o sketch scaled=200 do mesmo material: nao e
uma aproximacao, e o mesmo conjunto. Por isso este script esboca UM MinHash por
k, no menor scaled que aquele k precisa, e deriva os scaled maiores na hora de
gravar com ``minhash.downsample()``. Com 4 valores de k e 5 de scaled isso
troca 20 sketches por especie por 4, cortando na mesma proporcao a memoria e o
custo de ``add_sequence`` por read.
"""

from __future__ import annotations

import argparse
import re
import base64
import csv
import gzip
import io
import http.client
import os
import sys
import time
import urllib.error
import urllib.request
import zlib
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator


DEFAULT_BASE_URL = "https://labbces.cena.usp.br/sra_datasets"
DEFAULT_K_VALUES = (7, 19, 31)
DEFAULT_SPECIES = ("officinarum", "robustum", "barberi", "spontaneum")


SAMPLES_BY_SPECIES: dict[str, list[str]] = {
    "officinarum": [
        "SRR32744622",
        "SRR32744623",
        "SRR32744568",
        "SRR32744569",
        "SRR32744502",
        "SRR32744503",
        "SRR32744402",
        "SRR32744403",
        "SRR32743801",
        "SRR32743801",
        "SRR32740712",
        "SRR32740713",
        "SRR32740695",
        "SRR32740696",
        "SRR32673054",
        "SRR32636969",
        "SRR32634002",
        "SRR32633743",
        "SRR32632985",
        "SRR32632781",
        "SRR32632778",
        "SRR32632685",
        "SRR13165725",
        "SRR13165728",
    ],
    "spontaneum": [
        "SRR32744254",
        "SRR32744255",
        "SRR32744256",
        "SRR32744241",
        "SRR32744242",
        "SRR32743804",
        "SRR32743805",
        "SRR12935194",
    ],
    "barberi": [
        "SRR12929232",
        "SRR32637094",
        "SRR32745130",
        "SRR32745131",
        "SRR32745132",
        "SRR32745133",
        "SRR32745134",
        "SRR32745135",
        "SRR32744643",
        "SRR32744644",
        "SRR32744645",
        "SRR32744570",
        "SRR32744571",
        "SRR32744572",
        "SRR32744526",
        "SRR32744527",
        "SRR32744528",
        "SRR32744504",
        "SRR32744505",
        "SRR32744506",
        "SRR32744468",
        "SRR32744469",
        "SRR32744470",
        "SRR32673125",
        "SRR32637548",
        "SRR32637126",
    ],
    "robustum": [
        "SRR12934169",
        "SRR32763979",
        "SRR32763980",
        "SRR32744547",
        "SRR32744548",
        "SRR32744463",
        "SRR32744464",
        "SRR32744347",
        "SRR32744348",
        "SRR32744339",
        "SRR32744340",
        "SRR32744250",
        "SRR32744251",
        "SRR32744013",
        "SRR32744014",
        "SRR32744016",
        "SRR32744015",
        "SRR32743592",
        "SRR32743593",
        "SRR32743551",
        "SRR32743552",
    ],
}


@dataclass(frozen=True)
class FastqInput:
    """One FASTQ source that will be included in a species sketch."""

    species: str
    sample: str
    mate: int
    source_type: str
    location: str


class PipelineError(RuntimeError):
    """Raised when the pipeline finds an expected, explainable problem."""


class RetomadaImpossivel(PipelineError):
    """O servidor nao aceitou continuar de onde paramos."""


# Tudo que uma conexao HTTP + gzip pode cuspir quando o stream morre no meio.
# EOFError e o que aconteceu de verdade ("Compressed file ended before the
# end-of-stream marker was reached") e NAO e subclasse de OSError - foi por
# isso que a primeira versao do retry deixou passar.
QUEDAS = (EOFError, zlib.error, http.client.HTTPException, OSError)


def parse_args() -> argparse.Namespace:
    """Parse command-line arguments for the sourmash API sketch workflow."""
    parser = argparse.ArgumentParser(
        description=(
            "Stream Saccharum FASTQ.GZ files and build one sourmash .sig per "
            "species, k-mer size, and scaled value."
        )
    )
    parser.add_argument(
        "--scaled",
        nargs="+",
        required=True,
        help="Scaled value(s), e.g. --scaled 500 or --scaled 100 500.",
    )
    parser.add_argument(
        "--ks",
        nargs="+",
        default=[str(value) for value in DEFAULT_K_VALUES],
        help="k-mer values. Default: 7 19 31.",
    )
    parser.add_argument(
        "--species",
        nargs="+",
        default=list(DEFAULT_SPECIES),
        help="Species to process. Default: officinarum robustum barberi spontaneum.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("catalogs"),
        help="Directory where final .sig files will be written.",
    )
    parser.add_argument(
        "--input-dir",
        type=Path,
        default=None,
        help=(
            "Optional local FASTQ directory. If SAMPLE_1.fastq.gz and "
            "SAMPLE_2.fastq.gz exist there, they are used instead of HTTP."
        ),
    )
    parser.add_argument(
        "--base-url",
        default=DEFAULT_BASE_URL,
        help="Base URL used when a FASTQ is not available in --input-dir.",
    )
    parser.add_argument(
        "--username",
        default=os.environ.get("SRA_USER", "srruser"),
        help="HTTP basic-auth username. Can also be set with SRA_USER.",
    )
    parser.add_argument(
        "--password",
        default=os.environ.get("SRA_PASSWORD"),
        help="HTTP basic-auth password. Prefer setting SRA_PASSWORD in the job script.",
    )
    parser.add_argument(
        "--timeout",
        type=int,
        default=120,
        help="HTTP timeout in seconds for each remote FASTQ request.",
    )
    parser.add_argument(
        "--no-remote",
        action="store_true",
        help="Fail if a FASTQ is missing from --input-dir instead of streaming from HTTP.",
    )
    parser.add_argument(
        "--duplicate-policy",
        choices=("skip", "keep", "error"),
        default="skip",
        help=(
            "How to handle duplicate SRR IDs inside a species list. Default: "
            "skip duplicate occurrences and log a warning."
        ),
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=42,
        help="sourmash hash seed. Default: 42.",
    )
    parser.add_argument(
        "--no-abund",
        action="store_true",
        help="Disable abundance tracking. By default this matches ',abund,dna'.",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Refaz combinacoes que ja existem. Sem isto, cada (k, "
             "scaled) ja gravado e pulado ANTES de qualquer download.",
    )
    parser.add_argument(
        "--sem-derivar",
        action="store_true",
        help=(
            "Esboca cada (k, scaled) no seu proprio MinHash, sem derivar "
            "nenhum por downsample. O resultado e IDENTICO ao padrao (a "
            "documentacao do sourmash garante, e ./kamces derivar --validar "
            "confere nos seus dados), mas custa um sketch por combinacao na "
            "memoria em vez de um por k. Use se a sua metodologia exigir que "
            "cada assinatura tenha saido de uma passada propria."
        ),
    )
    parser.add_argument(
        "--tentativas",
        type=int,
        default=4,
        help=(
            "Orcamento de aberturas por FASTQ (1 inicial + N-1 reconexoes). "
            "A reconexao normal e por Range: continua no byte exato, sem "
            "perder nem repetir read. Padrao: 4."
        ),
    )
    parser.add_argument(
        "--grupo",
        type=int,
        default=0,
        help=(
            "Processa apenas uma FATIA das amostras da especie (1..--de). As "
            "amostras sao repartidas em rodizio, entao as fatias ficam do "
            "mesmo tamanho. Cada fatia grava um .sig proprio, que o "
            "o merge depois une - e exatamente o modelo do "
            "manysketch + sig merge, so que paralelo na fila."
        ),
    )
    parser.add_argument(
        "--de",
        type=int,
        default=0,
        help="Em quantas fatias a lista de amostras foi dividida.",
    )
    parser.add_argument(
        "--rotulo",
        default="",
        help=(
            "Sufixo no nome do arquivo de saida: {especie}{rotulo}_{k}_"
            "scaled{N}.sig. O driver usa isto para separar as fatias."
        ),
    )
    parser.add_argument(
        "--lote",
        type=int,
        default=1000,
        help=(
            "Quantos reads juntar antes de chamar add_sequence. Os reads sao "
            "emendados com 'N': todo k-mer que atravessa a emenda contem um N "
            "e e descartado, entao o sketch e IDENTICO ao read a read - com "
            "mil vezes menos travessias Python->Rust. Use 1 para desligar. "
            "Padrao: 1000."
        ),
    )
    parser.add_argument(
        "--sem-estagio",
        action="store_true",
        help=(
            "Nao mantem um sketch temporario por arquivo. Economiza a memoria "
            "de um arquivo, mas se um servidor recusar Range nao havera como "
            "reiniciar o arquivo sem contar reads duas vezes, e o job aborta."
        ),
    )
    parser.add_argument(
        "--espera",
        type=int,
        default=15,
        help="Segundos entre tentativas de um mesmo FASTQ. Padrao: 15.",
    )
    parser.add_argument(
        "--print-plan",
        action="store_true",
        help="Print the in-memory singlesketch input plan as CSV and exit.",
    )
    parser.add_argument(
        "--log-every-reads",
        type=int,
        default=1_000_000,
        help="Progress log interval per species. Use 0 to disable.",
    )
    return parser.parse_args()


def log(stage: str, message: str) -> None:
    """Write cluster-friendly status messages to stderr."""
    print(f"INFO [{stage}] {message}", file=sys.stderr, flush=True)


def parse_int_list(raw_values: list[str], label: str) -> list[int]:
    """Parse space-separated and comma-separated positive integer lists."""
    parsed: list[int] = []
    seen: set[int] = set()

    for raw_value in raw_values:
        # Aceita "7 19 31", "7,19,31" e as duas formas misturadas. Antes so
        # dividia por virgula, entao um --ks "$KS" com aspas chegava como um
        # token so e morria com "non-integer value: 7 19 31" - um erro que
        # aponta para o valor, quando o problema estava nas aspas.
        for token in re.split(r"[,\s]+", raw_value):
            token = token.strip()
            if not token:
                continue
            try:
                value = int(token)
            except ValueError as exc:
                raise PipelineError(f"{label} contains a non-integer value: {token}") from exc
            if value <= 0:
                raise PipelineError(f"{label} values must be > 0: {value}")
            if value not in seen:
                parsed.append(value)
                seen.add(value)

    if not parsed:
        raise PipelineError(f"At least one {label} value must be provided.")
    return parsed


def normalize_species(raw_species: list[str]) -> list[str]:
    """Validate species names and preserve the requested order."""
    species = []
    seen = set()
    # Mesma historia do --ks: um --species "$SPECIES" com aspas chega como um
    # token so e morria com "Unknown species 'officinarum spontaneum'".
    for bruto in raw_species:
      for raw_name in re.split(r"[,\s]+", bruto):
        name = raw_name.strip().lower()
        if not name:
            continue
        if name not in SAMPLES_BY_SPECIES:
            valid = ", ".join(sorted(SAMPLES_BY_SPECIES))
            raise PipelineError(f"Unknown species '{raw_name}'. Valid values: {valid}")
        if name not in seen:
            species.append(name)
            seen.add(name)

    if not species:
        raise PipelineError("At least one species must be provided.")
    return species


def fatia_de_amostras(amostras: list[str], grupo: int, de: int) -> list[str]:
    """Rodizio: a fatia i leva as amostras i, i+de, i+2*de...

    Rodizio e nao blocos porque as amostras nao tem o mesmo tamanho e nem a
    mesma ordem de profundidade; repartir alternado deixa as fatias parecidas
    sem precisar saber o tamanho de nada de antemao.
    """
    if not de:
        return amostras
    return amostras[grupo - 1::de]


def samples_for_species(species: str, duplicate_policy: str) -> list[str]:
    """Return samples for one species, handling duplicate SRR IDs explicitly."""
    samples = SAMPLES_BY_SPECIES[species]
    if duplicate_policy == "keep":
        return list(samples)

    deduplicated: list[str] = []
    seen: set[str] = set()
    duplicates: list[str] = []
    for sample in samples:
        if sample in seen:
            duplicates.append(sample)
            continue
        deduplicated.append(sample)
        seen.add(sample)

    if duplicates and duplicate_policy == "error":
        duplicate_text = ", ".join(sorted(set(duplicates)))
        raise PipelineError(
            f"Duplicate sample(s) found for {species}: {duplicate_text}. "
            "Use --duplicate-policy skip or keep to continue."
        )

    if duplicates:
        duplicate_text = ", ".join(sorted(set(duplicates)))
        log("samples", f"{species}: skipped duplicate sample(s): {duplicate_text}")

    return deduplicated


def fastq_filename(sample: str, mate: int) -> str:
    """Build the expected paired FASTQ filename for one sample."""
    return f"{sample}_{mate}.fastq.gz"


def remote_url(base_url: str, filename: str) -> str:
    """Join the dataset base URL and FASTQ filename."""
    return base_url.rstrip("/") + "/" + filename


def build_fastq_plan(
    species_names: list[str],
    input_dir: Path | None,
    base_url: str,
    no_remote: bool,
    duplicate_policy: str,
    grupo: int = 0,
    de: int = 0,
) -> list[FastqInput]:
    """Build the list of FASTQ inputs that replaces the manysketch CSV."""
    plan: list[FastqInput] = []

    for species in species_names:
        todas = samples_for_species(species, duplicate_policy)
        escolhidas = fatia_de_amostras(todas, grupo, de)
        if de:
            log("fatia", f"{species}: fatia {grupo}/{de} leva "
                         f"{len(escolhidas)} de {len(todas)} acesso(s): "
                         f"{' '.join(escolhidas)}")
        for sample in escolhidas:
            for mate in (1, 2):
                filename = fastq_filename(sample, mate)
                local_path = input_dir / filename if input_dir else None

                if local_path is not None and local_path.exists():
                    plan.append(
                        FastqInput(
                            species=species,
                            sample=sample,
                            mate=mate,
                            source_type="local",
                            location=str(local_path),
                        )
                    )
                    continue

                if no_remote:
                    raise PipelineError(
                        f"Missing local FASTQ for {species}/{sample}: {filename}"
                    )

                plan.append(
                    FastqInput(
                        species=species,
                        sample=sample,
                        mate=mate,
                        source_type="remote",
                        location=remote_url(base_url, filename),
                    )
                )

    return plan


def print_plan(plan: list[FastqInput]) -> None:
    """Print the planned singlesketch input files as CSV."""
    fieldnames = ["species", "sample", "mate", "source_type", "location"]
    writer = csv.DictWriter(sys.stdout, fieldnames=fieldnames)
    writer.writeheader()
    for item in plan:
        writer.writerow(
            {
                "species": item.species,
                "sample": item.sample,
                "mate": item.mate,
                "source_type": item.source_type,
                "location": item.location,
            }
        )


def validate_args(args: argparse.Namespace) -> tuple[list[str], list[int], list[int]]:
    """Validate CLI arguments before sketching starts."""
    scaled_values = parse_int_list(args.scaled, "--scaled")
    k_values = parse_int_list(args.ks, "--ks")
    species_names = normalize_species(args.species)

    if args.timeout <= 0:
        raise PipelineError("--timeout must be > 0")
    if args.log_every_reads < 0:
        raise PipelineError("--log-every-reads must be >= 0")
    if args.tentativas < 1:
        raise PipelineError("--tentativas must be >= 1")
    if args.espera < 0:
        raise PipelineError("--espera must be >= 0")
    if args.lote < 1:
        raise PipelineError("--lote must be >= 1")
    if bool(args.grupo) != bool(args.de):
        raise PipelineError("--grupo e --de andam juntos: informe os dois.")
    if args.de and not (1 <= args.grupo <= args.de):
        raise PipelineError(
            f"--grupo deve estar entre 1 e --de ({args.de}); veio {args.grupo}")
    if args.input_dir is not None and not args.input_dir.exists():
        raise PipelineError(f"--input-dir does not exist: {args.input_dir}")
    if args.input_dir is not None and not args.input_dir.is_dir():
        raise PipelineError(f"--input-dir is not a directory: {args.input_dir}")

    return species_names, k_values, scaled_values


def import_sourmash_api():
    """Import sourmash API objects with a useful cluster error message."""
    try:
        import sourmash
        from sourmash import SourmashSignature, save_signatures
    except ImportError as exc:
        raise PipelineError(
            "sourmash is required. Load it on the cluster with 'module load "
            "sourmash' or install it in the active Python environment."
        ) from exc

    return sourmash, SourmashSignature, save_signatures


def auth_header(username: str | None, password: str | None) -> str | None:
    """Build a Basic Auth header without printing the password anywhere."""
    if not username and not password:
        return None
    if username and password:
        token = base64.b64encode(f"{username}:{password}".encode("utf-8")).decode("ascii")
        return f"Basic {token}"
    raise PipelineError(
        "Remote downloads need both --username and --password. Prefer exporting "
        "SRA_PASSWORD in the job script instead of hardcoding it."
    )


class LeitorRemotoRetomavel:
    """FASTQ.GZ lido por HTTP que sobrevive a conexao caindo no meio.

    O PROBLEMA. Um gzip nao pode ser lido do meio: o descompressor tem estado.
    Entao, quando o corpo da resposta morre aos 8 milhoes de reads, a saida
    obvia e recomecar o arquivo do zero - jogando fora horas.

    A SAIDA. O estado que nao pode ser recriado e o do descompressor, e ele
    esta AQUI, no nosso processo, intacto. O que se perdeu foi so o cano. Entao
    contamos quantos bytes COMPRIMIDOS ja entraram no descompressor e pedimos
    ao servidor, com `Range: bytes=N-`, exatamente os bytes seguintes. Eles
    entram no MESMO objeto zlib e o fluxo descomprimido continua como se nada
    tivesse acontecido: nem um read perdido, nem um read repetido.

    Se o servidor nao responder 206 a esse pedido, nao da para retomar e o
    leitor diz isso na cara (RetomadaImpossivel) em vez de devolver dados
    silenciosamente errados.
    """

    BLOCO = 1 << 20          # 1 MiB de bytes comprimidos por leitura

    def __init__(self, url: str, auth: str | None, timeout: int,
                 tentativas: int, espera: int, rotulo: str):
        self.url = url
        self.auth = auth
        self.timeout = timeout
        self.tentativas = max(0, tentativas - 1)   # reconexoes permitidas
        self.espera = espera
        self.rotulo = rotulo

        self._pos = 0                              # bytes comprimidos consumidos
        self._dec = zlib.decompressobj(31)         # 31 = cabecalho gzip
        self._buf = bytearray()
        self._resposta = None
        self._fim = False
        self._reconexoes = 0          # seguidas, sem progresso no meio
        self._reconexoes_total = 0
        self._pos_ultima_queda = -1
        self._abrir(0)

    # -- conexao ------------------------------------------------------------
    def _abrir(self, inicio: int) -> None:
        pedido = urllib.request.Request(self.url)
        if self.auth is not None:
            pedido.add_header("Authorization", self.auth)
        if inicio:
            pedido.add_header("Range", f"bytes={inicio}-")
        try:
            resposta = urllib.request.urlopen(pedido, timeout=self.timeout)
        except urllib.error.HTTPError as exc:
            if inicio and exc.code == 416:
                # Pedimos a partir do fim do arquivo: nao havia mais nada.
                self._fim = True
                self._resposta = None
                return
            raise PipelineError(
                f"HTTP {exc.code} {exc.reason} em {self.url}") from exc
        except urllib.error.URLError as exc:
            raise PipelineError(f"Nao consegui abrir {self.url}: {exc}") from exc

        if inicio:
            codigo = getattr(resposta, "status", None) or resposta.getcode()
            if codigo != 206:
                resposta.close()
                raise RetomadaImpossivel(
                    f"{self.rotulo}: o servidor respondeu {codigo} a um pedido "
                    "Range (esperado 206). Sem retomada por byte neste servidor."
                )
        self._resposta = resposta

    def _quebrou(self, exc: BaseException) -> None:
        if self._resposta is not None:
            try:
                self._resposta.close()
            except Exception:
                pass
        self._resposta = None

        # O orcamento e de quedas SEGUIDAS, nao de quedas na vida do arquivo.
        # Num FASTQ de 1 GB que cai a cada 250 MB, tres quedas ao longo de
        # horas nao sao um servidor quebrado - sao um arquivo grande. O que
        # significa desistir e cair no MESMO ponto repetidamente, sem avancar
        # um byte. Por isso o contador zera quando o stream progride.
        if self._pos > self._pos_ultima_queda:
            self._reconexoes = 0
        self._pos_ultima_queda = self._pos
        self._reconexoes += 1
        self._reconexoes_total += 1

        if self._reconexoes > self.tentativas:
            raise PipelineError(
                f"{self.rotulo}: a conexao caiu {self._reconexoes}x seguidas "
                f"no mesmo ponto ({self._pos} bytes comprimidos), sem avancar. "
                f"Total de quedas neste arquivo: {self._reconexoes_total}. "
                f"Ultima causa: {exc}"
            ) from exc
        log("retry", f"{self.rotulo}: stream caiu aos {self._pos} bytes "
                     f"comprimidos ({type(exc).__name__}: {exc}); retomando "
                     f"por Range (queda {self._reconexoes_total} do arquivo, "
                     f"{self._reconexoes}/{self.tentativas} sem progresso)")
        if self.espera:
            time.sleep(self.espera)

    # -- leitura ------------------------------------------------------------
    def _encher(self) -> bytes:
        """Devolve o proximo pedaco descomprimido, ou b'' no fim do arquivo."""
        while True:
            if self._fim:
                return b""
            if self._resposta is None:
                self._abrir(self._pos)
                continue
            try:
                bloco = self._resposta.read(self.BLOCO)
            except QUEDAS as exc:
                self._quebrou(exc)
                continue

            if not bloco:
                if self._dec.eof:
                    self._fim = True
                    return b""
                # Corpo acabou mas o gzip nao: foi truncado.
                self._quebrou(EOFError(
                    "corpo da resposta terminou antes do fim do gzip"))
                continue

            try:
                saida = self._dec.decompress(bloco)
            except zlib.error as exc:
                raise PipelineError(
                    f"{self.rotulo}: gzip corrompido aos {self._pos} bytes: {exc}"
                ) from exc
            self._pos += len(bloco)
            if saida:
                return saida

    def readline(self) -> str:
        while True:
            corte = self._buf.find(b"\n")
            if corte >= 0:
                linha = bytes(self._buf[:corte + 1])
                del self._buf[:corte + 1]
                return linha.decode("utf-8", "replace")
            novo = self._encher()
            if not novo:
                if self._buf:
                    linha = bytes(self._buf)
                    self._buf.clear()
                    return linha.decode("utf-8", "replace")
                return ""
            self._buf.extend(novo)

    def close(self) -> None:
        if self._resposta is not None:
            try:
                self._resposta.close()
            except Exception:
                pass
            self._resposta = None

    @property
    def bytes_comprimidos(self) -> int:
        return self._pos

    @property
    def reconexoes(self) -> int:
        return self._reconexoes_total


@contextmanager
def open_fastq_text(input_item: FastqInput, auth: str | None, timeout: int,
                    tentativas: int = 1, espera: int = 0):
    """Open a local or remote gzipped FASTQ as a text stream."""
    if input_item.source_type == "local":
        try:
            with gzip.open(input_item.location, "rt", encoding="utf-8") as handle:
                yield handle
        except OSError as exc:
            raise PipelineError(f"Could not open local FASTQ {input_item.location}: {exc}") from exc
        return

    rotulo = f"{input_item.species}/{input_item.sample}_{input_item.mate}"
    leitor = LeitorRemotoRetomavel(
        url=input_item.location, auth=auth, timeout=timeout,
        tentativas=tentativas, espera=espera, rotulo=rotulo)
    try:
        yield leitor
    finally:
        leitor.close()


def iter_fastq_sequences(handle, source_name: str) -> Iterator[str]:
    """
    Yield sequences from a standard four-line FASTQ stream.

    SRA FASTQs follow this layout. If the file is truncated or malformed, the
    error message includes the source and record number for cluster logs.
    """
    record_number = 0
    while True:
        header = handle.readline()
        if not header:
            break

        sequence = handle.readline()
        plus = handle.readline()
        quality = handle.readline()
        record_number += 1

        if not sequence or not plus or not quality:
            raise PipelineError(
                f"Truncated FASTQ record {record_number} in {source_name}."
            )
        if not header.startswith("@"):
            raise PipelineError(
                f"Malformed FASTQ record {record_number} in {source_name}: "
                "header line does not start with '@'."
            )
        if not plus.startswith("+"):
            raise PipelineError(
                f"Malformed FASTQ record {record_number} in {source_name}: "
                "separator line does not start with '+'."
            )

        clean_sequence = sequence.strip().upper()
        clean_quality = quality.strip()
        if len(clean_sequence) != len(clean_quality):
            raise PipelineError(
                f"Malformed FASTQ record {record_number} in {source_name}: "
                "sequence and quality lengths differ."
            )

        yield clean_sequence


def escolher_bases_por_combinacao(faltantes: list[tuple[int, int]]):
    """Modo --sem-derivar: uma chave por (k, scaled), nada e derivado.

    A chave do dicionario deixa de ser o k e passa a ser o par. Todo o resto
    do fluxo (add_sequence em cima de minhashes.values(), gravacao) continua
    igual, porque nunca dependeu do formato da chave.
    """
    return {(k, sc): sc for k, sc in faltantes}


def escolher_bases(faltantes: list[tuple[int, int]]) -> dict[int, int]:
    """Para cada k, o MENOR scaled que ainda falta.

    Esse e o unico sketch que precisa ser construido lendo os FASTQ: todos os
    scaled maiores daquele k saem dele por downsample, sem reler nada.
    """
    bases: dict[int, int] = {}
    for k, scaled in faltantes:
        if k not in bases or scaled < bases[k]:
            bases[k] = scaled
    return bases


def ksize_de(chave) -> int:
    """A chave e o k (modo padrao) ou o par (k, scaled) (modo --sem-derivar)."""
    return chave[0] if isinstance(chave, tuple) else chave


def make_minhashes(sourmash, bases, seed: int, abund: bool):
    """Cria os sketches que serao alimentados pela leitura dos FASTQ.

    No modo padrao ``bases`` e {k: scaled_mais_fino} e sai um MinHash por k.
    Com --sem-derivar e {(k, scaled): scaled} e sai um por combinacao. Nos
    dois casos cada read passa por todos os sketches deste dicionario.

    Antes esta funcao sempre criava o produto cartesiano k x scaled: com 4 k e
    5 scaled eram 20 chamadas de ``add_sequence`` por read e 20 sketches vivos
    na memoria, sendo 16 deles subconjuntos exatos dos outros 4.
    """
    return {
        chave: sourmash.MinHash(
            n=0,
            ksize=ksize_de(chave),
            scaled=scaled,
            track_abundance=abund,
            seed=seed,
        )
        for chave, scaled in sorted(bases.items(), key=lambda kv: (
            ksize_de(kv[0]), kv[1]))
    }


def derivar_para_scaled(minhash, scaled: int):
    """Deriva o sketch de um scaled mais grosso a partir do sketch base.

    Identidade, nao aproximacao: downsample so descarta os hashes acima do novo
    limiar, que e precisamente o que um sketch daquele scaled nunca teria
    guardado.
    """
    atual = int(getattr(minhash, "scaled", 0) or 0)
    if atual == scaled:
        return minhash
    if atual > scaled:
        raise PipelineError(
            f"Nao da para subir de scaled={atual} para scaled={scaled}: o "
            "sketch base precisa ser o mais fino de todos."
        )
    try:
        return minhash.downsample(scaled=scaled)
    except Exception as exc:
        raise PipelineError(
            f"Falha ao derivar scaled={scaled} a partir de scaled={atual}: {exc}"
        ) from exc


def add_sequence_to_all_minhashes(sequence: str, minhashes) -> None:
    """Add one read sequence to every active MinHash sketch."""
    for minhash in minhashes.values():
        minhash.add_sequence(sequence, force=True)


def fundir_minhash(destino, origem) -> None:
    """Soma, no lugar, um sketch temporario ao sketch acumulado da especie."""
    if not hasattr(destino, "merge"):
        raise PipelineError(
            "Esta versao do sourmash nao expoe MinHash.merge(); rode com "
            "--tentativas 1 para escrever direto no sketch da especie."
        )
    try:
        destino.merge(origem)
    except Exception as exc:
        raise PipelineError(f"Falha ao fundir sketches: {exc}") from exc


def esbocar_arquivo(
    input_item: FastqInput,
    destino,
    sourmash,
    args: argparse.Namespace,
    auth: str | None,
    contador,
    species: str,
) -> int:
    """Le UM FASTQ direto da rede (nada vai para disco) e o soma a ``destino``.

    Este e o ponto em que o KaMcEs difere do script antigo: nao existe wget,
    nao existe pasta temporaria e nao existe .fastq.gz em disco. O corpo da
    resposta HTTP e descomprimido em memoria, read a read, e cada read some
    depois de entrar nos sketches. O pico de disco e zero e o pico de memoria
    e o tamanho dos sketches, nao o do arquivo.

    O preco de nao ter o arquivo em disco e nao poder recomeçar do meio se a
    conexao cair. Por isso, com ``--tentativas > 1``, o arquivo e esbocado num
    sketch PROPRIO e so e fundido ao da especie quando chega ao fim: uma queda
    joga fora o trabalho daquele arquivo, nunca conta reads repetidas.
    """
    rotulo = f"{input_item.species}/{input_item.sample}_{input_item.mate}"
    ultima_falha: Exception | None = None

    for tentativa in range(1, args.tentativas + 1):
        sufixo = "" if tentativa == 1 else f" (tentativa {tentativa}/{args.tentativas})"
        log("stream", f"opening {rotulo} from {input_item.source_type}: "
                      f"{input_item.location}{sufixo}")

        if not args.sem_estagio:
            alvo = {
                chave: sourmash.MinHash(
                    n=0, ksize=ksize_de(chave),
                    scaled=int(getattr(mh, "scaled", 0) or 0),
                    track_abundance=not args.no_abund,
                    seed=args.seed,
                )
                for chave, mh in destino.items()
            }
        else:
            alvo = destino

        lidas = 0
        acumulado: list[str] = []

        def descarrega() -> None:
            """Manda o lote acumulado de uma vez so.

            'N'.join e o truque: com force=True o sourmash descarta qualquer
            k-mer que contenha um caractere invalido, e todo k-mer que cruza a
            emenda entre dois reads contem o N. O conjunto de k-mers vistos e
            exatamente o mesmo de somar read a read - verificado para k 7/19/
            31/50, scaled 50/500 e lotes de 10, 250 e 1500.
            """
            if acumulado:
                add_sequence_to_all_minhashes("N".join(acumulado), alvo)
                acumulado.clear()

        try:
            with open_fastq_text(input_item, auth=auth, timeout=args.timeout,
                                 tentativas=args.tentativas,
                                 espera=args.espera) as handle:
                for sequence in iter_fastq_sequences(handle, input_item.location):
                    acumulado.append(sequence)
                    if len(acumulado) >= args.lote:
                        descarrega()
                    lidas += 1
                    contador[0] += 1
                    if args.log_every_reads and contador[0] % args.log_every_reads == 0:
                        log("progress", f"{species}: processed {contador[0]} reads "
                                        f"[{resumo_hashes(alvo)} neste arquivo]"
                            if alvo is not destino else
                            f"{species}: processed {contador[0]} reads "
                            f"[{resumo_hashes(alvo)}]")
                descarrega()
        except (PipelineError,) + QUEDAS as exc:
            ultima_falha = exc
            contador[0] -= lidas if alvo is not destino else 0
            if alvo is destino:
                raise PipelineError(
                    f"{rotulo} caiu depois de {lidas} reads e o sketch da "
                    f"especie ja foi tocado: com --sem-estagio nao da para "
                    f"reiniciar o arquivo sem contar reads duas vezes. "
                    f"Causa: {exc}"
                ) from exc
            del alvo
            if tentativa < args.tentativas:
                log("retry", f"{rotulo} caiu depois de {lidas} reads: {exc}")
                if args.espera:
                    time.sleep(args.espera)
                continue
            raise PipelineError(
                f"{rotulo} falhou em {args.tentativas} tentativa(s). "
                f"Ultima causa: {exc}"
            ) from exc

        if lidas == 0:
            raise PipelineError(f"No reads found in {input_item.location}")

        if alvo is not destino:
            for k, mh in alvo.items():
                fundir_minhash(destino[k], mh)
            del alvo

        reconexoes = getattr(handle, "reconexoes", 0)
        nota = f" ({reconexoes} reconexao(oes) por Range)" if reconexoes else ""
        log("stream", f"{rotulo}: processed {lidas} reads{nota}")
        return lidas

    raise PipelineError(f"{rotulo}: nenhuma tentativa concluida ({ultima_falha})")


def resumo_hashes(minhashes) -> str:
    """Quantos hashes cada sketch base ja acumulou (diagnostico de memoria)."""
    partes = []
    for chave, mh in sorted(minhashes.items(), key=lambda kv: (
            ksize_de(kv[0]), int(getattr(kv[1], "scaled", 0) or 0))):
        rotulo = (f"k{chave[0]}/sc{chave[1]}" if isinstance(chave, tuple)
                  else f"k{chave}")
        partes.append(f"{rotulo}={len(mh)}")
    return " ".join(partes)


def output_path(output_dir: Path, species: str, ksize: int, scaled: int,
                rotulo: str = "") -> Path:
    """Build the final output signature path.

    KaMcEs: o sufixo e `_scaled<N>`, e nao `_s<N>`. O estagio de sliding procura
    a referencia por `{especie}_{k}_scaled{N}.sig` (build_reference_candidates)
    e enumera esse mesmo padrao nas mensagens de erro; com `_s<N>` a referencia
    nunca era encontrada.
    """
    return output_dir / f"{species}{rotulo}_{ksize}_scaled{scaled}.sig"


def save_species_signatures(
    minhashes,
    combinacoes: list[tuple[int, int]],
    species: str,
    output_dir: Path,
    force: bool,
    SourmashSignature,
    save_signatures,
    rotulo: str = "",
) -> list[Path]:
    """Save one .sig per species/k/scaled combination.

    ``minhashes`` traz um sketch por k (o mais fino). Cada combinacao pedida em
    ``combinacoes`` e derivada dele por downsample na hora de gravar.
    """
    output_dir.mkdir(parents=True, exist_ok=True)
    written_paths: list[Path] = []

    for ksize, scaled in sorted(combinacoes):
        # Modo padrao: a chave e o k e o sketch e derivado. Com --sem-derivar
        # a chave e o par e o sketch ja esta no scaled certo - derivar_para_
        # scaled vira identidade e nao toca em nada.
        base = minhashes.get((ksize, scaled), minhashes.get(ksize))
        if base is None:
            log("skip", f"{species}: sem sketch base para k={ksize}, pulando scaled={scaled}")
            continue
        minhash = derivar_para_scaled(base, scaled)
        path = output_path(output_dir, species, ksize, scaled, rotulo)
        if path.exists() and not force:
            # Rede de seguranca: o filtro em combinacoes_faltantes ja deveria
            # ter tirado esta combinacao. Se chegou aqui, e melhor pular do que
            # abortar depois de todo o trabalho de rede e CPU.
            log("skip", f"{path.name} ja existe, mantendo (use --force para refazer)")
            continue

        signature_name = f"{species}{rotulo}_k{ksize}_s{scaled}"
        signature = SourmashSignature(minhash, name=signature_name, filename=str(path))

        # Grava num temporario e so entao promove. Duas razoes: um job morto no
        # meio da escrita nao deixa um .sig truncado com cara de bom, e duas
        # tarefas do array que por engano mirem o mesmo arquivo nao produzem um
        # meio-termo dos dois - a ultima renomeacao vence, inteira.
        temporario = path.with_name(f"{path.name}.{os.getpid()}.parcial")
        try:
            with temporario.open("wt", encoding="utf-8") as handle:
                save_signatures([signature], handle)
            if temporario.stat().st_size == 0:
                raise PipelineError(f"Output signature was not written correctly: {path}")
            temporario.replace(path)
        except OSError as exc:
            temporario.unlink(missing_ok=True)
            raise PipelineError(f"Could not write output signature {path}: {exc}") from exc
        except BaseException:
            temporario.unlink(missing_ok=True)
            raise

        base_scaled = int(getattr(base, "scaled", 0) or 0)
        origem = "" if base_scaled == scaled else f" (derivado de scaled={base_scaled})"
        log("output", f"wrote {path} with {len(minhash)} hashes{origem}")
        written_paths.append(path)

    return written_paths


def combinacoes_faltantes(output_dir: Path, species: str, k_values, scaled_values,
                          force: bool, rotulo: str = ""):
    """Quais (k, scaled) ainda nao existem em disco.

    O QUE ISTO EVITA. A conferencia de existencia acontecia so na HORA DE
    GRAVAR, no fim de tudo, e como erro: acrescentar um k novo a lista fazia o
    job baixar todos os FASTQ, esboçar as doze combinacoes e so entao morrer
    com "Output already exists" na primeira que ja estava la - horas de rede e
    CPU jogadas fora, e nada gravado.

    Agora a pergunta e feita ANTES de abrir a primeira conexao. Se nao falta
    nada para uma especie, ela nao e nem baixada.
    """
    faltantes, existentes = [], []
    for k in k_values:
        for sc in scaled_values:
            caminho = output_path(output_dir, species, k, sc, rotulo)
            if caminho.exists() and caminho.stat().st_size > 0 and not force:
                existentes.append((k, sc))
            else:
                faltantes.append((k, sc))
    return faltantes, existentes


def sketch_species(
    species: str,
    species_inputs: list[FastqInput],
    sourmash,
    SourmashSignature,
    save_signatures,
    args: argparse.Namespace,
    k_values: list[int],
    scaled_values: list[int],
    auth: str | None,
) -> list[Path]:
    """Stream all reads for one species and write its final signatures."""
    faltantes, existentes = combinacoes_faltantes(
        args.output_dir, species, k_values, scaled_values, args.force,
        args.rotulo)
    if existentes:
        log("skip", "%s: %d combinacao(oes) ja em disco: %s"
            % (species, len(existentes),
               ", ".join("k%d/sc%d" % t for t in existentes)))
    if not faltantes:
        log("skip", "%s: nada a fazer - nenhum FASTQ sera baixado" % species)
        return []

    # Esboça SO o que falta: um k novo nao paga o custo dos que ja existem.
    ks_faltantes = sorted({k for k, _ in faltantes})
    scs_faltantes = sorted({sc for _, sc in faltantes})
    bases = (escolher_bases_por_combinacao(faltantes) if args.sem_derivar
             else escolher_bases(faltantes))
    log(
        "species",
        (
            f"{species}: {len(species_inputs)} FASTQ source(s), "
            f"{len(faltantes)} sketch(es) a gerar "
            f"(k={ks_faltantes} scaled={scs_faltantes})"
        ),
    )
    if args.sem_derivar:
        log("species",
            "%s: --sem-derivar, %d sketch(es) na memoria, um por combinacao, "
            "nada e derivado" % (species, len(bases)))
    else:
        log(
            "species",
            "%s: %d sketch(es) base na memoria, %d derivado(s) por downsample - %s"
            % (
                species,
                len(bases),
                len(faltantes) - len(bases),
                ", ".join(f"k{k} em scaled{sc}" for k, sc in sorted(bases.items())),
            ),
        )
    menor = min(bases.values())
    if menor <= 100:
        log(
            "memoria",
            "%s: scaled=%d guarda ~1 hash a cada %d k-mers distintos; com "
            "abundancia sao ~16 bytes por hash. Se o job morrer por memoria, "
            "rode os scaled finos em uma submissao separada dos grossos."
            % (species, menor, menor),
        )

    minhashes = make_minhashes(
        sourmash=sourmash,
        bases=bases,
        seed=args.seed,
        abund=not args.no_abund,
    )

    remotos = sum(1 for item in species_inputs if item.source_type == "remote")
    if remotos:
        log("stream", f"{species}: {remotos} FASTQ lido(s) direto da rede - "
                      "nada e gravado em disco em nenhum momento")

    contador = [0]
    for input_item in species_inputs:
        esbocar_arquivo(
            input_item=input_item,
            destino=minhashes,
            sourmash=sourmash,
            args=args,
            auth=auth,
            contador=contador,
            species=species,
        )
    total_reads = contador[0]

    log("species", f"{species}: processed {total_reads} total reads "
                   f"[{resumo_hashes(minhashes)}]")
    return save_species_signatures(
        minhashes=minhashes,
        combinacoes=faltantes,
        species=species,
        output_dir=args.output_dir,
        force=args.force,
        SourmashSignature=SourmashSignature,
        save_signatures=save_signatures,
        rotulo=args.rotulo,
    )


def group_plan_by_species(plan: list[FastqInput]) -> dict[str, list[FastqInput]]:
    """Group FASTQ sources so each species is sketched independently."""
    grouped: dict[str, list[FastqInput]] = {}
    for item in plan:
        grouped.setdefault(item.species, []).append(item)
    return grouped


def run_pipeline(args: argparse.Namespace) -> int:
    """Run the full singlesketch-equivalent workflow."""
    species_names, k_values, scaled_values = validate_args(args)
    plan = build_fastq_plan(
        species_names=species_names,
        input_dir=args.input_dir,
        base_url=args.base_url,
        no_remote=args.no_remote,
        duplicate_policy=args.duplicate_policy,
        grupo=args.grupo,
        de=args.de,
    )

    if args.print_plan:
        print_plan(plan)
        return 0

    sourmash, SourmashSignature, save_signatures = import_sourmash_api()
    auth = auth_header(args.username, args.password)
    plan_by_species = group_plan_by_species(plan)

    log(
        "start",
        (
            f"species={','.join(species_names)} ks={k_values} "
            f"scaled={scaled_values} output_dir={args.output_dir}"
        ),
    )
    log("start", f"abundance_tracking={not args.no_abund} seed={args.seed}")

    all_outputs: list[Path] = []
    for species in species_names:
        entradas = plan_by_species.get(species, [])
        if not entradas:
            # Fatia vazia: acontece quando --de e maior que o numero de acessos
            # da especie (spontaneum tem 8; com --de 12 sobram 4 fatias sem
            # nada). Nao e erro, e o merge sabe que essas fatias nao existem.
            if args.de:
                log("fatia", f"{species}: fatia {args.grupo}/{args.de} nao "
                             f"pegou nenhum acesso - nada a fazer")
                continue
            raise PipelineError(f"{species}: nenhum FASTQ no plano")
        all_outputs.extend(
            sketch_species(
                species=species,
                species_inputs=entradas,
                sourmash=sourmash,
                SourmashSignature=SourmashSignature,
                save_signatures=save_signatures,
                args=args,
                k_values=k_values,
                scaled_values=scaled_values,
                auth=auth,
            )
        )

    log("done", f"wrote {len(all_outputs)} signature file(s)")
    return 0


def main() -> int:
    """CLI entrypoint with explicit error reporting for .o/.e files."""
    args = parse_args()
    try:
        return run_pipeline(args)
    except PipelineError as exc:
        print(f"ERROR [pipeline] {exc}", file=sys.stderr, flush=True)
        return 1
    except KeyboardInterrupt:
        print("ERROR [pipeline] interrupted by user or scheduler", file=sys.stderr, flush=True)
        return 130
    except Exception as exc:
        print(f"ERROR [unexpected] {type(exc).__name__}: {exc}", file=sys.stderr, flush=True)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
