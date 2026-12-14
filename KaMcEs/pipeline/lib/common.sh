# =============================================================================
# lib/common.sh - carregado por todo estagio do KaMcEs.
#
# Faz, nesta ordem, o que precisa ser feito nesta ordem:
#   1. localiza e carrega o config.sh
#   2. carrega os modulos ANTES do 'set -u' (a funcao 'module' referencia
#      variaveis possivelmente indefinidas) e antes do PYTHONPATH (o modulo de
#      Python pode redefinir PYTHONPATH e engolir o py_pkgs)
#   3. limita o paralelismo do Arrow
# =============================================================================

# --- 1. config ---------------------------------------------------------------
_kamces_find_config() {
    local candidates=(
        "${CONFIG_FILE:-}"
        "${SGE_O_WORKDIR:-}/config.sh"
        "${KAMCES_DIR:-}/config.sh"
        "$(dirname "${BASH_SOURCE[0]}")/../config.sh"
        "./config.sh"
    )
    local c
    for c in "${candidates[@]}"; do
        [ -n "$c" ] && [ -f "$c" ] && { echo "$c"; return 0; }
    done
    return 1
}

KAMCES_CONFIG="$(_kamces_find_config || true)"
if [ -n "$KAMCES_CONFIG" ]; then
    # shellcheck disable=SC1090
    . "$KAMCES_CONFIG"
else
    echo "KaMcEs: config.sh nao encontrado." >&2
    echo "  cp config.sh.exemplo config.sh   e ajuste os caminhos." >&2
    echo "  (o config.sh NAO vem no zip de proposito: um 'unzip -o' por cima" >&2
    echo "   da pasta apagaria os seus valores pelos de exemplo)" >&2
    exit 1
fi

KAMCES_DIR="${KAMCES_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
STAGES="$KAMCES_DIR/stages"

# MANIFEST_DIR morava so no driver, e os .job nao enxergavam: um job de
# conferencia do reparo morria com "MANIFEST_DIR: variavel nao associada"
# antes de escrever qualquer coisa. Vive aqui agora, com o driver podendo
# sobrescrever.
MANIFEST_DIR="${MANIFEST_DIR:-$LOGS/manifests}"
# Defaults de coisas que chegaram depois do seu config.sh. Ficam AQUI, e nao
# so no config.sh.exemplo, porque o seu config.sh nao e sobrescrito pelo zip -
# entao toda variavel nova precisa ter um valor razoavel sem voce editar nada.
CATALOGS_PARCIAIS="${CATALOGS_PARCIAIS:-${CATALOGS_DIR:-}/parciais}"
CATALOGS_MS_ZIPS="${CATALOGS_MS_ZIPS:-${CATALOGS_DIR:-}/zips_por_acesso}"
CATALOGS_MS_TMP="${CATALOGS_MS_TMP:-${CATALOGS_DIR:-}/tmp}"
# O hist tem pasta propria. Sem isto, a tabela caia dentro do CATALOGS_DIR e
# aparecia no meio dos .sig; as figuras iam para a pasta dos graficos por
# cromossomo.
HIST_DIR="${HIST_DIR:-${DATA:-.}/hist}"
# O ./kamces inteiro (o cromossomo todo contra os catalogos, sem janela): um
# TSV por tarefa e a tabela unica, inteiro.tsv. Fora das arvores do sliding.
INTEIRO_DIR="${INTEIRO_DIR:-${DATA:-.}/inteiro}"
# O ./kamces pre-rolling-mode (uma janela por linha, com a especie vencedora):
# um CSV por .parquet do sliding. Fora das arvores do sliding: la, o ./kamces
# limpar apaga todo CSV que tenha o .parquet ao lado.
PRE_ROLLING_DIR="${PRE_ROLLING_DIR:-${DATA:-.}/pre_rolling_mode}"
# O ./kamces rolling-mode (a moda movel das vencedoras): um CSV por largura
# da moda, em ROLLING_DIR/<conjunto>/<cromossomo>/w<W>_d<D>/.
ROLLING_DIR="${ROLLING_DIR:-${DATA:-.}/rolling_mode}"
# A segmentacao com o ruptures (./kamces signal e ./kamces rupture): sinal/,
# pontos/, calibracao/ e figuras/ dentro dela (a primeira rodada cria).
RUPTURAS_DIR="${RUPTURAS_DIR:-${DATA:-.}/rupturas}"
# As pinturas (./kamces pintura, os tres modos): uma pasta por conjunto, em
# PINTURA_DIR/<conjunto>/. Antes ficavam dentro da pasta de graficos.
PINTURA_DIR="${PINTURA_DIR:-${DATA:-.}/pintura}"
# O centromero e o telomero na pintura da moda: o _centromere_range.txt do
# CentIER e o TSV do tidk search (vazios = sem marca; {cromossomo} no caminho =
# um arquivo por cromossomo; o --centromeros e o --telomeros passam por cima).
# TELOMEROS_MIN: o corte do tidk, repeticoes por janela (as duas fitas).
CENTROMEROS="${CENTROMEROS:-}"
TELOMEROS="${TELOMEROS:-}"
TELOMEROS_MIN="${TELOMEROS_MIN:-100}"

# OS TRES CONJUNTOS DE REFERENCIA.
#
# O mesmo cromossomo pode ser comparado contra tres familias de catalogo, e as
# saidas NAO podem se misturar: sao experimentos diferentes, com numeros que
# nao se comparam entre si.
#
#   normal   {especie}                 os 4 catalogos completos
#   uniform  {especie}_uniformizado    profundidade equivalente a spontaneum
#   valid    {especie}_valid           montado dos cromossomos de uma cultivar
#
# Cada um escreve na sua pasta. Os padroes abaixo derivam das pastas do
# conjunto normal, entao um config antigo continua funcionando sem edicao.
INDEXES_UNIF_DIR="${INDEXES_UNIF_DIR:-${INDEXES_DIR:-}_uniformizado}"
INDEXES_VALID_DIR="${INDEXES_VALID_DIR:-${INDEXES_DIR:-}_valid}"
INDEXES_VALID_UNIF_DIR="${INDEXES_VALID_UNIF_DIR:-${INDEXES_DIR:-}_valid_uniformizado}"
PLOTS_UNIF_DIR="${PLOTS_UNIF_DIR:-${PLOTS_SIM_DIR:-}_uniformizado}"
PLOTS_VALID_DIR="${PLOTS_VALID_DIR:-${PLOTS_SIM_DIR:-}_valid}"
PLOTS_VALID_UNIF_DIR="${PLOTS_VALID_UNIF_DIR:-${PLOTS_SIM_DIR:-}_valid_uniformizado}"
# Os de validacao: rotulo:caminho, ou rotulo:caminho:padrao quando os rotulos
# dividem a mesma pasta (chr_valid: of:...:Chr*_of.fa sp:...:Chr*_npXsp.fa).
GENOME_VALID_DIRS="${GENOME_VALID_DIRS:-}"
GENOME_PADRAO="${GENOME_PADRAO:-*.fa *.fasta *.fa.gz *.fasta.gz}"
GENOME_VALID_PADRAO="${GENOME_VALID_PADRAO:-$GENOME_PADRAO}"
# O AP85-441, outra referencia de spontaneum, de teste (--genomas valid_AP85):
# entra junto com a validacao, com o rotulo AP85 no nome da saida. Desde 03/11
# fica em chr_valid, com os da validacao, e sem o .part no nome do FASTA.
GENOME_AP85_DIR="${GENOME_AP85_DIR:-${DATA:-.}/samples/chr_valid}"
GENOME_AP85_PADRAO="${GENOME_AP85_PADRAO:-AP85-441_Chr*A.fasta}"
SRA_BASE_URL="${SRA_BASE_URL:-https://labbces.cena.usp.br/sra_datasets}"
GRUPOS="${GRUPOS:-1}"
LOTE_READS="${LOTE_READS:-1000}"
TENTATIVAS_FASTQ="${TENTATIVAS_FASTQ:-4}"
ESPERA_FASTQ="${ESPERA_FASTQ:-15}"

# --- 2. modulos --------------------------------------------------------------
kamces_load_module() {
    local mod="$1"
    [ -z "$mod" ] && return 0
    [ -f /etc/profile.d/modules.sh ] && . /etc/profile.d/modules.sh
    if command -v module >/dev/null 2>&1; then
        module load "$mod" || echo "KaMcEs: aviso - falhou 'module load $mod'" >&2
    fi
}

# --- 3. ambiente Python ------------------------------------------------------
kamces_python_env() {
    if [ -n "${KAMCES_VENV:-}" ] && [ -x "${KAMCES_VENV}/bin/python3" ]; then
        # Venv tem precedencia e e AUTOSSUFICIENTE: nada de py_pkgs junto.
        # Misturar um venv com um diretorio --target no PYTHONPATH e uma das
        # formas mais faceis de quebrar o scipy (dois numpy no sys.path, cada
        # um com sua OpenBLAS).
        export PATH="${KAMCES_VENV}/bin:$PATH"
        export VIRTUAL_ENV="${KAMCES_VENV}"
        unset PYTHONHOME
        unset PYTHONPATH
    else
        export PYTHONPATH="${PY_PKGS:-}:${PYTHONPATH:-}"
    fi
    local n="${ARROW_THREADS:-1}"
    export OMP_NUM_THREADS="$n" MKL_NUM_THREADS="$n" OPENBLAS_NUM_THREADS="$n"
    export NUMEXPR_NUM_THREADS="$n" MALLOC_ARENA_MAX="${MALLOC_ARENA_MAX:-2}"
}

# --- escolha automatica da combinacao de modulos ------------------------------
# Voce carregava so 'module load sourmash', e funcionava porque usava o Python
# que ESSE modulo traz. Aqui precisamos de sourmash E pyarrow ao mesmo tempo, e
# quem carrega por ultimo ganha o PATH - entao nao existe uma ordem que seja
# certa em todo cluster. Em vez de adivinhar, testamos.
#
#   kamces_require_python sourmash pyarrow
#
# Testa as combinacoes numa subshell, adota a primeira em que TODOS os imports
# funcionam, e diz no log qual foi. Se nenhuma servir, aborta apontando o que
# falta em vez de morrer la na frente com ModuleNotFoundError.
kamces_require_python() {
    local req=("$@")
    local combos=(
        "${MODULE_PYTHON:-}|${MODULE_SOURMASH:-}"
        "${MODULE_SOURMASH:-}|${MODULE_PYTHON:-}"
        "${MODULE_PYTHON:-}|"
        "${MODULE_SOURMASH:-}|"
        "|"
    )
    local combo m1 m2 escolhido=""
    for combo in "${combos[@]}"; do
        m1="${combo%%|*}"; m2="${combo##*|}"
        if (
            kamces_load_module "$m1" >/dev/null 2>&1
            kamces_load_module "$m2" >/dev/null 2>&1
            kamces_python_env
            python3 -c 'import importlib,sys
for m in sys.argv[1:]: importlib.import_module(m)' "${req[@]}"
        ) >/dev/null 2>&1; then
            escolhido="$combo"
            break
        fi
    done

    if [ -z "$escolhido" ]; then
        echo "KaMcEs: nenhuma combinacao de modulos satisfaz: ${req[*]}" >&2
        echo "  tentei (nesta ordem):" >&2
        for combo in "${combos[@]}"; do
            echo "    ${combo%%|*} + ${combo##*|}" >&2
        done
        echo "  diagnostico completo:  ./kamces doctor" >&2
        echo "  provavel solucao   :  ./kamces setup" >&2
        exit 1
    fi

    m1="${escolhido%%|*}"; m2="${escolhido##*|}"
    kamces_load_module "$m1"
    kamces_load_module "$m2"
    kamces_python_env
    echo " modulos     : ${m1:-(nenhum)}${m2:+ + $m2}   [escolhido automaticamente]"
    echo " python3     : $(command -v python3) ($(python3 --version 2>&1))"
}

# --- utilidades --------------------------------------------------------------
kamces_banner() {
    echo "=============================================================="
    echo " KaMcEs - $1"
    echo " host    : $(hostname)"
    # Num job que nao e array o SGE poe a string "undefined" em SGE_TASK_ID.
    # Mostrar "tarefa undefined" so confunde quem le o log.
    case "${SGE_TASK_ID:-}" in
        ''|*[!0-9]*) echo " job     : ${JOB_ID:-local}" ;;
        *)           echo " job     : ${JOB_ID:-local} tarefa $SGE_TASK_ID" ;;
    esac
    echo " inicio  : $(date '+%F %T')"
    echo "=============================================================="
}

kamces_die() { echo "KaMcEs: $*" >&2; exit 1; }

# Le o campo N (separado por TAB) da linha SGE_TASK_ID do manifesto.
kamces_param() {
    local file="$1" field="$2"
    case "${SGE_TASK_ID:-}" in
        ''|*[!0-9]*)
            kamces_die "SGE_TASK_ID='${SGE_TASK_ID:-}' nao e um numero.
  Este estagio le a linha do manifesto pelo indice da tarefa: ele precisa ser
  submetido como ARRAY (qsub -t 1-N). Use o ./kamces em vez de chamar o .job." ;;
    esac
    sed -n "${SGE_TASK_ID}p" "$file" | cut -f"$field"
}

# Campo OPCIONAL do manifesto. Existe porque `cut -f2` numa linha SEM tabulacao
# devolve a linha inteira, e nao vazio - um manifesto de uma coluna faria o
# estagio ler o nome da especie como se fosse um acesso. O -s so imprime linhas
# que tenham o separador; o kamces_param normal fica intocado, porque com -s
# ele devolveria vazio para todo manifesto de coluna unica.
kamces_param_opt() {
    local file="$1" field="$2"
    case "${SGE_TASK_ID:-}" in
        ''|*[!0-9]*) return 0 ;;
    esac
    sed -n "${SGE_TASK_ID}p" "$file" | cut -f"$field" -s
}
