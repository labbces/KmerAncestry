# shellcheck shell=bash
# =============================================================================
# lib/corrente.sh - a CORRENTE de arrays do modo "um catalogo por vez".
#
# Le o plano.tsv do stages/plano_catalogo.py (tipo, k, scaled, referencia,
# lista, n - ja na ordem de submissao) e da um qsub por linha:
#
#   passo       um array do sliding com UMA referencia, segurando no passo
#               anterior com -hold_jid: um catalogo aberto por vez
#   consolidar  o array que junta as partes do grupo, segurando no ultimo passo
#               do grupo E no consolidar anterior. O consolidar nao abre
#               catalogo, entao roda junto com as passadas do grupo seguinte; e
#               por segurar no anterior, o ULTIMO consolidar so termina depois
#               de todos - e e nele que quem vem depois (o plots do ./kamces
#               all) segura.
#
# Usado pelo ./kamces sliding (direto do driver) e pelo refazer.job.
#
# ENTRADA (variaveis):
#   CORRENTE_PLANO      o plano.tsv
#   CORRENTE_STAGES     a pasta stages do instantaneo (sliding.job, consolidar.job)
#   CORRENTE_ENV        o "-v" comum: CONFIG_FILE=...,KAMCES_LIB=...,KAMCES_DIR=...,STAGES=...
#   CORRENTE_LOG        pasta de log das passadas
#   CORRENTE_LOG_CONS   pasta de log do consolidar (padrao: a mesma)
#   CORRENTE_TC         -tc de cada array
#   CORRENTE_FILA       a fila
#   CORRENTE_L          recursos (-l) das passadas; o consolidar nao pede
#   CORRENTE_HOLD       job(s) que a PRIMEIRA passada espera (o merge, no all)
#   CORRENTE_EXTRA      (array) outras opcoes de qsub, so para as passadas
#   CORRENTE_DIZ        nome de uma funcao de log (padrao: "INFO [corrente] ...")
#   CORRENTE_MOSTRA     quantos qsub mostrar (vazio = todos); com ele, a lista
#                       inteira vai para CORRENTE_REGISTRO (um arquivo)
# SAIDA:
#   CORRENTE_ULTIMO     id do ultimo job submetido (vazio sem qsub)
#   CORRENTE_N_PASSOS   CORRENTE_N_CONS
# =============================================================================

_corrente_diz() {
    if [ -n "${CORRENTE_DIZ:-}" ]; then "$CORRENTE_DIZ" "$*"; else echo "INFO [corrente] $*"; fi
}
# Uma linha por qsub: as primeiras CORRENTE_MOSTRA na tela, todas no registro.
_corrente_job() {
    [ -n "${CORRENTE_REGISTRO:-}" ] && printf '%s\n' "$*" >> "$CORRENTE_REGISTRO"
    _CORRENTE_I=$(( ${_CORRENTE_I:-0} + 1 ))
    if [ -z "${CORRENTE_MOSTRA:-}" ] || [ "$_CORRENTE_I" -le "$CORRENTE_MOSTRA" ]; then
        _corrente_diz "$*"
    elif [ "$_CORRENTE_I" -eq $(( CORRENTE_MOSTRA + 1 )) ]; then
        _corrente_diz "...${CORRENTE_REGISTRO:+ (a lista inteira: $CORRENTE_REGISTRO)}"
    fi
}

kamces_submete_corrente() {
    local plano="${CORRENTE_PLANO:?CORRENTE_PLANO nao definido}"
    local stages="${CORRENTE_STAGES:?CORRENTE_STAGES nao definido}"
    local ld="${CORRENTE_LOG:?CORRENTE_LOG nao definido}"
    local ldc="${CORRENTE_LOG_CONS:-$ld}"
    local tc="${CORRENTE_TC:-12}" fila="${CORRENTE_FILA:-${QUEUE:-all.q}}"
    local env_comum="${CORRENTE_ENV:-}"
    local tem_qsub=""
    command -v qsub >/dev/null 2>&1 && tem_qsub=1
    CORRENTE_ULTIMO="" CORRENTE_N_PASSOS=0 CORRENTE_N_CONS=0 _CORRENTE_I=0
    [ -n "${CORRENTE_REGISTRO:-}" ] && : > "$CORRENTE_REGISTRO"
    if [ ! -s "$plano" ]; then
        _corrente_diz "plano vazio: nada a submeter"
        return 0
    fi
    [ -f "$stages/sliding.job" ] || { echo "ERROR [corrente] nao achei $stages/sliding.job" >&2; return 1; }
    mkdir -p "$ld" "$ldc"
    _corrente_diz "$(grep -c '^passo' "$plano") passada(s) de um catalogo e $(grep -c '^consolidar' "$plano") consolidacao(oes), em sequencia"

    local tipo k sc ref lista n jid hold ultimo_passo="" ultimo_cons=""
    local -a cmd
    # O `< /dev/null` no qsub NAO E DECORACAO: sem ele o qsub consome a entrada
    # padrao, que aqui e o proprio plano, e o laco processa so a primeira
    # linha - "so a primeira passada foi submetida", meia hora para achar.
    while IFS=$'\t' read -r tipo k sc ref lista n; do
        [ -n "${tipo:-}" ] || continue
        if [ ! -s "$lista" ]; then
            _corrente_diz "AVISO: lista vazia, pulando: $lista"
            continue
        fi
        case "$tipo" in
        passo)
            cmd=(qsub -terse -N "kamces_sl_k${k}sc${sc}" -q "$fila")
            [ -n "${CORRENTE_L:-}" ] && cmd+=(-l "$CORRENTE_L")
            hold="${ultimo_passo:-${CORRENTE_HOLD:-}}"
            [ -n "$hold" ] && cmd+=(-hold_jid "$hold")
            cmd+=(${CORRENTE_EXTRA[@]+"${CORRENTE_EXTRA[@]}"})
            cmd+=(-o "$ld" -e "$ld" -t 1-"$n" -tc "$tc"
                  -v "MANIFEST=$lista,KAMCES_LISTA=$lista,KAMCES_LISTA_LINHAS=$n,SLIDING_PASSADA_CATALOGO=1${env_comum:+,$env_comum}"
                  "$stages/sliding.job")
            CORRENTE_N_PASSOS=$(( CORRENTE_N_PASSOS + 1 ))
            if [ -n "$tem_qsub" ]; then
                jid=$("${cmd[@]}" < /dev/null | head -1 | cut -d. -f1) || jid=""
                case "$jid" in
                    ''|*[!0-9]*) echo "ERROR [corrente] qsub devolveu '$jid' na passada k=$k sc=$sc $ref" >&2
                                 return 1 ;;
                esac
                ultimo_passo="$jid"; CORRENTE_ULTIMO="$jid"
                _corrente_job "k=$k sc=$sc $ref: $n tarefa(s), job $jid${hold:+ (apos $hold)}"
            else
                _corrente_diz "k=$k sc=$sc $ref: $n tarefa(s) - sem qsub aqui, rode:"
                printf '    '; printf '%s ' "${cmd[@]}"; echo
            fi ;;
        consolidar)
            if [ ! -f "$stages/consolidar.job" ]; then
                _corrente_diz "AVISO: sem consolidar.job; o grupo k=$k sc=$sc fica nas partes"
                continue
            fi
            cmd=(qsub -terse -N "kamces_cons_k${k}sc${sc}" -q "$fila")
            hold="${ultimo_passo}${ultimo_cons:+${ultimo_passo:+,}$ultimo_cons}"
            [ -n "$hold" ] && cmd+=(-hold_jid "$hold")
            cmd+=(-o "$ldc" -e "$ldc" -t 1-"$n" -tc "$tc"
                  -v "MANIFEST=$lista,KAMCES_LISTA=$lista,KAMCES_LISTA_LINHAS=$n${env_comum:+,$env_comum}"
                  "$stages/consolidar.job")
            CORRENTE_N_CONS=$(( CORRENTE_N_CONS + 1 ))
            if [ -n "$tem_qsub" ]; then
                jid=$("${cmd[@]}" < /dev/null | head -1 | cut -d. -f1) || jid=""
                case "$jid" in
                    ''|*[!0-9]*) echo "ERROR [corrente] qsub devolveu '$jid' no consolidar k=$k sc=$sc" >&2
                                 return 1 ;;
                esac
                ultimo_cons="$jid"; CORRENTE_ULTIMO="$jid"
                _corrente_job "k=$k sc=$sc consolidar: $n saida(s), job $jid (apos $hold)"
            else
                _corrente_diz "k=$k sc=$sc consolidar: $n saida(s) - sem qsub aqui, rode:"
                printf '    '; printf '%s ' "${cmd[@]}"; echo
            fi ;;
        *)  _corrente_diz "AVISO: tipo desconhecido no plano: $tipo" ;;
        esac
    done < "$plano"
    _corrente_diz "$CORRENTE_N_PASSOS passada(s) e $CORRENTE_N_CONS consolidacao(oes) submetidas; um catalogo aberto por vez"
    return 0
}
