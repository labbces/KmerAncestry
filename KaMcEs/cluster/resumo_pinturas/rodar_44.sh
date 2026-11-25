#!/bin/bash
# Uso, na pasta onde estao os tres arquivos:
#   export KAMCES=/caminho/da/pasta/KaMcEs        (a que tem o config.sh)
#   bash rodar_44.sh conferir     o que ja existe e o que falta
#   bash rodar_44.sh testar       roda um cromossomo aqui, sem fila
#   bash rodar_44.sh submeter     a fila toda e o passo final
set -e
KAMCES="${KAMCES:?defina KAMCES com a pasta do KaMcEs (export KAMCES=...)}"
[ -f "$KAMCES/config.sh" ] || { echo "nao achei $KAMCES/config.sh"; exit 1; }
DIR44="$(cd "$(dirname "$0")" && pwd)"
export KAMCES_DIR="$KAMCES" KAMCES_LIB="$KAMCES/lib"
set +e; . "$KAMCES/lib/common.sh"; set -e
SAIDA44="${SAIDA44:-${DATA:?DATA vazio no config.sh}/resumo_44}"
mkdir -p "$SAIDA44/logs"

fasta_de() {   # $1 = nome da pasta do cromossomo; sem o rotulo da validacao
    local n="$1" d e f
    case "$n" in of_*) n="${n#of_}" ;; sp_*) n="${n#sp_}" ;; AP85_*) n="${n#AP85_}" ;; esac
    for d in "$GENOME_DIR" "$(dirname "$GENOME_DIR")/chr_valid" "$GENOME_AP85_DIR"; do
        for e in fasta fa fasta.gz fa.gz; do
            f="$d/$n.$e"; [ -f "$f" ] && { printf '%s' "$f"; return 0; }
        done
    done
    return 0
}

manifesto() {
    : > "$SAIDA44/manifesto.tsv"
    local par conj idx p n
    for par in "repetitivo:${INDEXES_REP_DIR:-${INDEXES_DIR}_repetitivo}" \
               "valid_repetitivo:${INDEXES_VALID_REP_DIR:-${INDEXES_DIR}_valid_repetitivo}"; do
        conj="${par%%:*}"; idx="${par#*:}"
        for p in "$PRE_ROLLING_DIR/$conj"/*/; do
            [ -d "$p" ] || continue
            n="$(basename "$p")"
            # so o que tem a janela de 1 Mb com passo de 1 kb, k = 50 e scaled = 500
            [ -f "$p${n}_k50_sc500_w1000000_d1000.csv" ] || continue
            printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$conj" "$n" "${p%/}" "$ROLLING_DIR/$conj/$n" \
                   "$idx/$n" "$(fasta_de "$n")" >> "$SAIDA44/manifesto.tsv"
        done
    done
    echo "manifesto: $(grep -c '^repetitivo	' "$SAIDA44/manifesto.tsv" || true) da SP80-3280, $(grep -c '^valid_repetitivo	' "$SAIDA44/manifesto.tsv" || true) da validacao; sem FASTA: $(awk -F'\t' '$6==""' "$SAIDA44/manifesto.tsv" | wc -l)"
    [ -s "$SAIDA44/manifesto.tsv" ] || { echo "nenhum cromossomo em $PRE_ROLLING_DIR/{repetitivo,valid_repetitivo}"; exit 1; }
}

case "${1:-}" in
    conferir)
        set +e; kamces_require_python pyarrow numpy; set -e
        manifesto
        python3 "$DIR44/resumo_44.py" conferir --rolling "$ROLLING_DIR" --pre "$PRE_ROLLING_DIR" || true ;;
    testar)
        manifesto
        l="$(grep -n 'Chr01_Hap1	' "$SAIDA44/manifesto.tsv" | head -1 | cut -d: -f1)"
        T="$SAIDA44/teste"; rm -rf "$T"; mkdir -p "$T"
        cp "$SAIDA44/manifesto.tsv" "$T/"
        env KAMCES="$KAMCES" DIR44="$DIR44" SAIDA44="$T" SGE_TASK_ID="${l:-1}" bash "$DIR44/resumo_44.job"
        env KAMCES="$KAMCES" DIR44="$DIR44" SAIDA44="$T" JUNTAR=1 bash "$DIR44/resumo_44.job" ;;
    submeter)
        manifesto
        n="$(wc -l < "$SAIDA44/manifesto.tsv")"
        rm -rf "$SAIDA44/partes"
        v="KAMCES=$KAMCES,DIR44=$DIR44,SAIDA44=$SAIDA44"
        j="$(qsub -terse -N resumo_44 -q "$QUEUE" -l mem_free=8G -t 1-"$n" -tc 20 -o "$SAIDA44/logs" -v "$v" "$DIR44/resumo_44.job" | head -1 | cut -d. -f1)"
        qsub -N juntar_44 -q "$QUEUE" -l mem_free=4G -hold_jid "$j" -o "$SAIDA44/logs" -v "$v,JUNTAR=1" "$DIR44/resumo_44.job"
        echo "array $j com $n tarefas; no fim sai $SAIDA44/resumo_44.tar.gz" ;;
    *)  sed -n 2,6p "$0"; exit 1 ;;
esac
