#!/bin/bash
# Tabela dos catalogos da Figura 10: k-mers de cada .sig e leituras/bases dos
# FASTQ da normalizacao digital. Uso, na pasta onde estao os tres arquivos:
#   export KAMCES=/caminho/da/pasta/KaMcEs        (a que tem o config.sh)
#   bash rodar_tabela.sh conferir     lista o que vai ser lido; NAO submete nada
#   bash rodar_tabela.sh testar       roda a 1a linha aqui, sem fila
#   bash rodar_tabela.sh submeter     a fila toda e o passo final
# Se o conferir nao achar os FASTQ normalizados, diga onde estao:
#   export NORM_FASTQ_DIRS="/pasta/um /pasta/dois"
#   export NORM_FASTQ_GLOBS="*.keep.gz *_norm.fq.gz"
set -e
KAMCES="${KAMCES:?defina KAMCES com a pasta do KaMcEs (export KAMCES=...)}"
[ -f "$KAMCES/config.sh" ] || { echo "nao achei $KAMCES/config.sh"; exit 1; }
DIRTAB="$(cd "$(dirname "$0")" && pwd)"
export KAMCES_DIR="$KAMCES" KAMCES_LIB="$KAMCES/lib"
set +e; . "$KAMCES/lib/common.sh"; kamces_require_python; set -e
SAIDATAB="${SAIDATAB:-${DATA:?DATA vazio no config.sh}/tabela_catalogos}"
mkdir -p "$SAIDATAB/logs"
export KAMCES_DIR CATALOGS_DIR CATALOGS_NORM_DIR SPECIES UNIFORME_REF
export KS_TAB="${KS_TAB:-50}" SC_TAB="${SC_TAB:-500}" NORM_FASTQ_DIRS="${NORM_FASTQ_DIRS:-}" NORM_FASTQ_GLOBS="${NORM_FASTQ_GLOBS:-}"
V="KAMCES=$KAMCES,DIRTAB=$DIRTAB,SAIDATAB=$SAIDATAB,KS_TAB=$KS_TAB,SC_TAB=$SC_TAB"
# o -v do qsub corta na virgula, nao no espaco: as listas vao inteiras
[ -n "$NORM_FASTQ_DIRS" ] && V="$V,NORM_FASTQ_DIRS=$NORM_FASTQ_DIRS"
[ -n "$NORM_FASTQ_GLOBS" ] && V="$V,NORM_FASTQ_GLOBS=$NORM_FASTQ_GLOBS"

case "${1:-}" in
    conferir)
        python3 "$DIRTAB/tabela_catalogos.py" conferir --saida "$SAIDATAB" ;;
    testar)
        python3 "$DIRTAB/tabela_catalogos.py" conferir --saida "$SAIDATAB" > /dev/null
        T="$SAIDATAB/teste"; rm -rf "$T"; mkdir -p "$T"; cp "$SAIDATAB/manifesto.tsv" "$T/"
        env KAMCES="$KAMCES" DIRTAB="$DIRTAB" SAIDATAB="$T" SGE_TASK_ID=1 bash "$DIRTAB/tabela_catalogos.job" ;;
    submeter)
        python3 "$DIRTAB/tabela_catalogos.py" conferir --saida "$SAIDATAB" > "$SAIDATAB/conferir.txt"
        n="$(($(wc -l < "$SAIDATAB/manifesto.tsv") - 1))"
        [ "$n" -gt 0 ] || { echo "manifesto vazio; rode o conferir"; exit 1; }
        rm -rf "$SAIDATAB/partes"
        j="$(qsub -terse -N tab_cat -q "$QUEUE" -l mem_free=4G -t 1-"$n" -tc 12 -o "$SAIDATAB/logs" -v "$V" "$DIRTAB/tabela_catalogos.job" | head -1 | cut -d. -f1)"
        qsub -N juntar_tab -q "$QUEUE" -l mem_free=2G -hold_jid "$j" -o "$SAIDATAB/logs" -v "$V,JUNTAR=1" "$DIRTAB/tabela_catalogos.job"
        echo "array $j com $n tarefas; no fim sai $SAIDATAB/tabela_catalogos.tar.gz (traga para o computador)" ;;
    *)  sed -n 2,10p "$0"; exit 1 ;;
esac
