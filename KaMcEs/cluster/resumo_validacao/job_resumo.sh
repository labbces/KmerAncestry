#!/bin/bash
#$ -N resumo_valid
#$ -t 1-3
#$ -cwd
#$ -j y
#$ -o logs/resumo_valid.$TASK_ID.log
#$ -l mem_free=16G
## descomente e ajuste se o cluster exigir fila:
## #$ -q all.q

# Uma tarefa por acesso parental: 1 = LA Purple, 2 = NpX, 3 = AP85-441
set -euo pipefail

BASE=${BASE:?defina BASE com a pasta do projeto no cluster}
R_ENV=$BASE/scripts/R_env
SCRIPT=$BASE/scripts/resumo_validacao/resumo_validacao.R
SAIDA=$BASE/resumo_validacao

NOMES=("LA_Purple" "NpX" "AP85-441")
PADROES=("^of_" "npx" "ap85")
idx=$(( SGE_TASK_ID - 1 ))
ACESSO=${NOMES[$idx]}
PADRAO=${PADROES[$idx]}

# R_env pode ser um ambiente conda (tem bin/Rscript) ou uma pasta de bibliotecas do R
if [[ -x "$R_ENV/bin/Rscript" ]]; then
    export PATH="$R_ENV/bin:$PATH"
else
    export R_LIBS_USER="$R_ENV"
    export R_LIBS="$R_ENV${R_LIBS:+:$R_LIBS}"
    set +u; command -v Rscript >/dev/null || module load R 2>/dev/null || true; set -u
fi

mapfile -t PASTAS < <(find "$BASE" -maxdepth 2 -type d -name 'Chr_SP_indexes_parquet_valid_*' | sort)
if (( ${#PASTAS[@]} == 0 )); then
    echo "Nenhuma pasta Chr_SP_indexes_parquet_valid_* encontrada em $BASE" >&2
    exit 1
fi

echo "== $(date) | tarefa $SGE_TASK_ID | acesso $ACESSO | padrão '$PADRAO' | $(hostname)"
echo "Rscript: $(command -v Rscript)"
printf '  pasta: %s\n' "${PASTAS[@]}"

Rscript "$SCRIPT" --out "$SAIDA/$ACESSO" --pattern "$PADRAO" "${PASTAS[@]}"

echo "== $(date) | fim $ACESSO"
