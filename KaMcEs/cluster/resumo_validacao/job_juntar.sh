#!/bin/bash
#$ -N juntar_valid
#$ -cwd
#$ -j y
#$ -o logs/juntar_valid.log
#$ -l mem_free=8G
## #$ -q all.q

# Junta as saídas das 3 tarefas em resumo_validacao/final/
set -euo pipefail

BASE=${BASE:?defina BASE com a pasta do projeto no cluster}
R_ENV=$BASE/scripts/R_env
SAIDA=$BASE/resumo_validacao

if [[ -x "$R_ENV/bin/Rscript" ]]; then
    export PATH="$R_ENV/bin:$PATH"
else
    export R_LIBS_USER="$R_ENV"
    export R_LIBS="$R_ENV${R_LIBS:+:$R_LIBS}"
    set +u; command -v Rscript >/dev/null || module load R 2>/dev/null || true; set -u
fi

Rscript -e '
suppressPackageStartupMessages(library(data.table))
saida <- commandArgs(TRUE)[1]
final <- file.path(saida, "final"); dir.create(final, showWarnings = FALSE)
for (arq in c("summary.tsv", "curves.tsv.gz", "arquivos_lidos.tsv", "especies_lidas.tsv")) {
  fs <- Sys.glob(file.path(saida, "*", arq))
  fs <- fs[!grepl("/final/", fs)]
  if (!length(fs)) { message("sem ", arq); next }
  x <- rbindlist(lapply(fs, fread), fill = TRUE)
  if (arq == "especies_lidas.tsv") x <- unique(x)
  fwrite(x, file.path(final, arq), sep = "\t")
  message(sprintf("%-20s %d arquivos -> %d linhas", arq, length(fs), nrow(x)))
}
' "$SAIDA"

ls -lh "$SAIDA/final"
