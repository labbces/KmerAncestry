#!/bin/bash
# Submete o job array (1 tarefa por acesso) e o job que junta tudo depois.
# Rodar de dentro de $BASE/scripts/resumo_validacao, com BASE exportada
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p logs

JID=$(qsub -v BASE -terse job_resumo.sh | cut -d. -f1)
echo "job array: $JID (LA_Purple, NpX, AP85-441)"
qsub -v BASE -hold_jid "$JID" job_juntar.sh
echo "acompanhe com: qstat -u $USER   |   logs em $(pwd)/logs/"
