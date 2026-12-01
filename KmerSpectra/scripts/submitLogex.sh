#!/usr/bin/env bash
set -euo pipefail

PATH=/home/diriano/FASTK/:$PATH
export PATH
eval "$(mamba shell hook --shell bash)"
mamba activate genomescope2

species=(
    officinarum
    spontaneum
    robustum
    barberi
)

mkdir -p Logex_results
Logex -T10 \
  'barberi_specific=A[9-102]-(B[10-]|.C[6-]|.D[6-])' \
  'spontaneum_specific=B[10-105]-(A[9-]|.C[6-]|.D[6-])' \
  'robustum_specific=C[6-45]-(A[9-]|.B[10-]|.D[6-])' \
  'officinarum_specific=D[6-54]-(A[9-]|.B[10-]|.C[6-])' \
  barberi spontaneum robustum officinarum

###for ((i = 0; i < ${#species[@]}; i++)); do
###    SP1="${species[$i]}"
###    KatComp -w10 -h10 -pdf -T10 "$SP1" SP803280.19.ktab "KatComp_results/KatComp__${SP1}__vs__SP803280"
###    for ((j = i + 1; j < ${#species[@]}; j++)); do
###        SP2="${species[$j]}"
###        OUT="KatComp_results/KatComp__${SP1}__vs__${SP2}"
###
###        # Confirm the expected FastK tables exist before starting.
###        [[ -f "${SP1}.ktab" ]] || { echo "Missing: ${SP1}.ktab" >&2; exit 1; }
###        [[ -f "${SP2}.ktab" ]] || { echo "Missing: ${SP2}.ktab" >&2; exit 1; }
###
###        echo "Running: ${SP1} vs ${SP2}"
###        KatComp -w10 -h10 -pdf -T10 "$SP1" "$SP2" "$OUT"
###    done
###done
