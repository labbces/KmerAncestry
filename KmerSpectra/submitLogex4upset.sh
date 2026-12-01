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
    SP803280.19
)

mkdir -p Logex_results4upset

if [[ ! -s Logex_results4upset/Logex_results4upset_allkmers.done ]]; then
Logex -T10 -H1 \
  'Logex_results4upset/only_barberi=#(A-B-C-D-E)' \
  'Logex_results4upset/only_spontaneum=#(B-A-C-D-E)' \
  'Logex_results4upset/only_robustum=#(C-A-B-D-E)' \
  'Logex_results4upset/only_officinarum=#(D-A-B-C-E)' \
  'Logex_results4upset/only_SP803280=#(E-A-B-C-D)' \
  \
  'Logex_results4upset/barberi_spontaneum=#((A&.B)-C-D-E)' \
  'Logex_results4upset/barberi_robustum=#((A&.C)-B-D-E)' \
  'Logex_results4upset/barberi_officinarum=#((A&.D)-B-C-E)' \
  'Logex_results4upset/barberi_SP803280=#((A&.E)-B-C-D)' \
  'Logex_results4upset/spontaneum_robustum=#((B&.C)-A-D-E)' \
  'Logex_results4upset/spontaneum_officinarum=#((B&.D)-A-C-E)' \
  'Logex_results4upset/spontaneum_SP803280=#((B&.E)-A-C-D)' \
  'Logex_results4upset/robustum_officinarum=#((C&.D)-A-B-E)' \
  'Logex_results4upset/robustum_SP803280=#((C&.E)-A-B-D)' \
  'Logex_results4upset/officinarum_SP803280=#((D&.E)-A-B-C)' \
  \
  'Logex_results4upset/barberi_spontaneum_robustum=#((A&.B&.C)-D-E)' \
  'Logex_results4upset/barberi_spontaneum_officinarum=#((A&.B&.D)-C-E)' \
  'Logex_results4upset/barberi_spontaneum_SP803280=#((A&.B&.E)-C-D)' \
  'Logex_results4upset/barberi_robustum_officinarum=#((A&.C&.D)-B-E)' \
  'Logex_results4upset/barberi_robustum_SP803280=#((A&.C&.E)-B-D)' \
  'Logex_results4upset/barberi_officinarum_SP803280=#((A&.D&.E)-B-C)' \
  'Logex_results4upset/spontaneum_robustum_officinarum=#((B&.C&.D)-A-E)' \
  'Logex_results4upset/spontaneum_robustum_SP803280=#((B&.C&.E)-A-D)' \
  'Logex_results4upset/spontaneum_officinarum_SP803280=#((B&.D&.E)-A-C)' \
  'Logex_results4upset/robustum_officinarum_SP803280=#((C&.D&.E)-A-B)' \
  \
  'Logex_results4upset/barberi_spontaneum_robustum_officinarum=#((A&.B&.C&.D)-E)' \
  'Logex_results4upset/barberi_spontaneum_robustum_SP803280=#((A&.B&.C&.E)-D)' \
  'Logex_results4upset/barberi_spontaneum_officinarum_SP803280=#((A&.B&.D&.E)-C)' \
  'Logex_results4upset/barberi_robustum_officinarum_SP803280=#((A&.C&.D&.E)-B)' \
  'Logex_results4upset/spontaneum_robustum_officinarum_SP803280=#((B&.C&.D&.E)-A)' \
  \
  'Logex_results4upset/shared_all_five=#(A&.B&.C&.D&.E)' \
  barberi \
  spontaneum \
  robustum \
  officinarum \
  SP803280.19 > Logex_results4upset/Logex_results4upset.log 2> Logex_results4upset/Logex_results4upset.log
  touch Logex_results4upset/Logex_results4upset_allkmers.done
  echo "1" > Logex_results4upset/Logex_results4upset_allkmers.done
fi

if [[ ! -s Logex_results4upset/kmer_partitions_allkmers.tsv ]]; then
  cd Logex_results4upset/
  printf 'partition\tdistinct_kmers\n' > kmer_partitions_allkmers.tsv
  for hist in *.hist; do
    partition=${hist%.hist}

    n=$(Histex -A "$hist" |
        awk '$1 == 1 {print $2}')

    printf '%s\t%s\n' "$partition" "${n:-0}" \
        >> kmer_partitions_allkmers.tsv
  done
  python3 ../create_upsetplot.py kmer_partitions_allkmers.tsv
  cd ../
  
fi

mkdir -p Logex_results4upset_solidkmers

if [[ ! -s solidkmers.done ]]; then
Logex -T10 \
  'solidkmers_barberi=A[9-]' \
  'solidkmers_spontaneum=B[10-]' \
  'solidkmers_robustum=C[6-]' \
  'solidkmers_officinarum=D[6-]' \
  'solidkmers_SP803280.19=E[10-]' \
  barberi \
  spontaneum \
  robustum \
  officinarum \
  SP803280.19 \
  > create_solid_catalogs.log 2>&1
  echo "1" > solidkmers.done
fi

if [[ ! -s Logex_results4upset_solidkmers/Logex_results4upset_solidkmers.done ]]; then
Logex -T10 -H1 \
  'Logex_results4upset_solidkmers/only_barberi=#(A-B-C-D-E)' \
  'Logex_results4upset_solidkmers/only_spontaneum=#(B-A-C-D-E)' \
  'Logex_results4upset_solidkmers/only_robustum=#(C-A-B-D-E)' \
  'Logex_results4upset_solidkmers/only_officinarum=#(D-A-B-C-E)' \
  'Logex_results4upset_solidkmers/only_SP803280=#(E-A-B-C-D)' \
  \
  'Logex_results4upset_solidkmers/barberi_spontaneum=#((A&.B)-C-D-E)' \
  'Logex_results4upset_solidkmers/barberi_robustum=#((A&.C)-B-D-E)' \
  'Logex_results4upset_solidkmers/barberi_officinarum=#((A&.D)-B-C-E)' \
  'Logex_results4upset_solidkmers/barberi_SP803280=#((A&.E)-B-C-D)' \
  'Logex_results4upset_solidkmers/spontaneum_robustum=#((B&.C)-A-D-E)' \
  'Logex_results4upset_solidkmers/spontaneum_officinarum=#((B&.D)-A-C-E)' \
  'Logex_results4upset_solidkmers/spontaneum_SP803280=#((B&.E)-A-C-D)' \
  'Logex_results4upset_solidkmers/robustum_officinarum=#((C&.D)-A-B-E)' \
  'Logex_results4upset_solidkmers/robustum_SP803280=#((C&.E)-A-B-D)' \
  'Logex_results4upset_solidkmers/officinarum_SP803280=#((D&.E)-A-B-C)' \
  \
  'Logex_results4upset_solidkmers/barberi_spontaneum_robustum=#((A&.B&.C)-D-E)' \
  'Logex_results4upset_solidkmers/barberi_spontaneum_officinarum=#((A&.B&.D)-C-E)' \
  'Logex_results4upset_solidkmers/barberi_spontaneum_SP803280=#((A&.B&.E)-C-D)' \
  'Logex_results4upset_solidkmers/barberi_robustum_officinarum=#((A&.C&.D)-B-E)' \
  'Logex_results4upset_solidkmers/barberi_robustum_SP803280=#((A&.C&.E)-B-D)' \
  'Logex_results4upset_solidkmers/barberi_officinarum_SP803280=#((A&.D&.E)-B-C)' \
  'Logex_results4upset_solidkmers/spontaneum_robustum_officinarum=#((B&.C&.D)-A-E)' \
  'Logex_results4upset_solidkmers/spontaneum_robustum_SP803280=#((B&.C&.E)-A-D)' \
  'Logex_results4upset_solidkmers/spontaneum_officinarum_SP803280=#((B&.D&.E)-A-C)' \
  'Logex_results4upset_solidkmers/robustum_officinarum_SP803280=#((C&.D&.E)-A-B)' \
  \
  'Logex_results4upset_solidkmers/barberi_spontaneum_robustum_officinarum=#((A&.B&.C&.D)-E)' \
  'Logex_results4upset_solidkmers/barberi_spontaneum_robustum_SP803280=#((A&.B&.C&.E)-D)' \
  'Logex_results4upset_solidkmers/barberi_spontaneum_officinarum_SP803280=#((A&.B&.D&.E)-C)' \
  'Logex_results4upset_solidkmers/barberi_robustum_officinarum_SP803280=#((A&.C&.D&.E)-B)' \
  'Logex_results4upset_solidkmers/spontaneum_robustum_officinarum_SP803280=#((B&.C&.D&.E)-A)' \
  \
  'Logex_results4upset_solidkmers/shared_all_five=#(A&.B&.C&.D&.E)' \
  solidkmers_barberi \
  solidkmers_spontaneum \
  solidkmers_robustum \
  solidkmers_officinarum \
  solidkmers_SP803280.19 > Logex_results4upset_solidkmers/Logex_results4upset_solidkmers.log 2> Logex_results4upset_solidkmers/Logex_results4upset_solidkmers.log
  touch Logex_results4upset_solidkmers/Logex_results4upset_solidkmers.done
  echo "1" > Logex_results4upset_solidkmers/Logex_results4upset_solidkmers.done
fi

if [[ ! -s Logex_results4upset_solidkmers/kmer_partitions_solidkmers.tsv ]]; then
  cd Logex_results4upset_solidkmers
  printf 'partition\tdistinct_kmers\n' > kmer_partitions_solidkmers.tsv
  for hist in *.hist; do
    partition=${hist%.hist}

    n=$(Histex -A "$hist" |
        awk '$1 == 1 {print $2}')

    printf '%s\t%s\n' "$partition" "${n:-0}" \
        >> kmer_partitions_solidkmers.tsv
  done
  python3 ../create_upsetplot.py kmer_partitions_solidkmers.tsv
  cd ../
fi

