#!/bin/bash
# Tum adimlari zincirleyerek gonderir. Yarida kalirsa tekrar calistirin: biten isler atlanir.
set -euo pipefail
export KOD=$(cd "$(dirname "$0")" && pwd)
export W=${W:-/arf/scratch/$USER/antik_wg}
mkdir -p $W/log
S(){ sbatch --parsable --export=ALL --kill-on-invalid-dep=yes -N 1 -n 1 -o $W/log/%x_%A_%a.out "$@"; }
P=$KOD/pipeline.sh
j1=$(S -J hazirlik -p debug  -c 16 -t 4:00:00 $P hazirlik)
j2=$(S -J indeks   -p barbun -c 40 -t 1-00:00:00 -d afterok:$j1 $P indeks)
j3=$(S -J gercek   -p debug  -c 16 -t 4:00:00    -d afterok:$j1 $P gercek)
j4=$(S -J simule   -p orfoz  -c 56 -t 1-00:00:00 -d afterok:$j1 $P simule)
j5=$(S -J genotip  -p orfoz  -c 56 -t 12:00:00 --array=0-14%5 -d afterok:$j2:$j3:$j4 $P genotip)
j6=$(S -J puan     -p orfoz  -c 56 -t 12:00:00   -d afterok:$j5 $P puan)
echo "Gonderildi: $j1 $j2 $j3 $j4 $j5 $j6   (izle: squeue -u $USER)"
