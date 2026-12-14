#!/bin/bash
# Runs the ported chain and the parity check against the archived expediente, in one queue.
# Usage (from anywhere): ./run_parity.sh <stamp> <stage>...    stages: ta | r | cascade
#   ta      Python chain on the ARCHIVED R forecasts (T-A) + LP curves (T-C)
#   r       preparar.R -> panel (T-0), distribuciones.R + evaluacion.R (T-B)
#   cascade Python chain on the NEW R forecasts (T-A in cascade)
# Always ends with code/check_parity.py over everything present in results/_runs/<stamp>/.
# Env: P12_EXP = root of the archived project-12 expediente (read only; not distributed). Required.
set -euo pipefail
cd "$(dirname "$0")"
STAMP="$1"; shift
EXP="${P12_EXP:?set P12_EXP to the archived expediente root (not distributed; use run_all.sh instead)}"
REF_RUN="$EXP/resultados/portafolio_implementacion/20260927T192032509875Z"
RUN="results/_runs/$STAMP"; mkdir -p "$RUN"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
pychain() { # $1 = folder with resultados/ (P12_OLD), $2 = output phase folder
  export P12_OLD="$1" P12_PHASE="$2"; mkdir -p "$2"
  echo "$(date '+%F %H:%M:%S %Z') calibration12"; python3 code/calibration12.py "$2/calibration12"
  echo "$(date '+%F %H:%M:%S %Z') tails_stability12"; python3 code/tails_stability12.py "$2/colas_estabilidad" "$2"
  echo "$(date '+%F %H:%M:%S %Z') cotas_cuantiles (E01)"; rm -rf "$2/E01"; python3 code/cotas_cuantiles.py "$2/E01"
  echo "$(date '+%F %H:%M:%S %Z') descomponer_wis (E02)"; rm -rf "$2/E02"; python3 code/descomponer_wis.py "$2/E02"
}
for st in "$@"; do
  case "$st" in
    ta) pychain "$REF_RUN" "$RUN/ta"
        echo "$(date '+%F %H:%M:%S %Z') curves12"; P12_OLD="$REF_RUN" python3 code/curves12.py "$RUN/ta/curves12" ;;
    r)  rm -rf "$RUN/r"; mkdir -p "$RUN/r/resultados"
        for stage in preparacion distribuciones evaluacion; do
          echo "$(date '+%F %H:%M:%S %Z') R $stage"; Rscript code/run_r.R "$stage" "$RUN/r/resultados"
        done ;;
    cascade) pychain "$PWD/$RUN/r" "$RUN/cascade" ;;
    *) echo "unknown stage $st"; exit 2 ;;
  esac
done
echo "$(date '+%F %H:%M:%S %Z') check_parity"
python3 code/check_parity.py --run "$RUN" --exp "$EXP" --negative-controls
