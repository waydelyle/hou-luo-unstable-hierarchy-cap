#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 PYTHONDONTWRITEBYTECODE=1
./prove.sh "$@"
exec "${PYTHON:-python3}" -B -u bonus.py "$@"
