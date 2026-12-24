#!/bin/zsh
# usage: sweep.sh JOBS THREADS "tag case args..." ...  -> raw/<tag>.json.gz, logs/<tag>.txt
export VECLIB_MAXIMUM_THREADS=2 OMP_NUM_THREADS=2 PYTHONDONTWRITEBYTECODE=1; cd ${0:A:h}; J=$1; export T=$2; shift 2
printf '%s\n' "$@" | xargs -P $J -L 1 zsh -c '.venv/bin/python -B solve_opf_sos.py "$@" --threads $T --out raw/$0.json.gz > logs/$0.txt 2>&1'
