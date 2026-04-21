#!/usr/bin/env bash
set -euo pipefail

# Usage:
# bash Run_all_scenarios.sh 1 2 2
#
# Args:
#   $1 = ST dataset index
#   $2 = R max_jobs   (default 2)
#   $3 = Python max_jobs (default 2)

st_index="${1:-1}"
r_max_jobs="${2:-2}"
py_max_jobs="${3:-2}"

scenarios=(rm0 rm1 rm2 rm3 rm11 rm12)

mkdir -p ../logs

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

echo "Starting all scenarios at $(date)"
echo "ST index: ${st_index}"
echo "R max_jobs: ${r_max_jobs}"
echo "Python max_jobs: ${py_max_jobs}"

for scenario in "${scenarios[@]}"; do
  echo "=================================================="
  echo "Starting scenario ${scenario} at $(date)"
  echo "=================================================="

  bash Execute_R_based_methods.sh "${st_index}" "${scenario}" "${r_max_jobs}" \
    > "../logs/master_R_${scenario}_${st_index}.log" 2>&1 &
  r_pid=$!

  bash Execute_python_based_methods.sh "${st_index}" "${scenario}" "${py_max_jobs}" \
    > "../logs/master_PY_${scenario}_${st_index}.log" 2>&1 &
  py_pid=$!

  wait "${r_pid}" "${py_pid}"

  echo "Finished scenario ${scenario} at $(date)"
done

echo "All scenarios finished at $(date)"