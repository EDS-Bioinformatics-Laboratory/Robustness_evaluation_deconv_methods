#!/usr/bin/env bash
set -euo pipefail

# Usage:
# bash Execute_python_based_methods.sh 1 rm0 2
# bash Execute_python_based_methods.sh 1 rm1 2

st_index="${1:?Missing ST dataset index}"
scenario="${2:?Missing scenario}"
max_jobs="${3:-2}"

case "$scenario" in
  rm0)  n_refs=1  ;;
  rm1)  n_refs=14 ;;
  rm2)  n_refs=3  ;;
  rm3)  n_refs=2  ;;
  rm11) n_refs=2  ;;
  rm12) n_refs=3  ;;
  *) echo "Unsupported scenario: $scenario" >&2; exit 1 ;;
esac

st="../../2_Simulating_ST_data/Results/Spatial_Data/"
sc_ref="../../1_Generate_sc_ref_data/Results/${scenario}/"
decon_results="../Results/${scenario}/"
log_dir="../logs"

mkdir -p "${log_dir}"

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

run_one_ref() {
  local ref_idx="$1"
  local tag="${scenario}_${ref_idx}_${st_index}"

  echo "Starting Python methods: scenario=${scenario}, ref=${ref_idx}, st=${st_index}"

  CUDA_VISIBLE_DEVICES=0 python3 Cell2Location.py "${st_index}" "${ref_idx}" "${st}" "${sc_ref}" "${decon_results}" \
    > "${log_dir}/Cell2Location_${tag}.txt" 2>&1 &
  local pid1=$!

  CUDA_VISIBLE_DEVICES=1 python3 Stereoscope.py "${st_index}" "${ref_idx}" "${st}" "${sc_ref}" "${decon_results}" \
    > "${log_dir}/Stereoscope_${tag}.txt" 2>&1 &
  local pid2=$!

  wait "${pid1}" "${pid2}"

  echo "Finished Python methods: scenario=${scenario}, ref=${ref_idx}, st=${st_index}"
}

throttle_jobs() {
  while [ "$(jobs -rp | wc -l | tr -d ' ')" -ge "${max_jobs}" ]; do
    sleep 2
  done
}

for ref_idx in $(seq 1 "${n_refs}"); do
  throttle_jobs
  run_one_ref "${ref_idx}" &
done

wait
echo "All Python-based methods completed for scenario=${scenario}, st=${st_index}"