###############################################################################
# Serial execution of all deconvolution methods for baseline scenario (rm0)
# with repeated runs for runtime averaging.
#
# Run this script from:
#   3_ST_methods/Code/
#
# Output:
#   - Per-run runtime CSV:
#       ../Results/rm0/runtime_runs_baseline_ST<idx>_rm0.csv
#   - Average runtime CSV:
#       ../Results/rm0/runtime_average_baseline_ST<idx>_rm0.csv
#   - Log files:
#       logs/<method>_rm0_ST<idx>_run<run>.log
#
# Notes:
#   - Baseline scenario = rm0
#   - For rm0, there is only 1 SC reference dataset
###############################################################################

# ----------------------------- user settings ---------------------------------
ST_INDEX=1
SCENARIO="rm0"
N_RUNS=5

# rm0 settings
R_SC_REF_INDEX=1
PY_TOTAL_SC_REFS=1

ST_PATH="../../2_Simulating_ST_data/Results/Spatial_Data/"
SC_REF_PATH="../../1_Generate_sc_ref_data/Results/${SCENARIO}/"
RESULTS_PATH="../Results/${SCENARIO}/"

LOG_DIR="logs"
RUN_CSV="${RESULTS_PATH}/runtime_runs_baseline_ST${ST_INDEX}_${SCENARIO}.csv"
AVG_CSV="${RESULTS_PATH}/runtime_average_baseline_ST${ST_INDEX}_${SCENARIO}.csv"
# -----------------------------------------------------------------------------

# check directories exist
if [ ! -d "${LOG_DIR}" ]; then
  echo "Error: ${LOG_DIR} directory does not exist."
  exit 1
fi

if [ ! -d "${RESULTS_PATH}" ]; then
  echo "Error: ${RESULTS_PATH} directory does not exist."
  exit 1
fi

# fresh per-run csv
echo "method,run,status,st_index,scenario,start_time,end_time,elapsed_seconds,log_file" > "${RUN_CSV}"

run_and_time() {
  method="$1"
  run_id="$2"
  shift 2

  log_file="${LOG_DIR}/${method}_${SCENARIO}_ST${ST_INDEX}_run${run_id}.log"

  start_human="$(date '+%Y-%m-%d %H:%M:%S')"
  start_epoch="$(date +%s)"

  echo "[${start_human}] Starting ${method} | run ${run_id}"

  # rewrite log file for this run
  "$@" > "${log_file}" 2>&1
  exit_code=$?

  end_human="$(date '+%Y-%m-%d %H:%M:%S')"
  end_epoch="$(date +%s)"
  elapsed=$((end_epoch - start_epoch))

  if [ "${exit_code}" -eq 0 ]; then
    status="OK"
    echo "[${end_human}] Finished ${method} | run ${run_id} | ${elapsed} sec"
  else
    status="FAIL"
    echo "[${end_human}] ${method} failed | run ${run_id} | ${elapsed} sec | see ${log_file}"
  fi

  echo "${method},${run_id},${status},${ST_INDEX},${SCENARIO},${start_human},${end_human},${elapsed},${log_file}" >> "${RUN_CSV}"

  return "${exit_code}"
}

echo "Running all methods serially for baseline scenario ${SCENARIO}, ST dataset ${ST_INDEX}"
echo "Number of runs per method: ${N_RUNS}"
echo "Per-run CSV: ${RUN_CSV}"
echo "Average CSV: ${AVG_CSV}"
echo

for run_id in $(seq 1 "${N_RUNS}"); do
  echo "=============================="
  echo "Starting run ${run_id} of ${N_RUNS}"
  echo "=============================="

  # ------------------------------- R methods ---------------------------------
  run_and_time "CARD" "${run_id}" \
    Rscript CARD.R \
    "${ST_INDEX}" "${R_SC_REF_INDEX}" "${ST_PATH}" "${SC_REF_PATH}" "${RESULTS_PATH}"

  run_and_time "RCTD" "${run_id}" \
    Rscript RCTD.R \
    "${ST_INDEX}" "${R_SC_REF_INDEX}" "${ST_PATH}" "${SC_REF_PATH}" "${RESULTS_PATH}"

  run_and_time "Seurat" "${run_id}" \
    Rscript Seurat.R \
    "${ST_INDEX}" "${R_SC_REF_INDEX}" "${ST_PATH}" "${SC_REF_PATH}" "${RESULTS_PATH}"

  run_and_time "SPOTlight" "${run_id}" \
    Rscript SPOTlight.R \
    "${ST_INDEX}" "${R_SC_REF_INDEX}" "${ST_PATH}" "${SC_REF_PATH}" "${RESULTS_PATH}"

  run_and_time "SCDC" "${run_id}" \
    Rscript SCDC.R \
    "${ST_INDEX}" "${R_SC_REF_INDEX}" "${ST_PATH}" "${SC_REF_PATH}" "${RESULTS_PATH}"

  run_and_time "MuSiC" "${run_id}" \
    Rscript MuSiC.R \
    "${ST_INDEX}" "${R_SC_REF_INDEX}" "${ST_PATH}" "${SC_REF_PATH}" "${RESULTS_PATH}"

  # ----------------------------- Python methods ------------------------------
  run_and_time "Cell2Location" "${run_id}" \
    python3 Cell2Location.py \
    "${ST_INDEX}" "${PY_TOTAL_SC_REFS}" "${ST_PATH}" "${SC_REF_PATH}" "${RESULTS_PATH}"

  run_and_time "Stereoscope" "${run_id}" \
    python3 Stereoscope.py \
    "${ST_INDEX}" "${PY_TOTAL_SC_REFS}" "${ST_PATH}" "${SC_REF_PATH}" "${RESULTS_PATH}"

  echo
done

# --------------------------- average runtime table ----------------------------
awk -F',' '
BEGIN {
  OFS=","
  print "method,n_successful_runs,average_elapsed_seconds"
}
NR > 1 {
  if ($3 == "OK") {
    sum[$1] += $8
    n[$1] += 1
  }
}
END {
  methods[1]="CARD"
  methods[2]="RCTD"
  methods[3]="Seurat"
  methods[4]="SPOTlight"
  methods[5]="SCDC"
  methods[6]="MuSiC"
  methods[7]="Cell2Location"
  methods[8]="Stereoscope"

  for (i = 1; i <= 8; i++) {
    m = methods[i]
    if (n[m] > 0) {
      printf "%s,%d,%.6f\n", m, n[m], sum[m] / n[m]
    } else {
      printf "%s,0,NA\n", m
    }
  }
}
' "${RUN_CSV}" > "${AVG_CSV}"

echo "All runs completed."
echo "Per-run runtime table: ${RUN_CSV}"
echo "Average runtime table: ${AVG_CSV}"