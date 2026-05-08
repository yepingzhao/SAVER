#!/usr/bin/env bash
set -euo pipefail

PROJECT_DIR="${PROJECT_DIR:-/usr/commondata/public/zhaoyeping/projects/DenoIST}"
LOG_DIR="${LOG_DIR:-${PROJECT_DIR}/logs}"
CONDA_ENV="${CONDA_ENV:-denoist-r}"

mkdir -p "${LOG_DIR}"
cd "${PROJECT_DIR}"

timestamp="$(date +%Y%m%d_%H%M%S)"
log_file="${LOG_DIR}/denoist_mixed.${timestamp}.log"

if [[ -n "${CONDA_ENV}" ]]; then
  if ! command -v conda >/dev/null 2>&1; then
    echo "conda is not available, but CONDA_ENV=${CONDA_ENV} was requested" >&2
    exit 1
  fi

  conda_base="$(conda info --base)"
  # shellcheck disable=SC1091
  source "${conda_base}/etc/profile.d/conda.sh"
  conda activate "${CONDA_ENV}"
fi

echo "Starting DenoIST mixed run"
echo "Project directory: ${PROJECT_DIR}"
echo "Log file: ${log_file}"
echo "Conda environment: ${CONDA_ENV:-disabled}"
echo "Rscript: $(command -v Rscript)"
echo "H5AD: ${DENOIST_H5AD:-data/mixed/mixed_maped.h5ad}"
echo "GEM: ${DENOIST_GEM:-data/mixed/mixed_maped.gem}"
echo "Output directory: ${DENOIST_OUT_DIR:-data/mixed/denoist_results}"
echo "Cores: ${DENOIST_CORES:-4}"

if Rscript run_denoist_mixed.R > "${log_file}" 2>&1; then
  echo "DenoIST mixed run finished"
  echo "Log file: ${log_file}"
else
  status=$?
  echo "DenoIST mixed run failed with exit code ${status}" >&2
  echo "Last 80 log lines from ${log_file}:" >&2
  tail -n 80 "${log_file}" >&2 || true
  exit "${status}"
fi
