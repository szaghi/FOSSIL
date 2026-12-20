#!/usr/bin/env bash
# End-to-end FOSSIL V&V dataset, markdown table, and figure pipeline.
# Builds and runs `fossil_val_amos` on CPU (`validation-gnu`) and optionally on
# OpenACC GPU (`tests-nvidia-amos --varset local_nvf`), then regenerates
# `docs/verification/_tables/*.md` and `docs/public/verification/*.png`.
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "${ROOT_DIR}"

REPORT_DIR="${FOSSIL_REPORT_DIR:-${ROOT_DIR}/exe-validation/report}"
RUN_GPU=0
RUN_TABLES=1
RUN_FIGURES=1

while [[ $# -gt 0 ]]; do
   case "$1" in
      --report-dir)
         REPORT_DIR="$2"
         shift 2
         ;;
      --gpu)
         RUN_GPU=1
         shift
         ;;
      --no-tables)
         RUN_TABLES=0
         shift
         ;;
      --no-figures)
         RUN_FIGURES=0
         shift
         ;;
      *)
         echo "Unknown option: $1" >&2
         echo "Usage: $0 [--report-dir DIR] [--gpu] [--no-tables] [--no-figures]" >&2
         exit 2
         ;;
   esac
done

mkdir -p "${REPORT_DIR}"

if [[ "${RUN_GPU}" -eq 1 ]]; then
   echo "[run_vv_report] Cleaning compiler artifacts before nvfortran OpenACC build..."
   rm -rf exe mod obj
   echo "[run_vv_report] Building tests-nvidia-amos --varset local_nvf..."
   fobis build --mode tests-nvidia-amos --varset local_nvf
   echo "[run_vv_report] Running ./exe/fossil_val_amos on GPU (CUDA_VISIBLE_DEVICES=${CUDA_VISIBLE_DEVICES:-0})..."
   CUDA_VISIBLE_DEVICES="${CUDA_VISIBLE_DEVICES:-0}" ./exe/fossil_val_amos "${REPORT_DIR}"
   rm -rf exe mod obj
fi

echo "[run_vv_report] Building validation-gnu target fossil_val_amos.f90..."
rm -rf mod obj exe-validation/mod exe-validation/obj
fobis build --mode validation-gnu -t fossil_val_amos.f90
echo "[run_vv_report] Running ./exe-validation/fossil_val_amos on CPU..."
./exe-validation/fossil_val_amos "${REPORT_DIR}"

PYTHON_BIN="python3"
if [[ -x "/home/stefano/fortran/AMOS/python/.venv/bin/python" ]]; then
   PYTHON_BIN="/home/stefano/fortran/AMOS/python/.venv/bin/python"
fi

if [[ "${RUN_TABLES}" -eq 1 && -f "${ROOT_DIR}/docs/scripts/make_vv_tables.py" ]]; then
   echo "[run_vv_report] Generating VitePress markdown tables from ${REPORT_DIR}..."
   "${PYTHON_BIN}" "${ROOT_DIR}/docs/scripts/make_vv_tables.py" --report-dir "${REPORT_DIR}"
fi

if [[ "${RUN_FIGURES}" -eq 1 && -f "${ROOT_DIR}/docs/scripts/make_vv_figures.py" ]]; then
   echo "[run_vv_report] Generating light/dark V&V figures from ${REPORT_DIR}..."
   "${PYTHON_BIN}" "${ROOT_DIR}/docs/scripts/make_vv_figures.py" --report-dir "${REPORT_DIR}"
fi

echo "[run_vv_report] Completed successfully (CSVs in ${REPORT_DIR})."
