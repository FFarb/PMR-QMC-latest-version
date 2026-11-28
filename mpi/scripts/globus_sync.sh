#!/usr/bin/env bash
set -euo pipefail

# Globus automation helper:
# - Scans directory structure
# - Builds a transfer batch file
# - Submits transfer local->HPC or HPC->local
#
# Requires:
#   globus login
#   globus endpoint local-id
#
# Examples:
#   ./globus_sync.sh push \
#     --src-endpoint "$LOCAL_ENDPOINT_ID" \
#     --src-path "/path/to/local/project" \
#     --dst-endpoint "$HPC_ENDPOINT_ID" \
#     --dst-path "/project2/hen_48/Nikita/" \
#     --label "pmr-upload"
#
#   ./globus_sync.sh pull \
#     --src-endpoint "$HPC_ENDPOINT_ID" \
#     --src-path "/project2/hen_48/Nikita/" \
#     --dst-endpoint "$LOCAL_ENDPOINT_ID" \
#     --dst-path "/path/to/local/project_from_hpc" \
#     --label "pmr-download"

MODE="${1:-}"
if [[ "${MODE}" != "push" && "${MODE}" != "pull" ]]; then
  echo "Usage: $0 <push|pull> --src-endpoint <id> --src-path <path> --dst-endpoint <id> --dst-path <path> [--label <text>] [--dry-run]"
  exit 1
fi
shift

SRC_ENDPOINT=""
SRC_PATH=""
DST_ENDPOINT=""
DST_PATH=""
LABEL="globus-sync"
DRY_RUN=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --src-endpoint) SRC_ENDPOINT="$2"; shift 2 ;;
    --src-path) SRC_PATH="$2"; shift 2 ;;
    --dst-endpoint) DST_ENDPOINT="$2"; shift 2 ;;
    --dst-path) DST_PATH="$2"; shift 2 ;;
    --label) LABEL="$2"; shift 2 ;;
    --dry-run) DRY_RUN=1; shift 1 ;;
    *)
      echo "Unknown option: $1"
      exit 1
      ;;
  esac
done

if [[ -z "${SRC_ENDPOINT}" || -z "${SRC_PATH}" || -z "${DST_ENDPOINT}" || -z "${DST_PATH}" ]]; then
  echo "Missing required arguments."
  exit 1
fi

if ! command -v globus >/dev/null 2>&1; then
  echo "Error: globus CLI is not installed or not in PATH."
  exit 1
fi

TIMESTAMP="$(date +%Y%m%d_%H%M%S)"
WORKDIR=".globus_sync_${TIMESTAMP}"
mkdir -p "${WORKDIR}"

TREE_FILE="${WORKDIR}/tree.txt"
BATCH_FILE="${WORKDIR}/transfer_batch.txt"
JOB_FILE="${WORKDIR}/job.txt"

echo "[1/4] Scanning source structure..."
if [[ "${MODE}" == "push" ]]; then
  if [[ ! -d "${SRC_PATH}" ]]; then
    echo "Error: local source path does not exist: ${SRC_PATH}"
    exit 1
  fi
  # Local tree snapshot for audit
  find "${SRC_PATH}" -type f | sed "s|^${SRC_PATH%/}/||" | sort > "${TREE_FILE}"
else
  # Remote tree snapshot via Globus (non-recursive per call; we recurse using local queue)
  # For practicality, store a top-level listing and rely on recursive transfer for full tree.
  globus ls "${SRC_ENDPOINT}:${SRC_PATH}" > "${TREE_FILE}"
fi

echo "[2/4] Building transfer batch..."
if [[ "${MODE}" == "push" ]]; then
  # Transfer entire tree recursively from local to remote
  # Batch format: "<src_path> <dst_path>"
  printf "%s %s\n" "${SRC_PATH}" "${DST_PATH}" > "${BATCH_FILE}"
else
  # Transfer entire tree recursively from remote to local
  printf "%s %s\n" "${SRC_PATH}" "${DST_PATH}" > "${BATCH_FILE}"
fi

echo "[3/4] Preview"
echo "Mode         : ${MODE}"
echo "Source       : ${SRC_ENDPOINT}:${SRC_PATH}"
echo "Destination  : ${DST_ENDPOINT}:${DST_PATH}"
echo "Label        : ${LABEL}"
echo "Tree snapshot: ${TREE_FILE}"
echo "Batch file   : ${BATCH_FILE}"

if [[ ${DRY_RUN} -eq 1 ]]; then
  echo "[dry-run] No transfer submitted."
  exit 0
fi

echo "[4/4] Submitting Globus transfer..."
TRANSFER_CMD=(globus transfer
  "${SRC_ENDPOINT}:${SRC_PATH}"
  "${DST_ENDPOINT}:${DST_PATH}"
  --recursive
  --label "${LABEL}-${TIMESTAMP}"
  --sync-level checksum
  --jmespath "task_id"
  --format unix
)

TASK_ID="$("${TRANSFER_CMD[@]}")"
echo "${TASK_ID}" | tee "${JOB_FILE}"

echo "Submitted task: ${TASK_ID}"
echo "Track status with:"
echo "  globus task show ${TASK_ID}"
echo "  globus task wait ${TASK_ID} --polling-interval 30 --timeout 86400"
