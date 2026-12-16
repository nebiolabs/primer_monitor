#!/usr/bin/env bash

# usage: download_ncbi_virus.sh TAXON_ID OUTPUT_ZIP
#
# Downloads the complete, human-host NCBI Datasets virus genome package for one taxon, retrying
# with exponential backoff. NCBI sometimes stalls ~4.5 min then truncates the stream, which the
# client reports as "invalid zip archive"; this is server-side, even for small requests.
#
# Env: NCBI_DOWNLOAD_ATTEMPTS (3), NCBI_DOWNLOAD_BACKOFF (120s, doubling), NCBI_DOWNLOAD_TIMEOUT (3h/try)
#
# Exit: 0 ok; 75 (EX_TEMPFAIL) NCBI failure on every attempt, not retried by summarize_variants.nf;
#       otherwise the last `datasets` exit status.

set -u

taxon_id=${1:?usage: download_ncbi_virus.sh TAXON_ID OUTPUT_ZIP}
output_zip=${2:?usage: download_ncbi_virus.sh TAXON_ID OUTPUT_ZIP}

attempts=${NCBI_DOWNLOAD_ATTEMPTS:-3}
backoff=${NCBI_DOWNLOAD_BACKOFF:-120}
limit=${NCBI_DOWNLOAD_TIMEOUT:-3h}
readonly EX_TEMPFAIL=75

log() { echo "$(date +'%b %d %H:%M:%S') - download_ncbi_virus: $*" >&2; }

err_file=$(mktemp "${TMPDIR:-/tmp}/download_ncbi_virus.XXXXXX") || exit 1
trap 'rm -f "$err_file"' EXIT

last_status=1
ncbi_side=false

for ((attempt = 1; attempt <= attempts; attempt++)); do
  rm -f "$output_zip"
  # --no-progressbar: the progress bar otherwise writes megabytes of control characters to the log
  timeout "$limit" datasets download virus genome taxon "$taxon_id" \
    --complete-only --host human --filename "$output_zip" --no-progressbar 2> "$err_file"
  last_status=$?
  cat "$err_file" >&2

  if (( last_status == 0 )); then
    # a clean exit with a damaged archive is the same NCBI problem, so verify before trusting it
    if unzip -tq "$output_zip" > /dev/null 2>&1; then
      exit 0
    fi
    log "attempt $attempt/$attempts for taxon $taxon_id: archive failed integrity check"
    last_status=1
    ncbi_side=true
  elif (( last_status == 124 )); then
    log "attempt $attempt/$attempts for taxon $taxon_id: no result after $limit"
    ncbi_side=true
  elif grep -q "invalid zip archive" "$err_file"; then
    log "attempt $attempt/$attempts for taxon $taxon_id: NCBI returned a truncated zip (invalid zip archive)"
    ncbi_side=true
  else
    log "attempt $attempt/$attempts for taxon $taxon_id: datasets exited with status $last_status"
    ncbi_side=false
  fi

  if (( attempt < attempts )); then
    log "waiting ${backoff}s before retrying"
    sleep "$backoff"
    backoff=$(( backoff * 2 ))
  fi
done

rm -f "$output_zip"
if $ncbi_side; then
  log "ERROR: NCBI Datasets failed for taxon $taxon_id on all $attempts attempts. This is an NCBI-side" \
    "problem (truncated download or timeout), not a primer_monitor bug. Try again later."
  exit "$EX_TEMPFAIL"
fi
log "ERROR: datasets failed for taxon $taxon_id on all $attempts attempts (last exit status $last_status)"
exit "$last_status"
