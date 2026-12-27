#!/usr/bin/env bash
#SBATCH --job-name=gse107011_download
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=24:00:00
#SBATCH --output=logs/%x_%j.log
#
# Step 2: download the FASTQ files listed in data/runs.tsv from ENA and check their MD5 sums.
# Submit from the project directory:
#
#   sbatch scripts/02_download.sbatch          (add --partition=<name> if your cluster needs it)
#
# Files already downloaded and verified are skipped, so the job can be submitted again.
set -euo pipefail

project_dir="${SLURM_SUBMIT_DIR:-$PWD}"
runs="${project_dir}/data/runs.tsv"
raw_dir="${project_dir}/data/raw"
[ -s "${runs}" ] || { echo "Missing ${runs}: run scripts/01_samplesheet.sh first" >&2; exit 1; }
mkdir -p "${raw_dir}"

fetch() {
  local url="$1" md5="$2" out
  out="${raw_dir}/$(basename "${url}")"
  if [ -s "${out}" ] && echo "${md5}  ${out}" | md5sum --check --status; then
    echo "ok (already there)  $(basename "${out}")"
    return 0
  fi
  # -c resumes a partial file; a dropped connection is retried up to 20 times.
  wget --no-verbose -c --tries=20 --waitretry=30 -O "${out}.part" "${url}" \
    || { echo "Download failed: ${url}" >&2; return 1; }
  if ! echo "${md5}  ${out}.part" | md5sum --check --status; then
    echo "MD5 mismatch, file removed: ${url}" >&2
    rm -f "${out}.part"
    return 1
  fi
  mv "${out}.part" "${out}"
  echo "ok  $(basename "${out}")"
}
export -f fetch
export raw_dir

# One line per file (URL and MD5), two downloads at a time (ENA refuses many connections at once).
# shellcheck disable=SC2016  # $0 and $1 belong to the inner bash
tail -n +2 "${runs}" | awk -F'\t' '{ print $6, $7; print $8, $9 }' \
  | xargs -P "${SLURM_CPUS_PER_TASK:-2}" -n 2 bash -c 'fetch "$0" "$1"'

n_expected=$(( 2 * $(tail -n +2 "${runs}" | wc -l) ))
n_found=$(find -L "${raw_dir}" -name '*.fastq.gz' | wc -l)   # -L: data/raw may be a link
echo "FASTQ files: ${n_found} of ${n_expected}"
[ "${n_found}" -eq "${n_expected}" ]
