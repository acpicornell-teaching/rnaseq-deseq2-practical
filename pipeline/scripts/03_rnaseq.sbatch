#!/usr/bin/env bash
#SBATCH --job-name=gse107011_rnaseq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=72:00:00
#SBATCH --output=logs/%x_%j.log
#
# Step 3: nf-core/rnaseq, from FASTQ files to count matrices.
# This job only runs Nextflow; Nextflow sends every task to the queue as a job of its own.
# Submit from the project directory:
#
#   sbatch scripts/03_rnaseq.sbatch          (add --partition=<name> if your cluster needs it)
set -euo pipefail

export NXF_VER=26.04.7       # the Nextflow version, fixed
export NXF_ANSI_LOG=false    # plain log lines, readable in the SLURM log

project_dir="${SLURM_SUBMIT_DIR:-$PWD}"
# The values of this cluster: reference files, scratch folder, Nextflow configuration.
[ -s "${project_dir}/site.env" ] || { echo "Missing site.env: copy site.env.example and edit it" >&2; exit 1; }
# shellcheck source=/dev/null
source "${project_dir}/site.env"
: "${FASTA:?set it in site.env}" "${GTF:?set it in site.env}" "${WORK_ROOT:?set it in site.env}"
work_dir="${WORK_ROOT}/$(basename "${project_dir}")/work"   # intermediate files go to scratch

cd "${project_dir}"
# No srun before nextflow: one copy of Nextflow is enough, and srun starts one per CPU of the job.
nextflow run nf-core/rnaseq \
  -r               3.28.0 \
  --input          "${project_dir}/data/samplesheet.csv" \
  --outdir         "${project_dir}/out/rnaseq" \
  --fasta          "${FASTA}" \
  --gtf            "${GTF}" \
  --gencode \
  --remove_ribo_rna \
  --save_reference \
  -profile         singularity \
  ${CLUSTER_CONFIG:+-c "${CLUSTER_CONFIG}"} \
  -c               "${project_dir}/scripts/nextflow.config" \
  -work-dir        "${work_dir}" \
  -resume
