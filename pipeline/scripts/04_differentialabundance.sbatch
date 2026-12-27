#!/usr/bin/env bash
#SBATCH --job-name=gse107011_diffabundance
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%j.log
#
# Step 4: nf-core/differentialabundance, from the count matrices to the differential
# expression tables and the report. Submit from the project directory:
#
#   sbatch scripts/04_differentialabundance.sbatch          (add --partition=<name> if needed)
set -euo pipefail

export NXF_VER=26.04.7       # the Nextflow version, fixed
export NXF_ANSI_LOG=false    # plain log lines, readable in the SLURM log

project_dir="${SLURM_SUBMIT_DIR:-$PWD}"
# The values of this cluster: reference files, scratch folder, Nextflow configuration.
[ -s "${project_dir}/site.env" ] || { echo "Missing site.env: copy site.env.example and edit it" >&2; exit 1; }
# shellcheck source=/dev/null
source "${project_dir}/site.env"
: "${GTF:?set it in site.env}" "${WORK_ROOT:?set it in site.env}"
work_dir="${WORK_ROOT}/$(basename "${project_dir}")/work_differentialabundance"
matrices="${project_dir}/out/rnaseq/star_salmon"

# The gene filter (10 counts or more in at least 4 samples) is in
# scripts/differentialabundance_params.yaml.

cd "${project_dir}"
nextflow run nf-core/differentialabundance \
  -r                        2.0.0 \
  --input                   "${project_dir}/data/da_samplesheet.csv" \
  --contrasts               "${project_dir}/data/contrasts.csv" \
  --matrix                  "${matrices}/salmon.merged.gene_counts.tsv" \
  --feature_length_matrix   "${matrices}/salmon.merged.gene_lengths.tsv" \
  --gtf                     "${GTF}" \
  --features_metadata_cols  gene_id,gene_name,gene_type \
  --study_name              GSE107011 \
  --outdir                  "${project_dir}/out/differentialabundance" \
  -params-file              "${project_dir}/scripts/differentialabundance_params.yaml" \
  -profile                  rnaseq,singularity \
  ${CLUSTER_CONFIG:+-c "${CLUSTER_CONFIG}"} \
  -work-dir                 "${work_dir}" \
  -resume
