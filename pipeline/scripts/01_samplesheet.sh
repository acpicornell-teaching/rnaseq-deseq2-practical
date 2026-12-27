#!/usr/bin/env bash
# Step 1: ask ENA for the runs of the study, keep three cell types and write the samplesheet
# of nf-core/rnaseq.
#
#   bash scripts/01_samplesheet.sh
#
# Writes: data/ena_runs.tsv    every run of the study, as ENA reports it
#         data/runs.tsv        the selected runs: sample, donor, cell type, URLs and MD5 sums
#         data/samplesheet.csv the input of nf-core/rnaseq
#         data/metadata.csv    the design table of the DESeq2 analysis: condition (cell type)
#                              and batch (donor) of every sample
#         data/da_samplesheet.csv  the same design, as nf-core/differentialabundance reads it
set -euo pipefail

study="PRJNA418779"                    # GEO GSE107011, Monaco et al. 2019
cell_types="Treg,CD4_naive,CD8_naive"  # as written in the sample titles of the study
expected_samples=12                    # 3 cell types x 4 donors

project_dir="$(cd "$(dirname "$0")/.." && pwd)"
data_dir="${project_dir}/data"
raw_dir="${data_dir}/raw"
mkdir -p "${data_dir}"

fields="run_accession,sample_title,library_layout,read_count,fastq_ftp,fastq_md5"
curl -sS --fail --retry 3 -o "${data_dir}/ena_runs.tsv" \
  "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${study}&result=read_run&fields=${fields}&format=tsv"

# Sample titles look like DZQV_CD4_naive_rep4: donor, cell type, replicate number.
awk -F'\t' -v OFS='\t' -v keep="${cell_types}" '
  BEGIN { n = split(keep, k, ","); for (i = 1; i <= n; i++) wanted[k[i]] = 1 }
  NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
  {
    m = split($col["sample_title"], t, "_")
    donor = t[1]
    cell_type = t[2]; for (i = 3; i < m; i++) cell_type = cell_type "_" t[i]
    if (!(cell_type in wanted)) next
    if ($col["library_layout"] != "PAIRED") { print "not paired-end: " $col["run_accession"] > "/dev/stderr"; exit 1 }
    split($col["fastq_ftp"], url, ";"); split($col["fastq_md5"], md5, ";")
    print cell_type "_" donor, $col["run_accession"], donor, cell_type, $col["read_count"],
          "ftp://" url[1], md5[1], "ftp://" url[2], md5[2]
  }' "${data_dir}/ena_runs.tsv" | sort -k4,4 -k3,3 > "${data_dir}/runs.body.tsv"

{ printf 'sample\trun\tdonor\tcell_type\tread_pairs\turl_1\tmd5_1\turl_2\tmd5_2\n'
  cat "${data_dir}/runs.body.tsv"; } > "${data_dir}/runs.tsv"
rm "${data_dir}/runs.body.tsv"

n_samples=$(tail -n +2 "${data_dir}/runs.tsv" | cut -f1 | sort -u | wc -l)
n_runs=$(tail -n +2 "${data_dir}/runs.tsv" | wc -l)
if [ "${n_samples}" -ne "${expected_samples}" ] || [ "${n_runs}" -ne "${expected_samples}" ]; then
  echo "Expected ${expected_samples} samples with one run each, found ${n_samples} samples in ${n_runs} runs" >&2
  exit 1
fi

# strandedness "auto": the pipeline infers it from the first reads of each sample.
{ echo "sample,fastq_1,fastq_2,strandedness"
  tail -n +2 "${data_dir}/runs.tsv" | awk -F'\t' -v d="${raw_dir}" \
    '{ print $1 "," d "/" $2 "_1.fastq.gz," d "/" $2 "_2.fastq.gz,auto" }'
} > "${data_dir}/samplesheet.csv"

{ echo '"","condition","batch"'
  tail -n +2 "${data_dir}/runs.tsv" | awk -F'\t' '{ printf "\"%s\",\"%s\",\"%s\"\n", $1, $4, $3 }'
} > "${data_dir}/metadata.csv"

{ echo "sample,condition,batch"
  tail -n +2 "${data_dir}/runs.tsv" | awk -F'\t' '{ print $1 "," $4 "," $3 }'
} > "${data_dir}/da_samplesheet.csv"

echo "Wrote ${n_samples} samples to ${data_dir}/samplesheet.csv, metadata.csv and da_samplesheet.csv"
