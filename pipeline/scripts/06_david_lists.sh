#!/usr/bin/env bash
# Step 6: the two gene lists for DAVID (https://davidbioinformatics.nih.gov), from the
# tables of step 4.
#
#   bash scripts/06_david_lists.sh
#
# Writes: data/david/Treg_vs_CD4_naive_DEG.txt  the differentially expressed genes of the
#                                               contrast (padj <= 0.05 and a two-fold change)
#         data/david/tested_genes.txt           every gene tested: the background
#
# Both hold one gene symbol per line. In DAVID, upload the first as a gene list and the
# second as a background, with the identifier OFFICIAL_GENE_SYMBOL and the species Homo sapiens.
set -euo pipefail

contrast="Treg_vs_CD4_naive"
project_dir="$(cd "$(dirname "$0")/.." && pwd)"
tables="${project_dir}/out/differentialabundance/tables/differential/rnaseq"
annotated="${tables}/${contrast}_GSE107011_deseq2.annotated.tsv"      # every gene tested
filtered="${tables}/${contrast}_GSE107011.deseq2.results_filtered.tsv"  # the genes that pass
out_dir="${project_dir}/data/david"
for table in "${annotated}" "${filtered}"; do
  [ -s "${table}" ] || { echo "Missing ${table}: run scripts/04_differentialabundance.sbatch first" >&2; exit 1; }
done
mkdir -p "${out_dir}"

# The background: the gene names of the annotated table.
awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next } { print $col["gene_name"] }' \
  "${annotated}" | LC_ALL=C sort -u > "${out_dir}/tested_genes.txt"

# The list: the filtered table has gene identifiers; their names come from the annotated one.
awk -F'\t' '
  FNR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
  NR == FNR { name[$col["gene_id"]] = $col["gene_name"]; next }
  { print name[$col["gene_id"]] }' "${annotated}" "${filtered}" \
  | LC_ALL=C sort -u > "${out_dir}/${contrast}_DEG.txt"

echo "Wrote $(( $(wc -l < "${out_dir}/${contrast}_DEG.txt") )) genes to ${out_dir}/${contrast}_DEG.txt"
echo "Wrote $(( $(wc -l < "${out_dir}/tested_genes.txt") )) genes to ${out_dir}/tested_genes.txt"
