#!/usr/bin/env bash
#SBATCH --job-name=gse107011_gsea
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x_%j.log
#
# Step 5: GSEAPreranked on the DESeq2 table of one contrast, with the 50 hallmark gene sets
# of MSigDB. Needs the conda environment "gsea":
#
#   mamba create -n gsea -c conda-forge -c bioconda gsea=4.3.2
#
# Submit from the project directory:
#
#   sbatch scripts/05_gsea.sbatch          (add --partition=<name> if your cluster needs it)
set -euo pipefail

contrast="Treg_vs_CD4_naive"
project_dir="${SLURM_SUBMIT_DIR:-$PWD}"
table="${project_dir}/out/differentialabundance/tables/differential/rnaseq/${contrast}_GSE107011_deseq2.annotated.tsv"
msigdb="2026.2.Hs"
gene_sets="${project_dir}/data/msigdb/h.all.v${msigdb}.symbols.gmt"
out_dir="${project_dir}/out/gsea"
mkdir -p "${out_dir}" "$(dirname "${gene_sets}")"

# The gene sets: the 50 hallmarks, with gene symbols.
[ -s "${gene_sets}" ] || curl -sS --fail --retry 3 -o "${gene_sets}" \
  "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/${msigdb}/$(basename "${gene_sets}")"

# The ranked list: one line per gene symbol with the sign of the fold change times
# -log10(p-value). A symbol that names several genes keeps its strongest value.
awk -F"\t" -v OFS="\t" '
  NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
  $col["pvalue"] != "NA" && $col["gene_name"] != "NA" {
    m = -log($col["pvalue"]) / log(10)
    if ($col["log2FoldChange"] < 0) m = -m
    g = $col["gene_name"]
    if (!(g in best) || (m < 0 ? -m : m) > (best[g] < 0 ? -best[g] : best[g])) best[g] = m
  }
  END { for (g in best) print g, best[g] }' "${table}" | sort -t "$(printf "\t")" -k2,2gr > "${out_dir}/${contrast}.rnk"

# shellcheck source=/dev/null
source "$(conda info --base 2>/dev/null || echo "${HOME}/miniforge3")/etc/profile.d/conda.sh"
conda activate gsea
gsea-cli GSEAPreranked \
  -gmx            "${gene_sets}" \
  -rnk            "${out_dir}/${contrast}.rnk" \
  -collapse       No_Collapse \
  -nperm          1000 \
  -scoring_scheme weighted \
  -set_min        15 \
  -set_max        500 \
  -rnd_seed       20261227 \
  -plot_top_x     50 \
  -rpt_label      "${contrast}" \
  -zip_report     false \
  -out            "${out_dir}"
