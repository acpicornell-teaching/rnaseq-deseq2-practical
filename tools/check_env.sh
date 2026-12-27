#!/usr/bin/env bash
# Checks that the active environment has R and the main packages at the versions pinned in
# environment.yml, and that every package the analysis needs can be loaded.
# Usage: mamba activate deseq2 && bash tools/check_env.sh

set -euo pipefail

cd "$(dirname "$0")/.."

# The R in use must be the one of the active environment, not another R of the computer.
if [[ -z "${CONDA_PREFIX:-}" || "$(command -v Rscript || true)" != "${CONDA_PREFIX}/bin/Rscript" ]]; then
  echo "FAIL  the environment of the practical is not active. Activate it first: mamba activate deseq2"
  exit 1
fi

# Rscript with the packages of the environment only: a personal R library (~/R, ~/Library/R)
# may hold other versions and R would load those first.
r() {
  Rscript -e ".libPaths(.Library); $1" 2> /dev/null
}

status=0

# check <label> <package in environment.yml> <R expression that gives the version>
check() {
  local label="$1" package="$2" expression="$3" wanted found
  wanted="$(sed -n "s/^  - ${package}=\([^= ]*\).*/\1/p" environment.yml)"
  found="$(r "cat(as.character(${expression}))" || true)"
  if [[ -n "${wanted}" && "${found}" == "${wanted}"* ]]; then
    echo "ok    ${label} ${found}"
  else
    echo "FAIL  ${label}: expected ${wanted:-a version in environment.yml}, found '${found}'"
    status=1
  fi
}

check R r-base 'getRversion()'
check DESeq2 bioconductor-deseq2 'packageVersion("DESeq2")'
check clusterProfiler bioconductor-clusterprofiler 'packageVersion("clusterProfiler")'
check enrichplot bioconductor-enrichplot 'packageVersion("enrichplot")'
check org.Hs.eg.db bioconductor-org.hs.eg.db 'packageVersion("org.Hs.eg.db")'

# Every package the analysis loads, read from the script itself. No backslash in the R code:
# on macOS the launcher of R would eat one of each pair.
missing="$(r '
  code <- readLines("scripts/deseq2_analysis.R")
  first <- which(startsWith(code, "libraries <- c("))
  last <- first + which(endsWith(code[first:length(code)], ")"))[1] - 1
  libraries <- eval(parse(text = sub("^libraries <- ", "", paste(code[first:last], collapse = " "))))
  ok <- vapply(libraries, requireNamespace, logical(1), quietly = TRUE)
  cat(libraries[!ok])
' || echo "could not read the list")"
if [[ -z "${missing}" ]]; then
  echo "ok    all the packages of the analysis load"
else
  echo "FAIL  packages that do not load: ${missing}"
  status=1
fi

if [[ "${status}" -ne 0 ]]; then
  echo "The environment does not match environment.yml: create it again from locks/ (01_INSTALACION.md)."
fi
exit "${status}"
