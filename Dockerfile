# Fallback for a computer where the environment of 01_INSTALACION.md cannot be installed:
# the same R and packages, from the same lock file, inside a container.
#
# The image holds the software only. The folder of the practical (guide, script, data) is
# mounted when the container starts, and the results are written back to it:
#
#   docker build --platform linux/amd64 -t deseq2-practical .
#   docker run --rm -it --platform linux/amd64 --user "$(id -u):$(id -g)" \
#       -v "$PWD":/practical deseq2-practical Rscript scripts/deseq2_analysis.R
#
# linux/amd64 only: it is the Linux platform that has a lock file. On an Apple Silicon Mac
# Docker runs it under emulation, which is slower. Give --platform to both commands there:
# an image built without it is not found by a run that asks for it.
FROM --platform=linux/amd64 mambaorg/micromamba:2.10.0@sha256:e1476182cd40eb1f7c0cfae4adec9bfd78f3d7f05c61368306abfdc8939c1198

LABEL org.opencontainers.image.source="https://github.com/acpicornell-teaching/rnaseq-deseq2-practical" \
      org.opencontainers.image.description="R and the packages of the DESeq2 practical, from locks/conda-linux-64.lock" \
      org.opencontainers.image.licenses="MIT"

# The packages go to the base environment, which the entrypoint of the image activates.
COPY --chown=$MAMBA_USER:$MAMBA_USER locks/conda-linux-64.lock /tmp/conda-linux-64.lock
RUN micromamba install --yes --name base --file /tmp/conda-linux-64.lock \
    && micromamba clean --all --yes \
    && rm /tmp/conda-linux-64.lock

# The container runs as the user of the host (--user), who has no home directory in the image:
# R and the font cache write their temporary files here instead.
ENV HOME=/tmp

WORKDIR /practical
CMD ["R"]
