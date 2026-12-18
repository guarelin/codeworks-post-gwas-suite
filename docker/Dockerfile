# Build context is docker/ only. Never COPY pipeline code here: Nextflow stages bin/ itself.
#
#   docker build -t guarelin/post-gwas-suite:<version> docker/
FROM mambaorg/micromamba:1.5.10

LABEL org.opencontainers.image.source="https://github.com/PMBB-Informatics-and-Genomics/post-gwas-suite"

COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml && micromamba clean -afy

# Tools on the image PATH so Singularity (no entrypoint activation) finds them.
ENV PATH=/opt/conda/bin:$PATH \
    MPLBACKEND=Agg \
    MPLCONFIGDIR=/tmp

COPY smoke.sh /usr/local/bin/nftk-smoke
RUN ["/bin/sh", "/usr/local/bin/nftk-smoke"]
