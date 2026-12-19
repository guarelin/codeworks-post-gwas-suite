# MAGMA gene / gene-set analysis. Build context is docker/magma/ only.
#
#   docker build -t guarelin/post-gwas-suite-magma:<version> docker/magma/
# The binary comes from the CTG website at build time (https://ctg.cncr.nl/software/magma); it is not redistributed.
FROM mambaorg/micromamba:1.5.10

ARG MAGMA_URL=https://ctg.cncr.nl/software/MAGMA/prog/magma_v1.10.zip
LABEL org.opencontainers.image.source="https://github.com/guarelin/codeworks-post-gwas-suite" \
      org.pmbb.magma.url="${MAGMA_URL}"

COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml && micromamba clean -afy
ENV PATH=/opt/conda/bin:$PATH

USER root
RUN python -c "import urllib.request, zipfile, sys, os; \
urllib.request.urlretrieve(sys.argv[1], '/tmp/magma.zip'); \
z = zipfile.ZipFile('/tmp/magma.zip'); \
m = [n for n in z.namelist() if os.path.basename(n) == 'magma'][0]; \
open('/usr/local/bin/magma', 'wb').write(z.read(m))" "${MAGMA_URL}" \
    && chmod 755 /usr/local/bin/magma && rm /tmp/magma.zip

COPY smoke.sh /usr/local/bin/nftk-smoke
RUN ["/bin/sh", "/usr/local/bin/nftk-smoke"]
