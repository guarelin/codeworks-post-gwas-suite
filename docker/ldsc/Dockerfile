# LDSC (PMBB polyfun fork). Build context is docker/ldsc/ only; never COPY pipeline code here.
#
#   docker build -t guarelin/post-gwas-suite-ldsc:<version> docker/ldsc/
FROM mambaorg/micromamba:1.5.10

ARG POLYFUN_COMMIT=6b13348836dfde843089a659e92e929c42bfb8f3
LABEL org.opencontainers.image.source="https://github.com/PMBB-Informatics-and-Genomics/post-gwas-suite" \
      org.pmbb.polyfun.commit="${POLYFUN_COMMIT}"

COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml && micromamba clean -afy

# Tools on the image PATH so Singularity (no entrypoint activation) finds them. Pipeline code calls
# "python $POLYFUN/ldsc.py" rather than a container path.
ENV PATH=/opt/conda/bin:$PATH \
    POLYFUN=/opt/polyfun \
    MPLBACKEND=Agg \
    MPLCONFIGDIR=/tmp

USER root
# polyfun fork at a pinned commit, fetched with Python so the image needs no git/curl.
RUN python -c "import urllib.request, sys; urllib.request.urlretrieve(sys.argv[1], '/tmp/polyfun.tar.gz')" \
        "https://github.com/PMBB-Informatics-and-Genomics/polyfun/archive/${POLYFUN_COMMIT}.tar.gz" \
    && mkdir -p /opt/polyfun && tar -xzf /tmp/polyfun.tar.gz -C /opt/polyfun --strip-components=1 \
    && rm -rf /tmp/polyfun.tar.gz /opt/polyfun/example_data /opt/polyfun/gold /opt/polyfun/polypred_example \
    && chmod -R a+rX /opt/polyfun

COPY smoke.sh /usr/local/bin/nftk-smoke
RUN ["/bin/sh", "/usr/local/bin/nftk-smoke"]
