FROM hmftools-conda-base

RUN micromamba install -y -n base -c bioconda -c conda-forge \
    "openjdk>=8,<=21" \
    procps-ng \
    r-dplyr  \
    bioconductor-copynumber \
    && micromamba clean --all --yes

ARG JAR
COPY app.jar ${JAR}
COPY run_script.sh /usr/local/bin/amber
