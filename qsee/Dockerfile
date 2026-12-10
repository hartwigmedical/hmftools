FROM hmftools-conda-base

RUN micromamba install -y -n base -c bioconda -c conda-forge \
    procps-ng \
    "openjdk>=8,<=21" \
    r-dplyr \
    r-ggplot2 \
    r-patchwork \
    r-scales \
    && micromamba clean --all --yes

ARG JAR
COPY app.jar ${JAR}
COPY run_script.sh /usr/local/bin/qsee
