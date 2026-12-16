FROM hmftools-conda-base

RUN micromamba install -y -n base -c bioconda -c conda-forge \
    procps-ng \
    "openjdk>=8,<=21" \
    xorg-libxtst \
    r-tidyr \
    r-dplyr \
    r-ggplot2 \
    r-cowplot \
    r-magick \
    bioconductor-gviz \
    "circos>=0.69.9" \
    "perl-font-ttf=1.06" \
    && micromamba clean --all --yes

ARG JAR
COPY app.jar ${JAR}
COPY run_script.sh /usr/local/bin/purple
