FROM hmftools-conda-base

RUN micromamba install -y -n base -c bioconda -c conda-forge \
    procps-ng \
    "openjdk >=8,<=21" \
    "sambamba>=1.0.1" \
    && micromamba clean --all --yes

ARG JAR
COPY app.jar ${JAR}
COPY run_script.sh /usr/local/bin/bamtools
