FROM hmftools-conda-base

RUN micromamba install -y -n base -c bioconda -c conda-forge \
    "openjdk>=8,<=21" \
    procps-ng \
    unzip \
    python=3.11 \
    r-ggplot2 \
    r-patchwork \
    r-reshape2 \
    r-ggh4x \
    && micromamba clean --all --yes

ARG JAR
COPY app.jar ${JAR}
COPY run_script.sh /usr/local/bin/cuppa

RUN unzip -n ${JAR} -d /tmp/cuppa_jar
RUN pip3 install --upgrade pip && pip3 install /tmp/cuppa_jar/pycuppa/
RUN rm -r /tmp/cuppa_jar
