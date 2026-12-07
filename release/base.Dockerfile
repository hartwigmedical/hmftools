# Base images that every app image starts FROM, so the shared setup lives in one place.
# conda: for apps that need conda packages, such as R or samtools. alpine: a smaller image for apps that need only Java.
FROM mambaorg/micromamba:0.24.0 AS conda
USER root
ENV PATH="/opt/conda/bin:/opt/conda/condabin:${PATH}"
# Lets each conda app build accept the micromamba workaround that image.py passes only under emulation
ONBUILD ARG MAMBA_EXTRACT_THREADS

FROM bash:5.2 AS alpine
USER root
RUN apk update && apk upgrade && apk add \
    procps \
    openjdk17
# Run scripts start with #!/bin/bash, but the bash image installs bash in /usr/local/bin
RUN ln -s /usr/local/bin/bash /bin/bash
