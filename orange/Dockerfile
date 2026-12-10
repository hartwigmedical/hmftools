FROM hmftools-alpine-base

ARG JAR
COPY app.jar ${JAR}

## Required so that oncoanalyser can find the jar path. Oncoanalyser assumes:
## - the orange executable is a symlink to the run script
## - the jar is called orange.jar and is in the same dir as the run script
COPY run_script.sh /usr/share/java/entrypoint.sh
RUN ln -sf /usr/share/java/entrypoint.sh /usr/local/bin/orange
RUN ln -sf ${JAR} /usr/share/java/orange.jar
