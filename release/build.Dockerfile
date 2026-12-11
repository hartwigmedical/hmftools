# Release build environment, matching the Alpine, JDK and Maven versions of the old jdk-mvn-python:1.7.8-beta.1 image
FROM alpine:3.18.11@sha256:dd60c75fba961ecc5e918961c713f3c42dd5665171c58f9b2ef5aafe081ad5a0 AS env
RUN apk add --no-cache openjdk17=17.0.12_p7-r0 maven=3.9.2-r0
WORKDIR /src

FROM env AS build
COPY . .
ARG MODULE
ARG RELEASE_VERSIONS=
RUN if [ -n "${RELEASE_VERSIONS}" ]; then sh release/set_release_versions.sh "${MODULE}" ${RELEASE_VERSIONS}; fi
# Deploys only to a local staging repo. Publishing uploads it later.
RUN mvn -B -Dmaven.build.cache.enabled=false deploy -pl "${MODULE}" -am -DdeployAtEnd=true \
        -DaltDeploymentRepository=staging::file:///out/staging \
 && mkdir /out/jar-with-dependencies \
 && find "${MODULE}/target" -maxdepth 1 -name '*-jar-with-dependencies.jar' -exec cp {} /out/jar-with-dependencies/ \;

# Holds only the build outputs, so that an export with --output writes just them
FROM scratch AS output
COPY --from=build /out /
