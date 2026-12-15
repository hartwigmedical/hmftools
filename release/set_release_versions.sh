#!/bin/sh
set -eu
module=$1
module_version=$2
dependency_version=$3
shift 3
versions=org.codehaus.mojo:versions-maven-plugin:2.25.2

set_property() {
    mvn -B -q "${versions}:set-property" -DgenerateBackupPoms=false "-Dproperty=$1.version" "-DnewVersion=$2"
}

set_property "${module}" "${module_version}"
for dependency in "$@"; do
    set_property "${dependency}" "${dependency_version}"
done
mvn -B -q "${versions}:set" -DgenerateBackupPoms=false "-DnewVersion=${dependency_version}"
mvn -B -q -f "${module}/pom.xml" "${versions}:set" -DgenerateBackupPoms=false "-DnewVersion=${module_version}"
