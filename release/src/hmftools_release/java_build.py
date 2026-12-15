import hashlib
from collections.abc import Collection, Mapping
from dataclasses import dataclass
from pathlib import Path

from hmftools_release import docker
from hmftools_release.release import Module, Release, dependency_version

### Call by module name ###


@dataclass(frozen=True)
class LocalBuild:
    """A build at the version in the module's POM, without the version edits of a release."""

    module: Module
    pom_version: str


type BuildTarget = Release | LocalBuild


@dataclass(frozen=True)
class JarWithDependencies:
    """An app's runnable JAR and its SHA-256, which every copy of the JAR is checked against."""

    path: Path
    sha256: str


@dataclass(frozen=True)
class JavaBuildOutput:
    staging_repo: Path
    jar: JarWithDependencies | None


def run(repo: Path, target: BuildTarget, dependencies: Collection[Module], out_dir: Path) -> JavaBuildOutput:
    """Builds and tests a module and its hmftools dependencies in build.Dockerfile, writing the outputs to out_dir."""
    build_args = {"MODULE": target.module, **_release_build_args(target, dependencies)}
    docker.export(repo / "release" / "build.Dockerfile", repo, build_args, "output", out_dir)
    staging_repo = out_dir / "staging"
    jar = _jar_with_dependencies(out_dir / "jar-with-dependencies", target)
    match target:
        case Release():
            _check_staging(staging_repo, target, dependencies, jar)
        case LocalBuild():
            pass
        case _:
            raise AssertionError(target)
    return JavaBuildOutput(staging_repo, jar)


def build_env_image(repo: Path) -> str:
    """Builds the pinned build environment as a local image and returns its name."""
    docker.build_image(repo / "release" / "build.Dockerfile", repo, {}, [_BUILD_ENV_IMAGE], target="env")
    return _BUILD_ENV_IMAGE


def version_text(target: BuildTarget) -> str:
    """Returns the version of the module's own artifacts."""
    match target:
        case Release():
            return str(target.version)
        case LocalBuild():
            return target.pom_version
        case _:
            raise AssertionError(target)


_BUILD_ENV_IMAGE = "hmftools-build-env"


def _release_build_args(target: BuildTarget, dependencies: Collection[Module]) -> Mapping[str, str]:
    match target:
        case Release():
            versions = [str(target.version), dependency_version(target), *sorted(dependencies)]
            return {"RELEASE_VERSIONS": " ".join(versions)}
        case LocalBuild():
            return {}
        case _:
            raise AssertionError(target)


def _jar_with_dependencies(directory: Path, target: BuildTarget) -> JarWithDependencies | None:
    expected_name = f"{target.module}-{version_text(target)}-jar-with-dependencies.jar"
    match sorted(directory.iterdir()):
        case []:
            return None
        case [path] if path.name == expected_name:
            return JarWithDependencies(path, _sha256(path))
        case paths:
            raise ValueError(f"Expected only the JAR {expected_name}, but the build made {[p.name for p in paths]}")


def _check_staging(
    staging_repo: Path, release: Release, dependencies: Collection[Module], jar: JarWithDependencies | None
) -> None:
    # Stops a release from publishing artifacts at versions it did not set, such as local-SNAPSHOT
    dependency = dependency_version(release)
    expected = {release.module: str(release.version), "hmftools": dependency} | dict.fromkeys(dependencies, dependency)
    staged = _staged_versions(staging_repo)
    if staged != expected:
        raise ValueError(f"Staged artifact versions {staged} differ from the expected {expected}")
    if jar is not None:
        staged_jar = staging_repo / "com" / "hartwig" / release.module / str(release.version) / jar.path.name
        if _sha256(staged_jar) != jar.sha256:
            raise ValueError(f"Staged JAR {staged_jar} differs from the exported JAR {jar.path}")


def _staged_versions(staging_repo: Path) -> Mapping[str, str]:
    # Maven repo layout: <group path>/<artifactId>/<version>/<artifactId>-<version>.pom
    versions = dict[str, str]()
    for pom in sorted(staging_repo.rglob("*.pom")):
        version_dir = pom.parent
        artifact_dir = version_dir.parent
        group_path = artifact_dir.parent.relative_to(staging_repo)
        if group_path != Path("com", "hartwig"):
            raise ValueError(f"Staged artifact {pom} is outside the com.hartwig group")
        if artifact_dir.name in versions:
            raise ValueError(f"Artifact {artifact_dir.name} is staged at more than one version")
        versions[artifact_dir.name] = version_dir.name
    return versions


def _sha256(path: Path) -> str:
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()
