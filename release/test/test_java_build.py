import hashlib
from pathlib import Path

import pytest

from hmftools_release.java_build import (
    JarWithDependencies,
    LocalBuild,
    _check_staging,
    _jar_with_dependencies,
    _release_build_args,
    version_text,
)
from hmftools_release.release import Module, parse_tag

RELEASE = parse_tag("sage-v5.1-beta.5")
DEPENDENCIES = {Module("hmf-common"), Module("orange-datamodel")}
JAR_NAME = "sage-5.1-beta.5-jar-with-dependencies.jar"


def test_version_text():
    assert version_text(RELEASE) == "5.1-beta.5"
    assert version_text(LocalBuild(Module("sage"), "5.1-SNAPSHOT")) == "5.1-SNAPSHOT"


def test_release_build_args():
    expected = {"RELEASE_VERSIONS": "5.1-beta.5 sage-5.1-beta.5 hmf-common orange-datamodel"}
    assert _release_build_args(RELEASE, DEPENDENCIES) == expected
    assert _release_build_args(LocalBuild(Module("sage"), "5.1-SNAPSHOT"), DEPENDENCIES) == {}


def test_jar_with_dependencies(tmp_path: Path):
    assert _jar_with_dependencies(tmp_path, RELEASE) is None
    jar = _write(tmp_path / JAR_NAME, b"jar")
    assert _jar_with_dependencies(tmp_path, RELEASE) == JarWithDependencies(jar, _sha256(b"jar"))


@pytest.mark.parametrize(
    "names", [["sage-5.1-jar-with-dependencies.jar"], [JAR_NAME, "sage-extra-jar-with-dependencies.jar"]]
)
def test_jar_with_dependencies_unexpected(tmp_path: Path, names: list[str]):
    for name in names:
        _write(tmp_path / name, b"jar")
    with pytest.raises(ValueError):
        _jar_with_dependencies(tmp_path, RELEASE)


def test_check_staging(tmp_path: Path):
    staging, jar = _release_staging(tmp_path)
    _check_staging(staging, RELEASE, DEPENDENCIES, jar)


def test_check_staging_wrong_version(tmp_path: Path):
    staging, jar = _release_staging(tmp_path)
    _write_staged_pom(staging, "hmf-common", "local-SNAPSHOT", replace="sage-5.1-beta.5")
    with pytest.raises(ValueError):
        _check_staging(staging, RELEASE, DEPENDENCIES, jar)


def test_check_staging_extra_artifact(tmp_path: Path):
    staging, jar = _release_staging(tmp_path)
    _write_staged_pom(staging, "patient-db", "sage-5.1-beta.5")
    with pytest.raises(ValueError):
        _check_staging(staging, RELEASE, DEPENDENCIES, jar)


def test_check_staging_jar_differs(tmp_path: Path):
    staging, _ = _release_staging(tmp_path)
    other_jar = JarWithDependencies(tmp_path / JAR_NAME, _sha256(b"other"))
    with pytest.raises(ValueError):
        _check_staging(staging, RELEASE, DEPENDENCIES, other_jar)


def _release_staging(tmp_path: Path) -> tuple[Path, JarWithDependencies]:
    staging = tmp_path / "staging"
    _write_staged_pom(staging, "sage", "5.1-beta.5")
    for artifact in ["hmftools", "hmf-common", "orange-datamodel"]:
        _write_staged_pom(staging, artifact, "sage-5.1-beta.5")
    _write(staging / "com/hartwig/sage/5.1-beta.5" / JAR_NAME, b"jar")
    return staging, JarWithDependencies(tmp_path / "jar-with-dependencies" / JAR_NAME, _sha256(b"jar"))


def _write_staged_pom(staging: Path, artifact: str, version: str, replace: str | None = None) -> None:
    artifact_dir = staging / "com/hartwig" / artifact
    if replace is not None:
        (artifact_dir / replace / f"{artifact}-{replace}.pom").unlink()
    _write(artifact_dir / version / f"{artifact}-{version}.pom", b"<project/>")


def _write(path: Path, content: bytes) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(content)
    return path


def _sha256(content: bytes) -> str:
    return hashlib.sha256(content).hexdigest()
