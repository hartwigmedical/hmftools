from pathlib import Path

import pytest

from hmftools_release.maven_publish import AttachedFile, DeployFile, _command, deploy_files
from hmftools_release.targets import MavenRepo

GROUP = "com/hartwig"


def test_deploy_files(tmp_path: Path):
    parent = _stage(tmp_path, "hmftools", "sage-5.1", [], packaging="pom")
    common = _stage(tmp_path, "hmf-common", "sage-5.1", ["hmf-common-sage-5.1.jar", "hmf-common-sage-5.1-tests.jar"])
    sage = _stage(tmp_path, "sage", "5.1", ["sage-5.1.jar", "sage-5.1-jar-with-dependencies.jar", "sage-5.1.jar.sha1"])
    assert deploy_files(tmp_path) == [
        DeployFile(
            common / "hmf-common-sage-5.1.pom",
            "com.hartwig",
            "hmf-common",
            "sage-5.1",
            "jar",
            common / "hmf-common-sage-5.1.jar",
            [AttachedFile(common / "hmf-common-sage-5.1-tests.jar", "tests", "jar")],
        ),
        DeployFile(
            parent / "hmftools-sage-5.1.pom",
            "com.hartwig",
            "hmftools",
            "sage-5.1",
            "pom",
            parent / "hmftools-sage-5.1.pom",
            [],
        ),
        DeployFile(
            sage / "sage-5.1.pom",
            "com.hartwig",
            "sage",
            "5.1",
            "jar",
            sage / "sage-5.1.jar",
            [AttachedFile(sage / "sage-5.1-jar-with-dependencies.jar", "jar-with-dependencies", "jar")],
        ),
    ]


@pytest.mark.parametrize("files", [["sage-5.1-sources.jar"], ["sage-5.1.jar", "other.txt"]])
def test_deploy_files_unexpected(tmp_path: Path, files: list[str]):
    _stage(tmp_path, "sage", "5.1", files)
    with pytest.raises(ValueError):
        deploy_files(tmp_path)


def test_command(tmp_path: Path):
    _stage(tmp_path, "sage", "5.1", ["sage-5.1.jar", "sage-5.1-jar-with-dependencies.jar"])
    [deploy_file] = deploy_files(tmp_path)
    assert _command(deploy_file, tmp_path, MavenRepo("https://maven.example/repo", "example")) == [
        "mvn",
        "-B",
        "-N",
        "-Dmaven.build.cache.enabled=false",
        "org.apache.maven.plugins:maven-deploy-plugin:3.1.0:deploy-file",
        "-Durl=https://maven.example/repo",
        "-DrepositoryId=example",
        "-DpomFile=/staging/com/hartwig/sage/5.1/sage-5.1.pom",
        "-DgroupId=com.hartwig",
        "-DartifactId=sage",
        "-Dversion=5.1",
        "-Dpackaging=jar",
        "-Dfile=/staging/com/hartwig/sage/5.1/sage-5.1.jar",
        "-Dfiles=/staging/com/hartwig/sage/5.1/sage-5.1-jar-with-dependencies.jar",
        "-Dclassifiers=jar-with-dependencies",
        "-Dtypes=jar",
    ]


def _stage(staging_repo: Path, artifact: str, version: str, files: list[str], packaging: str = "jar") -> Path:
    version_dir = staging_repo / GROUP / artifact / version
    version_dir.mkdir(parents=True)
    packaging_element = "" if packaging == "jar" else f"<packaging>{packaging}</packaging>"
    pom = f'<project xmlns="http://maven.apache.org/POM/4.0.0">{packaging_element}</project>'
    (version_dir / f"{artifact}-{version}.pom").write_text(pom)
    for name in files:
        (version_dir / name).write_bytes(b"content")
    return version_dir
