import shlex
from collections.abc import Sequence
from dataclasses import dataclass
from graphlib import TopologicalSorter
from pathlib import Path, PurePosixPath
from xml.etree import ElementTree

from hmftools_release import docker, java_build, targets

### Call by module name ###


@dataclass(frozen=True)
class AttachedFile:
    path: Path
    classifier: str
    type: str


@dataclass(frozen=True)
class DeployFile:
    pom: Path
    group_id: str
    artifact_id: str
    version: str
    packaging: str
    main_file: Path
    attached: Sequence[AttachedFile]


def deploy_files(staging_repo: Path) -> Sequence[DeployFile]:
    """Returns one deploy-file call per staged POM, with coordinates taken from the staging repo layout.

    Each comes after its parent and the staged artifacts it depends on, as in the Maven reactor.
    """
    files = [_deploy_file(staging_repo, pom) for pom in sorted(staging_repo.rglob("*.pom"))]
    staged = {(file.group_id, file.artifact_id): file for file in files}
    graph = {coordinates: _references(file.pom) & staged.keys() for coordinates, file in staged.items()}
    return [staged[coordinates] for coordinates in TopologicalSorter(graph).static_order()]


def publish(repo: Path, staging_repo: Path, maven: targets.MavenRepo, network: str | None) -> Sequence[DeployFile]:
    """Uploads every staged artifact to the Maven repo with deploy-file, in the pinned build environment."""
    files = deploy_files(staging_repo)
    commands = [_command(deploy_file, staging_repo, maven) for deploy_file in files]
    script = " && ".join(shlex.join(command) for command in commands)
    network_args = [] if network is None else [f"--network={network}"]
    image = java_build.build_env_image(repo)
    # Files go in with docker cp, because bind mounts see the Docker host's paths, which differ in Cloud Build
    container = docker.output("create", f"--platform={docker.PLATFORM}", *network_args, image, "sh", "-c", script)
    container_id = container.decode().strip()
    try:
        for source_file in _SOURCE_FILES:
            docker.output("cp", str(repo / source_file), f"{container_id}:{_SOURCE / source_file}")
        docker.output("cp", str(staging_repo), f"{container_id}:{_STAGING}")
        docker.run("start", "--attach", container_id)
    finally:
        docker.output("rm", container_id)
    return files


_SOURCE = PurePosixPath("/src")

# Enough for -N, which loads the parent POM's Artifact Registry wagon extension
_SOURCE_FILES = ("pom.xml", ".mvn")

_STAGING = PurePosixPath("/staging")

_DEPLOY_FILE_GOAL = "org.apache.maven.plugins:maven-deploy-plugin:3.1.0:deploy-file"

_CHECKSUM_SUFFIXES = (".md5", ".sha1", ".sha256", ".sha512")

_NAMESPACE = {"pom": "http://maven.apache.org/POM/4.0.0"}


def _deploy_file(staging_repo: Path, pom: Path) -> DeployFile:
    version_dir = pom.parent
    artifact_dir = version_dir.parent
    group_id = ".".join(artifact_dir.parent.relative_to(staging_repo).parts)
    base_name = f"{artifact_dir.name}-{version_dir.name}"
    if pom.name != f"{base_name}.pom":
        raise ValueError(f"Staged POM {pom} is not named {base_name}.pom")
    packaging = ElementTree.parse(pom).getroot().findtext("pom:packaging", "jar", _NAMESPACE)
    match packaging:
        case "jar":
            main_file = version_dir / f"{base_name}.jar"
        case "pom":
            main_file = pom
        case _:
            raise ValueError(f"Unsupported packaging {packaging} in {pom}")
    files = {path for path in version_dir.iterdir() if not path.name.endswith(_CHECKSUM_SUFFIXES)}
    attached = [_attached_file(path, base_name) for path in sorted(files) if path.name.startswith(f"{base_name}-")]
    unexpected = files - {pom, main_file, *(file.path for file in attached)}
    if unexpected or not main_file.is_file():
        raise ValueError(f"Expected {main_file.name} and no unknown files in {version_dir}, found {sorted(unexpected)}")
    return DeployFile(pom, group_id, artifact_dir.name, version_dir.name, packaging, main_file, attached)


def _attached_file(path: Path, base_name: str) -> AttachedFile:
    classifier, _, file_type = path.name.removeprefix(f"{base_name}-").rpartition(".")
    if not classifier:
        raise ValueError(f"Staged file {path} has no classifier")
    return AttachedFile(path, classifier, file_type)


def _references(pom: Path) -> set[tuple[str, str]]:
    root = ElementTree.parse(pom).getroot()
    referenced = root.findall("pom:parent", _NAMESPACE) + root.findall("pom:dependencies/pom:dependency", _NAMESPACE)
    return {
        (element.findtext("pom:groupId", "", _NAMESPACE), element.findtext("pom:artifactId", "", _NAMESPACE))
        for element in referenced
    }


def _command(deploy_file: DeployFile, staging_repo: Path, maven: targets.MavenRepo) -> Sequence[str]:
    def in_container(path: Path) -> str:
        return str(_STAGING / path.relative_to(staging_repo))

    command = [
        "mvn",
        "-B",
        "-N",
        "-Dmaven.build.cache.enabled=false",
        _DEPLOY_FILE_GOAL,
        f"-Durl={maven.url}",
        f"-DrepositoryId={maven.id}",
        f"-DpomFile={in_container(deploy_file.pom)}",
        f"-DgroupId={deploy_file.group_id}",
        f"-DartifactId={deploy_file.artifact_id}",
        f"-Dversion={deploy_file.version}",
        f"-Dpackaging={deploy_file.packaging}",
        f"-Dfile={in_container(deploy_file.main_file)}",
    ]
    if deploy_file.attached:
        command += [
            "-Dfiles=" + ",".join(in_container(file.path) for file in deploy_file.attached),
            "-Dclassifiers=" + ",".join(file.classifier for file in deploy_file.attached),
            "-Dtypes=" + ",".join(file.type for file in deploy_file.attached),
        ]
    return command
