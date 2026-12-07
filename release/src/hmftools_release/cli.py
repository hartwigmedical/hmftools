import argparse
import tempfile
from collections.abc import Sequence
from pathlib import Path

from hmftools_release import docker, github_release, image, java_build, maven_publish, poms, targets
from hmftools_release.release import Module, Release, parse_tag
from hmftools_release.version import is_external


def main() -> None:
    args = _parse_args()
    repo = _repo_root()
    match args.command:
        case "build":
            _build_command(repo, args.target)
        case "release":
            app = github_release.GithubApp(
                args.github_client_id, args.github_installation_id, args.github_app_key.read_text()
            )
            _release_command(repo, args.tag, targets.load(args.targets), app, args.docker_network)
        case _:
            raise AssertionError(args.command)


def _parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(prog="hmftools-release")
    commands = parser.add_subparsers(dest="command", required=True)
    build = commands.add_parser("build", help="build the Java artifacts and the image of a module")
    build.add_argument("target", help="a module, built at its POM version, or a release tag <module>-v<version>")
    release = commands.add_parser("release", help="build a release tag, then publish it")
    release.add_argument("tag", help="a release tag <module>-v<version>")
    release.add_argument("--targets", type=Path, required=True, help="TOML file of where to publish")
    release.add_argument("--github-app-key", type=Path, required=True, help="private key file of the GitHub App")
    release.add_argument("--github-client-id", required=True)
    release.add_argument("--github-installation-id", required=True)
    release.add_argument("--docker-network", help="network for the container that publishes to Maven")
    return parser.parse_args()


def _repo_root() -> Path:
    repo = Path(__file__).resolve().parents[3]
    if not (repo / "pom.xml").is_file():
        raise ValueError(f"No root pom.xml in {repo}")
    return repo


def _build_command(repo: Path, text: str) -> None:
    target = _build_target(repo, text)
    image_repo = targets.load(repo / "release" / "publish_targets.toml").external_image_repo
    image_name = image.name(image_repo, target.module, java_build.version_text(target))
    with tempfile.TemporaryDirectory(prefix="hmftools-release-") as work:
        _build(repo, target, [image_name], Path(work))


def _release_command(
    repo: Path,
    tag: str,
    publish_targets: targets.PublishTargets,
    app: github_release.GithubApp,
    docker_network: str | None,
) -> None:
    release = _release_target(repo, tag)
    version = str(release.version)
    internal_image = image.name(publish_targets.internal_image_repo, release.module, version)
    external_image = image.name(publish_targets.external_image_repo, release.module, version)
    with tempfile.TemporaryDirectory(prefix="hmftools-release-") as work:
        output = _build(repo, release, [internal_image, external_image], Path(work))
        if is_external(release.version) and output.jar is None:
            raise ValueError(f"{tag} is an external release, but {release.module} has no JAR for its GitHub release")
        # Maven first: Artifact Registry rejects an existing version, so a rerun stops before any image push
        maven_publish.publish(repo, output.staging_repo, publish_targets.maven, docker_network)
        if _has_image(repo, release.module):
            docker.run("push", internal_image)
        if is_external(release.version):
            if _has_image(repo, release.module):
                docker.run("push", external_image)
            assert output.jar is not None
            github_release.create(release, output.jar, app, publish_targets.github)


def _build(
    repo: Path, target: java_build.BuildTarget, image_names: Sequence[str], work_dir: Path
) -> java_build.JavaBuildOutput:
    dependencies = poms.direct_dependencies(repo, target.module)
    output = java_build.run(repo, target, dependencies, work_dir / "java")
    if _has_image(repo, target.module):
        if output.jar is None:
            raise ValueError(f"{target.module} has a Dockerfile but its build made no JAR with dependencies")
        version = java_build.version_text(target)
        image.build(repo, target.module, version, output.jar, image_names, work_dir / "image")
    return output


def _has_image(repo: Path, module: Module) -> bool:
    return (repo / module / "Dockerfile").exists()


def _build_target(repo: Path, text: str) -> java_build.BuildTarget:
    if text in poms.modules(repo):
        module = Module(text)
        return java_build.LocalBuild(module, poms.module_version(repo, module))
    try:
        return _release_target(repo, text)
    except ValueError as error:
        raise ValueError(f"'{text}' is neither a module of the root POM nor a valid release tag") from error


def _release_target(repo: Path, tag: str) -> Release:
    release = parse_tag(tag)
    if release.module not in poms.modules(repo):
        raise ValueError(f"Tag {tag} names {release.module}, which is not a module of the root POM")
    return release
