import argparse
import logging
import tempfile
from collections.abc import Sequence
from pathlib import Path

from hmftools_release import docker, github_release, image, java_build, maven_publish, poms, targets
from hmftools_release.release import Module, Release, parse_tag
from hmftools_release.version import is_external


def main() -> None:
    logging.basicConfig(format="[hmftools-release] %(message)s", level=logging.INFO)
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


_log = logging.getLogger("hmftools-release")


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
    version = java_build.version_text(target)
    image_repo = targets.load(repo / "release" / "publish_targets.toml").external_image_repo
    image_name = image.name(image_repo, target.module, version)
    with tempfile.TemporaryDirectory(prefix="hmftools-release-") as work:
        _build(repo, target, [image_name], Path(work))
    _log.info("Built %s %s", target.module, version)
    if _has_image(repo, target.module):
        _log.info("  Image: %s", image_name)
    else:
        _log.info("  No image, because %s has no Dockerfile", target.module)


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
    published_images = [internal_image, external_image] if is_external(release.version) else [internal_image]
    pushed = published_images if _has_image(repo, release.module) else []
    github_url = None
    with tempfile.TemporaryDirectory(prefix="hmftools-release-") as work:
        output = _build(repo, release, [internal_image, external_image], Path(work))
        # Maven first: Artifact Registry rejects an existing version, so a rerun stops before any image push
        _log.info("Uploading to Maven %s", publish_targets.maven.url)
        deployed = maven_publish.publish(repo, output.staging_repo, publish_targets.maven, docker_network)
        for image_name in pushed:
            _log.info("Pushing %s", image_name)
            docker.run("push", image_name)
        if is_external(release.version) and output.jar is not None:
            _log.info("Creating the GitHub release for %s", tag)
            github_url = github_release.create(release, output.jar, app, publish_targets.github)
    _log_release_summary(release, deployed, pushed, github_url)


def _build(
    repo: Path, target: java_build.BuildTarget, image_names: Sequence[str], work_dir: Path
) -> java_build.JavaBuildOutput:
    dependencies = sorted(poms.direct_dependencies(repo, target.module))
    version = java_build.version_text(target)
    if dependencies:
        _log.info("Building and testing %s %s with %s", target.module, version, ", ".join(dependencies))
    else:
        _log.info("Building and testing %s %s", target.module, version)
    output = java_build.run(repo, target, dependencies, work_dir / "java")
    if _has_image(repo, target.module):
        if output.jar is None:
            raise ValueError(f"{target.module} has a Dockerfile but its build made no JAR with dependencies")
        _log.info("Building image %s", ", ".join(image_names))
        image.build(repo, target.module, version, output.jar, image_names, work_dir / "image")
    return output


def _has_image(repo: Path, module: Module) -> bool:
    return (repo / module / "Dockerfile").exists()


def _log_release_summary(
    release: Release, deployed: Sequence[maven_publish.DeployFile], pushed: Sequence[str], github_url: str | None
) -> None:
    _log.info("Published %s %s", release.module, release.version)
    for file in deployed:
        kinds = ", ".join([file.packaging, *(attached.classifier for attached in file.attached)])
        _log.info("  Maven: %s:%s:%s (%s)", file.group_id, file.artifact_id, file.version, kinds)
    for image_name in pushed:
        _log.info("  Image: %s", image_name)
    if github_url is not None:
        _log.info("  GitHub release: %s", github_url)
    if not is_external(release.version):
        _log.info("  Not on Docker Hub or GitHub, because %s is an internal version", release.version)
    elif github_url is None:
        _log.info("  No GitHub release, because %s builds no JAR with dependencies", release.module)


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
