import argparse
import tempfile
from pathlib import Path

from hmftools_release import image, java_build, poms
from hmftools_release.java_build import BuildTarget, LocalBuild
from hmftools_release.release import Module, parse_tag


def main() -> None:
    args = _parse_args()
    repo = _repo_root()
    target = _build_target(repo, args.target)
    dependencies = poms.direct_dependencies(repo, target.module)
    has_image = (repo / target.module / "Dockerfile").exists()
    with tempfile.TemporaryDirectory(prefix="hmftools-release-") as work:
        work_dir = Path(work)
        output = java_build.run(repo, target, dependencies, work_dir / "java")
        if not has_image:
            return
        if output.jar is None:
            raise ValueError(f"{target.module} has a Dockerfile but its build made no JAR with dependencies")
        version = java_build.version_text(target)
        tags = [image.external_name(target.module, version)]
        image.build(repo, target.module, version, output.jar, tags, work_dir / "image")


def _parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(prog="hmftools-release")
    commands = parser.add_subparsers(dest="command", required=True)
    build = commands.add_parser("build", help="build the Java artifacts and the image of a module")
    build.add_argument("target", help="a module, built at its POM version, or a release tag <module>-v<version>")
    return parser.parse_args()


def _repo_root() -> Path:
    repo = Path(__file__).resolve().parents[3]
    if not (repo / "pom.xml").is_file():
        raise ValueError(f"No root pom.xml in {repo}")
    return repo


def _build_target(repo: Path, text: str) -> BuildTarget:
    modules = poms.modules(repo)
    if text in modules:
        module = Module(text)
        return LocalBuild(module, poms.module_version(repo, module))
    try:
        release = parse_tag(text)
    except ValueError as error:
        raise ValueError(f"'{text}' is neither a module of the root POM nor a valid release tag") from error
    if release.module not in modules:
        raise ValueError(f"Tag {text} names {release.module}, which is not a module of the root POM")
    return release
