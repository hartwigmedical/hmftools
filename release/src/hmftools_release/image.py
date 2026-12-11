import hashlib
import io
import shutil
import tarfile
from collections.abc import Sequence
from pathlib import Path

from hmftools_release import docker, java_build
from hmftools_release.release import Module

### Call by module name ###


def build(
    repo: Path, module: Module, version: str, jar: java_build.JarWithDependencies, tags: Sequence[str], work_dir: Path
) -> None:
    """Builds an app's image from its Dockerfile. The JAR and the run script are the whole build context."""
    _build_base_images(repo, work_dir / "empty")
    jar_in_image = jar_path(module, version)
    context = work_dir / "context"
    context.mkdir(parents=True)
    shutil.copyfile(jar.path, context / "app.jar")
    run_script = context / "run_script.sh"
    run_script.write_text(_render_run_script((repo / "release" / "run_script_template.sh").read_text(), jar_in_image))
    run_script.chmod(0o755)
    build_args = {"JAR": jar_in_image} | (_EMULATION_BUILD_ARGS if docker.is_emulated() else {})
    docker.build_image(repo / module / "Dockerfile", context, build_args, tags)
    if _sha256_in_image(tags[0], jar_in_image) != jar.sha256:
        raise ValueError(f"JAR at {jar_in_image} in image {tags[0]} differs from the built JAR {jar.path}")


def jar_path(module: Module, version: str) -> str:
    return f"/usr/share/java/{module}_v{version}.jar"


def name(image_repo: str, module: Module, version: str) -> str:
    return f"{image_repo}/{module}:{version}"


_BASE_STAGES = ("conda", "alpine")

# micromamba 0.24.0 corrupts packages when it extracts in parallel under amd64 emulation, such as on Apple Silicon
_EMULATION_BUILD_ARGS = {"MAMBA_EXTRACT_THREADS": "1"}


def _build_base_images(repo: Path, empty_context: Path) -> None:
    empty_context.mkdir(parents=True)
    for stage in _BASE_STAGES:
        docker.build_image(
            repo / "release" / "base.Dockerfile", empty_context, {}, [f"hmftools-{stage}-base"], target=stage
        )


# Trims each line the way the old release script did, so run scripts stay byte-identical
def _render_run_script(template: str, jar_in_image: str) -> str:
    return "".join(line.rstrip().replace("__JAR_PATH__", jar_in_image) + "\n" for line in template.splitlines())


def _sha256_in_image(image: str, path: str) -> str:
    container = docker.output("create", f"--platform={docker.PLATFORM}", image).decode().strip()
    try:
        archive = docker.output("cp", "--follow-link", f"{container}:{path}", "-")
    finally:
        docker.output("rm", container)
    with tarfile.open(fileobj=io.BytesIO(archive)) as tar:
        match tar.getmembers():
            case [member] if member.isfile():
                file = tar.extractfile(member)
                assert file is not None
                return hashlib.file_digest(file, "sha256").hexdigest()
            case members:
                raise ValueError(f"Expected one file at {path} in image {image}, found {[m.name for m in members]}")
