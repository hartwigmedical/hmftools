import subprocess
from collections.abc import Mapping, Sequence
from pathlib import Path

### Call by module name ###

PLATFORM = "linux/amd64"
"""Platform of every build. Images are amd64, also when built on Apple Silicon."""


def build_image(
    dockerfile: Path, context: Path, build_args: Mapping[str, str], tags: Sequence[str], *, target: str | None = None
) -> None:
    _build(dockerfile, context, build_args, target, ["--load", *(f"--tag={tag}" for tag in tags)])


def export(dockerfile: Path, context: Path, build_args: Mapping[str, str], target: str, output_dir: Path) -> None:
    _build(dockerfile, context, build_args, target, [f"--output=type=local,dest={output_dir}"])


def run(*args: str) -> None:
    subprocess.run(["docker", *args], check=True)


def output(*args: str) -> bytes:
    return subprocess.run(["docker", *args], check=True, stdout=subprocess.PIPE).stdout


def is_emulated() -> bool:
    server_arch = output("version", "--format", "{{.Server.Arch}}").decode().strip()
    return f"linux/{server_arch}" != PLATFORM


def _build(
    dockerfile: Path, context: Path, build_args: Mapping[str, str], target: str | None, output_args: Sequence[str]
) -> None:
    target_args = [] if target is None else [f"--target={target}"]
    build_arg_args = [f"--build-arg={name}={value}" for name, value in build_args.items()]
    command = [
        "docker",
        "buildx",
        "build",
        f"--platform={PLATFORM}",
        f"--file={dockerfile}",
        *target_args,
        *build_arg_args,
        *output_args,
        str(context),
    ]
    subprocess.run(command, check=True)
