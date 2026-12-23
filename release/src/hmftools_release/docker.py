import shutil
import subprocess
import sys
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import TextIO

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
    _run(["docker", *args], sys.stderr)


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
        "--progress=plain",
        f"--platform={PLATFORM}",
        f"--file={dockerfile}",
        *target_args,
        *build_arg_args,
        *output_args,
        str(context),
    ]
    _run(command, sys.stderr)


def _run(command: Sequence[str], terminal: TextIO) -> None:
    if not terminal.isatty():
        subprocess.run(command, check=True)
        return
    lines = []
    with subprocess.Popen(
        command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors="replace"
    ) as process:
        assert process.stdout is not None
        for line in process.stdout:
            lines.append(line)
            terminal.write(_REPLACE_LINE + line.rstrip().expandtabs()[: shutil.get_terminal_size().columns - 1])
            terminal.flush()
    terminal.write(_REPLACE_LINE)
    terminal.flush()
    if process.returncode != 0:
        terminal.writelines(lines)
        raise subprocess.CalledProcessError(process.returncode, command)


_REPLACE_LINE = "\r\033[K"
