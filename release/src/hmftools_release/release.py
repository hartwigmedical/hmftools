import re
from dataclasses import dataclass
from typing import NewType

from hmftools_release.version import Version

__all__ = ["Module", "Release", "dependency_version", "parse_tag"]

Module = NewType("Module", str)


@dataclass(frozen=True)
class Release:
    module: Module
    version: Version


def parse_tag(tag: str) -> Release:
    match = _TAG_PATTERN.fullmatch(tag)
    if match is None:
        raise ValueError(f"Invalid tag '{tag}', expected <module>-v<version>")
    return Release(Module(match["module"]), Version.from_str(match["version"]))


def dependency_version(release: Release) -> str:
    """Returns the version a release gives the parent POM and its hmftools dependencies, so each release deploys its own copy."""
    return f"{release.module}-{release.version}"


_TAG_PATTERN = re.compile(r"(?P<module>[a-z-]+)-v(?P<version>[0-9].*)")
