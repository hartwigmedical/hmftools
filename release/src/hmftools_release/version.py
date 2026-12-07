import re
from dataclasses import dataclass
from enum import Enum
from typing import Self

__all__ = ["Prerelease", "PrereleaseKind", "Version", "is_external"]


class PrereleaseKind(Enum):
    ALPHA = "alpha"
    BETA = "beta"
    RC = "rc"


@dataclass(frozen=True)
class Prerelease:
    kind: PrereleaseKind
    number: int


@dataclass(frozen=True)
class Version:
    major: int
    minor: int
    patch: int | None
    prerelease: Prerelease | None
    suffix: str | None

    @classmethod
    def from_str(cls, text: str) -> Self:
        match = _PATTERN.fullmatch(text)
        if match is None:
            raise ValueError(f"Invalid version '{text}', expected a match of '{_PATTERN.pattern}'")
        patch = match["patch"]
        kind = match["kind"]
        prerelease = None if kind is None else Prerelease(PrereleaseKind(kind), int(match["number"]))
        return cls(
            int(match["major"]), int(match["minor"]), None if patch is None else int(patch), prerelease, match["suffix"]
        )

    def __str__(self) -> str:
        text = f"{self.major}.{self.minor}"
        if self.patch is not None:
            text += f".{self.patch}"
        if self.prerelease is not None:
            text += f"-{self.prerelease.kind.value}.{self.prerelease.number}"
        if self.suffix is not None:
            text += f"_{self.suffix}"
        return text


def is_external(version: Version) -> bool:
    """Checks whether a version is published outside Hartwig, to Docker Hub and as a GitHub release."""
    match version.prerelease:
        case Prerelease(kind=PrereleaseKind.ALPHA):
            return False
        case Prerelease() | None:
            return version.suffix is None
        case _:
            raise AssertionError(version.prerelease)


_NUMBER = r"(?:0|[1-9][0-9]*)"

_PATTERN = re.compile(
    rf"(?P<major>{_NUMBER})\.(?P<minor>{_NUMBER})(?:\.(?P<patch>{_NUMBER}))?"
    rf"(?:-(?P<kind>alpha|beta|rc)\.(?P<number>{_NUMBER}))?"
    r"(?:_(?P<suffix>[0-9a-zA-Z-]+(?:\.[0-9a-zA-Z-]+)*))?"
)
