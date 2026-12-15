import tomllib
from collections.abc import Mapping
from collections.abc import Set as AbstractSet
from dataclasses import dataclass
from pathlib import Path

### Call by module name ###


@dataclass(frozen=True)
class MavenRepo:
    url: str
    id: str


@dataclass(frozen=True)
class GithubRepo:
    name: str
    api_url: str
    uploads_url: str


@dataclass(frozen=True)
class PublishTargets:
    """Where a release publishes to: the Maven repo, the internal and external image repos, and the GitHub repo."""

    maven: MavenRepo
    internal_image_repo: str
    external_image_repo: str
    github: GithubRepo


def load(path: Path) -> PublishTargets:
    with path.open("rb") as file:
        tables = tomllib.load(file)
    if tables.keys() != {"maven", "images", "github"}:
        raise ValueError(f"Expected tables maven, images and github in {path}, found {sorted(tables)}")
    maven = _text_values(tables["maven"], {"url", "id"}, "maven", path)
    images = _text_values(tables["images"], {"internal_repo", "external_repo"}, "images", path)
    github = _text_values(tables["github"], {"repo", "api_url", "uploads_url"}, "github", path)
    return PublishTargets(
        MavenRepo(maven["url"], maven["id"]),
        images["internal_repo"],
        images["external_repo"],
        GithubRepo(github["repo"], github["api_url"], github["uploads_url"]),
    )


def _text_values(table: object, keys: AbstractSet[str], name: str, path: Path) -> Mapping[str, str]:
    if not isinstance(table, dict) or table.keys() != keys:
        raise ValueError(f"Expected table {name} in {path} to hold exactly {sorted(keys)}")
    values = {key: value for key, value in table.items() if isinstance(value, str)}
    if values.keys() != keys:
        raise ValueError(f"Expected only text values in table {name} in {path}")
    return values
