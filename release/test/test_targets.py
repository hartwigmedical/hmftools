from pathlib import Path

import pytest

from hmftools_release.targets import GithubRepo, MavenRepo, PublishTargets, load

TARGETS = """
[maven]
url = "https://maven.example/repo"
id = "example"

[images]
internal_repo = "registry.example/internal"
external_repo = "external"

[github]
repo = "owner/name"
api_url = "https://api.example"
uploads_url = "https://uploads.example"
"""


def test_load(tmp_path: Path):
    path = tmp_path / "targets.toml"
    path.write_text(TARGETS)
    assert load(path) == PublishTargets(
        MavenRepo("https://maven.example/repo", "example"),
        "registry.example/internal",
        "external",
        GithubRepo("owner/name", "https://api.example", "https://uploads.example"),
    )


@pytest.mark.parametrize(
    "text", [TARGETS.replace('id = "example"', ""), TARGETS + "extra = 1\n", TARGETS.replace('"example"', "1")]
)
def test_load_invalid(tmp_path: Path, text: str):
    path = tmp_path / "targets.toml"
    path.write_text(text)
    with pytest.raises(ValueError):
        load(path)


def test_load_committed_targets():
    load(Path(__file__).parents[1] / "publish_targets.toml")
