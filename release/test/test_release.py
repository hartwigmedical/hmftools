import pytest

from hmftools_release.release import Module, Release, dependency_version, parse_tag
from hmftools_release.version import Version


def test_parse_tag():
    assert parse_tag("sage-v5.1-beta.5") == Release(Module("sage"), Version.from_str("5.1-beta.5"))
    assert parse_tag("v-chord-v1.0") == Release(Module("v-chord"), Version.from_str("1.0"))


@pytest.mark.parametrize("tag", ["sage-5.1", "sage-v", "Sage-v5.1", "sage-v5.1-", "-v5.1"])
def test_parse_tag_invalid(tag: str):
    with pytest.raises(ValueError):
        parse_tag(tag)


def test_dependency_version():
    assert dependency_version(parse_tag("sage-v5.1-beta.5")) == "sage-5.1-beta.5"
