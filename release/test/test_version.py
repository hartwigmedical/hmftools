import pytest

from hmftools_release.version import Prerelease, PrereleaseKind, Version, is_external


def test_from_str():
    assert Version.from_str("5.1") == Version(5, 1, None, None, None)
    assert Version.from_str("2.10.3-rc.12_hotfix.v2-x") == Version(
        2, 10, 3, Prerelease(PrereleaseKind.RC, 12), "hotfix.v2-x"
    )


@pytest.mark.parametrize(
    "text", ["5.1", "5.1.0", "5.1-alpha.1", "5.1-beta.5", "5.1.2-rc.3", "5.1_test", "0.0-beta.0_a.b"]
)
def test_from_str_round_trip(text: str):
    assert str(Version.from_str(text)) == text


@pytest.mark.parametrize(
    "text",
    ["5", "5.1.2.3", "v5.1", "5.1-beta", "5.1-gamma.1", "5.1.rc1", "5.01", "5.1-beta.01", "5.1_", "5.1_a..b", "5.1\n"],
)
def test_from_str_invalid(text: str):
    with pytest.raises(ValueError):
        Version.from_str(text)


@pytest.mark.parametrize(
    ("text", "external"),
    [
        ("5.1", True),
        ("5.1.2", True),
        ("5.1-beta.5", True),
        ("5.1-rc.1", True),
        ("5.1-alpha.1", False),
        ("5.1_test", False),
        ("5.1-beta.5_test", False),
    ],
)
def test_is_external(text: str, external: bool):
    assert is_external(Version.from_str(text)) == external
