from hmftools_release.github_release import _release_request
from hmftools_release.release import parse_tag


def test_release_request():
    assert _release_request(parse_tag("sage-v5.1-beta.5")) == {
        "tag_name": "sage-v5.1-beta.5",
        "target_commitish": "master",
        "name": "sage v5.1-beta.5",
        "body": "Description of release sage v5.1-beta.5",
        "prerelease": True,
        "generate_release_notes": True,
    }
