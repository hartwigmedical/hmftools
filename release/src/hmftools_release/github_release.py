import time
from collections.abc import Mapping
from dataclasses import dataclass
from typing import Any

import jwt
import requests

from hmftools_release import java_build, targets
from hmftools_release.release import Release

### Call by module name ###


@dataclass(frozen=True)
class GithubApp:
    client_id: str
    installation_id: str
    private_key: str


def create(release: Release, jar: java_build.JarWithDependencies, app: GithubApp, repo: targets.GithubRepo) -> str:
    """Creates the GitHub release for a tag and attaches the JAR as <module>_v<version>.jar."""
    token = _installation_token(app, repo)
    created = _create_release(release, token, repo)
    _upload_jar(release, jar, created["id"], token, repo)
    return created["html_url"]


_TOKEN_LIFETIME_SECONDS = 600


def _installation_token(app: GithubApp, repo: targets.GithubRepo) -> str:
    now = int(time.time())
    payload = {"iat": now, "exp": now + _TOKEN_LIFETIME_SECONDS, "iss": app.client_id}
    app_token = jwt.encode(payload, app.private_key, algorithm="RS256")
    url = f"{repo.api_url}/app/installations/{app.installation_id}/access_tokens"
    response = requests.post(url, headers=_headers(app_token))
    response.raise_for_status()
    return response.json()["token"]


def _create_release(release: Release, token: str, repo: targets.GithubRepo) -> dict[str, Any]:
    url = f"{repo.api_url}/repos/{repo.name}/releases"
    response = requests.post(url, json=_release_request(release), headers=_headers(token))
    response.raise_for_status()
    return response.json()


def _release_request(release: Release) -> Mapping[str, object]:
    name = f"{release.module} v{release.version}"
    return {
        "tag_name": f"{release.module}-v{release.version}",
        "target_commitish": "master",
        "name": name,
        "body": f"Description of release {name}",
        "prerelease": True,
        "generate_release_notes": True,
    }


def _upload_jar(
    release: Release, jar: java_build.JarWithDependencies, release_id: int, token: str, repo: targets.GithubRepo
) -> None:
    url = f"{repo.uploads_url}/repos/{repo.name}/releases/{release_id}/assets"
    headers = {**_headers(token), "Content-Type": "application/octet-stream"}
    params = {"name": f"{release.module}_v{release.version}.jar"}
    response = requests.post(url, params=params, headers=headers, data=jar.path.read_bytes())
    response.raise_for_status()


def _headers(token: str) -> Mapping[str, str]:
    return {
        "Accept": "application/vnd.github+json",
        "Authorization": f"Bearer {token}",
        "X-GitHub-Api-Version": "2022-11-28",
    }
