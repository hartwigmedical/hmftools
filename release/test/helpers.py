from collections.abc import Mapping, Sequence
from pathlib import Path


def write_root_pom(repo: Path, modules: Sequence[str], properties: Mapping[str, str]) -> None:
    module_elements = "".join(f"<module>{module}</module>" for module in modules)
    property_elements = "".join(f"<{name}>{value}</{name}>" for name, value in properties.items())
    _write_pom(repo, f"<modules>{module_elements}</modules><properties>{property_elements}</properties>")


def write_module_pom(repo: Path, module: str, version: str, dependencies: Sequence[tuple[str, str]] = ()) -> None:
    dependency_elements = "".join(
        f"<dependency><groupId>{group}</groupId><artifactId>{artifact}</artifactId></dependency>"
        for group, artifact in dependencies
    )
    _write_pom(repo / module, f"<version>{version}</version><dependencies>{dependency_elements}</dependencies>")


def _write_pom(directory: Path, body: str) -> None:
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "pom.xml").write_text(f'<project xmlns="http://maven.apache.org/POM/4.0.0">{body}</project>')
