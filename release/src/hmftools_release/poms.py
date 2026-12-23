import re
from collections.abc import Collection, Sequence
from pathlib import Path
from xml.etree import ElementTree

from hmftools_release.release import Module

### Call by module name ###


def modules(repo: Path) -> Sequence[Module]:
    return [Module(_text(element)) for element in _root(repo / "pom.xml").findall("pom:modules/pom:module", _NAMESPACE)]


def module_version(repo: Path, module: Module) -> str:
    """Returns the version in the module's POM, resolving a ${...} reference against the root POM properties."""
    version = _root(repo / module / "pom.xml").findtext("pom:version", namespaces=_NAMESPACE)
    if version is None:
        raise ValueError(f"No version in the POM of {module}")
    match = _PROPERTY_REFERENCE.fullmatch(version)
    if match is None:
        return version
    property_name = match["property"]
    value = _root(repo / "pom.xml").findtext(f"pom:properties/pom:{property_name}", namespaces=_NAMESPACE)
    if value is None:
        raise ValueError(f"Version of {module} is {version}, but the root POM has no property {property_name}")
    return value


def direct_dependencies(repo: Path, module: Module) -> Collection[Module]:
    """Returns the hmftools modules that the module's POM declares as dependencies."""
    hmftools_modules = set(modules(repo))
    dependencies = _root(repo / module / "pom.xml").iterfind(".//pom:dependencies/pom:dependency", _NAMESPACE)
    return {
        Module(artifact_id)
        for dependency in dependencies
        if dependency.findtext("pom:groupId", namespaces=_NAMESPACE) == "com.hartwig"
        and (artifact_id := dependency.findtext("pom:artifactId", namespaces=_NAMESPACE)) in hmftools_modules
    }


_NAMESPACE = {"pom": "http://maven.apache.org/POM/4.0.0"}

_PROPERTY_REFERENCE = re.compile(r"\$\{(?P<property>[^}]+)}")


def _root(pom: Path) -> ElementTree.Element:
    return ElementTree.parse(pom).getroot()


def _text(element: ElementTree.Element) -> str:
    if element.text is None:
        raise ValueError(f"Empty <{element.tag}> element")
    return element.text.strip()
