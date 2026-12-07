from pathlib import Path

import pytest
from helpers import write_module_pom, write_root_pom

from hmftools_release import poms


def test_modules(tmp_path: Path):
    write_root_pom(tmp_path, ["hmf-common", "sage"], {})
    assert poms.modules(tmp_path) == ["hmf-common", "sage"]


def test_module_version(tmp_path: Path):
    write_root_pom(tmp_path, ["sage", "orange-datamodel"], {"sage.version": "5.1-SNAPSHOT"})
    write_module_pom(tmp_path, "sage", "${sage.version}")
    write_module_pom(tmp_path, "orange-datamodel", "local-SNAPSHOT")
    assert poms.module_version(tmp_path, "sage") == "5.1-SNAPSHOT"
    assert poms.module_version(tmp_path, "orange-datamodel") == "local-SNAPSHOT"


def test_module_version_missing_property(tmp_path: Path):
    write_root_pom(tmp_path, ["sage"], {})
    write_module_pom(tmp_path, "sage", "${sage.version}")
    with pytest.raises(ValueError):
        poms.module_version(tmp_path, "sage")


def test_direct_dependencies(tmp_path: Path):
    write_root_pom(tmp_path, ["hmf-common", "orange-datamodel", "sage"], {})
    dependencies = [("com.hartwig", "hmf-common"), ("com.hartwig", "not-a-module"), ("org.other", "orange-datamodel")]
    write_module_pom(tmp_path, "sage", "1.0", dependencies)
    assert poms.direct_dependencies(tmp_path, "sage") == {"hmf-common"}
