from hmftools_release.image import _render_run_script, jar_path
from hmftools_release.release import Module


def test_jar_path():
    assert jar_path(Module("sage"), "5.1-beta.5") == "/usr/share/java/sage_v5.1-beta.5.jar"


def test_render_run_script():
    template = '#!/bin/bash  \n\njava -jar __JAR_PATH__ "$@"\t\nexit'
    expected = '#!/bin/bash\n\njava -jar /usr/share/java/sage_v5.1.jar "$@"\nexit\n'
    assert _render_run_script(template, "/usr/share/java/sage_v5.1.jar") == expected
