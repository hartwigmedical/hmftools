import io
import subprocess

import pytest

from hmftools_release.docker import _run

TWO_LINES = "echo first line; echo second line"


class _FakeTerminal(io.StringIO):
    def isatty(self) -> bool:
        return True


def test_run():
    terminal = _FakeTerminal()
    _run(["sh", "-c", TWO_LINES], terminal)
    assert terminal.getvalue() == "\r\033[Kfirst line\r\033[Ksecond line\r\033[K"


# A tab is up to 8 columns wide, so a line cut by character count still wrapped, and the clear left its first row behind
def test_run_tabs(monkeypatch: pytest.MonkeyPatch):
    monkeypatch.setenv("COLUMNS", "20")
    terminal = _FakeTerminal()
    _run(["sh", "-c", r"printf 'a\tb\tc\td\n'"], terminal)
    assert terminal.getvalue() == "\r\033[Ka       b       c  \r\033[K"


# A failure prints the whole output, so the cause stays visible even when it is not on the last line
def test_run_failure():
    terminal = _FakeTerminal()
    with pytest.raises(subprocess.CalledProcessError):
        _run(["sh", "-c", f"{TWO_LINES}; exit 3"], terminal)
    assert terminal.getvalue().endswith("\r\033[Kfirst line\nsecond line\n")
