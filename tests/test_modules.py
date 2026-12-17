"""Tests of single modules, written in C (tests/c/test_<module>.c).

Each test program is compiled together with the files of its module only
(src/<module>/*.c), not with the rest of Cell-ID: if the module needed
anything else, it would not link. The program prints one line per check and
exits with 0 when all of them pass (docs/developer/reorganization.md, "Tests").

The compiler is $CC (default ``cc``) and the flags are $CELLID_TEST_CFLAGS
(default ``-O2 -g``); ``make sanitize`` sets them to build with the
sanitizers.
"""

import os
import shlex
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
PROGRAMS = sorted((ROOT / "tests" / "c").glob("test_*.c"))


def module_of(program):
    return program.stem.removeprefix("test_")


@pytest.mark.parametrize("program", PROGRAMS, ids=module_of)
def test_module(program, tmp_path):
    sources = sorted((ROOT / "src" / module_of(program)).glob("*.c"))
    assert sources, f"no sources in src/{module_of(program)}/"
    cc = os.environ.get("CC", "cc")
    flags = shlex.split(os.environ.get("CELLID_TEST_CFLAGS", "-O2 -g"))
    binary = tmp_path / program.stem
    build = subprocess.run(
        [cc, *flags, "-I", str(ROOT / "src"), str(program), *map(str, sources),
         "-o", str(binary)],
        capture_output=True, text=True)
    assert build.returncode == 0, build.stderr
    env = dict(os.environ, ASAN_OPTIONS=os.environ.get("ASAN_OPTIONS", "detect_leaks=0"))
    run = subprocess.run([str(binary)], capture_output=True, text=True, env=env)
    assert run.returncode == 0, run.stdout + run.stderr
