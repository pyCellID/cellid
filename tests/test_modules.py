"""Tests of single modules, written in C (tests/c/test_<module>.c).

Each test program is compiled together with the files of its module only
(src/<module>/*.c), and of the modules it uses (DEPENDENCIES), not with the
rest of Cell-ID: if the module needed anything else, it would not link. The program prints one line per check and
exits with 0 when all of them pass (docs/developer/reorganization.md, "Tests").

Every program is compiled as the Makefile compiles Cell-ID: with
``-ffp-contract=off`` (FP_FLAGS, C81) and linked with its libraries (LIBS, as
LDLIBS), which a module may not need. The program runs in a temporary folder,
where it can write its files.

The compiler is $CC (default ``cc``) and the flags are $CELLID_TEST_CFLAGS
(default ``-O2 -g``); ``make sanitize`` sets them to build with the
sanitizers. $CPPFLAGS and $LDFLAGS are used as ``make`` uses them, for
libraries in a non-standard place (Homebrew on macOS).
"""

import os
import shlex
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
PROGRAMS = sorted((ROOT / "tests" / "c").glob("test_*.c"))
FP_FLAGS = ["-ffp-contract=off"]
LIBS = ["-ltiff", "-lz", "-lm"]
PLAIN_MEMORY = ROOT / "src" / "memory" / "memory.c"
MEMORY_FOR_TESTS = ROOT / "tests" / "c" / "memory_for_tests.c"

# Modules that a module uses, compiled with its test program.
DEPENDENCIES = {"fret": ["regions"], "core": ["geometry"], "corrections": ["geometry"],
                "geometry": ["core"]}


def module_of(program):
    return program.stem.removeprefix("test_")


@pytest.mark.parametrize("program", PROGRAMS, ids=module_of)
def test_module(program, tmp_path):
    module = module_of(program)
    sources = sorted((ROOT / "src" / module).glob("*.c"))
    assert sources, f"no sources in src/{module}/"
    for used in DEPENDENCIES.get(module, []):
        sources += sorted((ROOT / "src" / used).glob("*.c"))
    # Every program links the cellid_malloc() of the tests, which can make a chosen
    # reservation fail, instead of the plain one (a link seam; tests/c/memory_for_tests.c).
    sources = [s for s in sources if s != PLAIN_MEMORY] + [MEMORY_FOR_TESTS]
    cc = os.environ.get("CC", "cc")
    flags = shlex.split(os.environ.get("CELLID_TEST_CFLAGS", "-O2 -g"))
    cppflags = shlex.split(os.environ.get("CPPFLAGS", ""))
    ldflags = shlex.split(os.environ.get("LDFLAGS", ""))
    binary = tmp_path / program.stem
    build = subprocess.run(
        [cc, *flags, *FP_FLAGS, "-I", str(ROOT / "include"), "-I", str(ROOT / "src"), "-I", str(ROOT / "tests" / "c"), *cppflags, str(program), *map(str, sources),
         *ldflags, "-o", str(binary), *LIBS],
        capture_output=True, text=True)
    assert build.returncode == 0, build.stderr
    env = dict(os.environ, ASAN_OPTIONS=os.environ.get("ASAN_OPTIONS", "detect_leaks=0"))
    # A timeout turns a program that loops for ever into a failure (B38).
    run = subprocess.run([str(binary)], capture_output=True, text=True, env=env, cwd=tmp_path,
                         timeout=120)
    assert run.returncode == 0, run.stdout + run.stderr
