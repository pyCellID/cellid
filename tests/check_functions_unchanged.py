#!/usr/bin/env python3
"""Compare the code of src/ with a base revision, function by function.

Use it when functions move from one file to another (the reorganization by
module, docs/developer/reorganization.md). ``make check-unchanged`` compares
whole files, so it cannot tell a moved function from a changed one.

Every .c file of src/ (and of its module folders) is compiled in the base
revision and in the working tree, and gcc writes each function in its
intermediate language right after reading it, before any optimization
(GIMPLE, the "gimple" dump of -fdump-tree-gimple). At that point the code of
a function depends only on its own text and on the declarations it uses:
macros are expanded, constants folded and types resolved, so a changed
constant, type or call shows, but nothing depends on what else is in the
file.

Later stages do depend on the rest of the file, and earlier versions of this
check, which compared them, stumbled on it: the assembly (registers and the
order of instructions chosen differently, with the moves of output and
tracking) and gcc's optimized code (a global variable read again after a call
once the callee or the variable's definition was in another file, with the
moves of geometry and of the shared state to core). None of those were
changes to a function's code.

Labels and temporaries, which gcc numbers across the whole file, are
renumbered inside each function in the order they appear. Then:

- a function that stays in the same file must have the same code;
- a function that moved to another file must have the same code too;
- a function that appears or disappears is a difference.

Usage: python3 tests/check_functions_unchanged.py [base]   (default: origin/main)
Exit status: 0 when every function has the same code, 1 otherwise.
"""

import difflib
import re
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FLAGS = ["-O0", "-w", "-ffp-contract=off", "-fdump-tree-gimple", "-c"]
# A function starts with its signature at the start of a line, then "{".
HEADER = re.compile(r"^(?![ {}])[^\n]*?\b(\w+) \([^\n]*\)\n\{\n", re.M)
# Numbers gcc gives across the file: D.1234, name.12, name.12_3, _34, <D.1234>.
NUMBERED = re.compile(r"\b(?:D\.\d+|[A-Za-z_]\w*?\.\d+(?:_\d+)?|[A-Za-z_]\w*?_\d+|_\d+)\b")


def functions(dump):
    """{function: lines} from one -fdump-tree-gimple file."""
    text = Path(dump).read_text()
    heads = list(HEADER.finditer(text))
    result = {}
    for k, head in enumerate(heads):
        end = heads[k + 1].start() if k + 1 < len(heads) else len(text)
        names = {}

        def rename(match):
            word = match.group(0)
            if word not in names:
                stem = re.sub(r"[._]?\d+(?:_\d+)?$", "", word)
                names[word] = f"{stem}#{len(names)}"
            return names[word]

        body = [line for line in text[head.end():end].split("\n") if line.strip()]
        # gcc prints the attributes of the next function (such as access, for
        # an array parameter) before its signature, so they end up here.
        while body and body[-1].startswith("__attribute__"):
            body.pop()
        result[head.group(1)] = [NUMBERED.sub(rename, line) for line in body]
    return result


def compile_tree(src, workdir):
    """{function: (file, code)} for every .c file under src/."""
    found = {}
    for c_file in sorted(list(src.glob("*.c")) + list(src.glob("*/*.c"))):
        rel = c_file.relative_to(src.parent)
        out = Path(workdir) / str(rel).replace("/", "_")
        out.mkdir()
        subprocess.run(["gcc", *FLAGS, "-I", str(src.parent / "include"), "-I", str(src),
                        # Only for #include "..." : with -I, src/core/limits.h
                        # would hide the system's <limits.h>.
                        "-iquote", str(c_file.parent),
                        str(c_file), "-o", "object.o"], cwd=out, check=True)
        dump = next(out.glob("*.gimple"))
        for name, body in functions(dump).items():
            found[name] = (str(rel), body)
    return found


def show_diff(old, new):
    diff = difflib.unified_diff(old, new, "before", "after", lineterm="", n=2)
    for line in list(diff)[:40]:
        print("         " + line)


def main():
    base = sys.argv[1] if len(sys.argv) > 1 else "origin/main"
    with tempfile.TemporaryDirectory() as tmp:
        tree = Path(tmp) / "base"
        subprocess.run(["git", "-C", str(ROOT), "worktree", "add", "--quiet", "--detach",
                        str(tree), base], check=True)
        try:
            (Path(tmp) / "old").mkdir()
            (Path(tmp) / "new").mkdir()
            old = compile_tree(tree / "src", Path(tmp) / "old")
            new = compile_tree(ROOT / "src", Path(tmp) / "new")
        finally:
            subprocess.run(["git", "-C", str(ROOT), "worktree", "remove", "--force", str(tree)])

    same, moved, changed = [], [], []
    for name in sorted(set(old) & set(new)):
        (old_file, old_code), (new_file, new_code) = old[name], new[name]
        if old_code != new_code:
            changed.append(name)
        elif old_file == new_file:
            same.append(name)
        else:
            moved.append((name, old_file, new_file))
    gone = sorted(set(old) - set(new))
    added = sorted(set(new) - set(old))

    for name in changed:
        where = old[name][0] if old[name][0] == new[name][0] else f"{old[name][0]} -> {new[name][0]}"
        print(f"CHANGED  {name} ({where})")
        show_diff(old[name][1], new[name][1])
    for name, a, b in moved:
        print(f"moved    {name}: {a} -> {b}, same code")
    for name in gone:
        print(f"GONE     {name} ({old[name][0]})")
    for name in added:
        print(f"NEW      {name} ({new[name][0]})")

    ok = not (changed or gone or added)
    print(f"{'OK  ' if ok else 'FAIL'} check_functions_unchanged: {len(same)} functions with the "
          f"same code in the same file, {len(moved)} moved with the same code, "
          f"{len(changed) + len(gone) + len(added)} differences (base {base})")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
