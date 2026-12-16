#!/usr/bin/env python3
"""Compare the compiled code of src/ with a base revision, function by function.

Use it when functions move from one file to another (the reorganization by
module, docs/developer/reorganization.md). ``make check-unchanged`` compares
whole files, so it cannot tell a moved function from a changed one.

Every .c file of src/ (and of its module folders) is compiled in the base
revision and in the working tree, and gcc writes the code of each function
as it stands after its optimizations, in its intermediate language (GIMPLE,
the "optimized" dump of -fdump-tree-optimized). This is compared instead of
the assembly: the assembly also carries the choices gcc makes for the
machine (which register holds a value, in what order two independent
instructions go), and those can change when the rest of the file changes,
even if the function does not (two constant loads swapped and two registers
exchanged in segment.c, found with the moves of output and tracking).

Inlining is turned off (-fno-inline): a function and the one it calls may end
up in different files, and then the compiler can no longer inline one into
the other. For the same reason the analyses across functions are turned off
(-fno-ipa-...): with the callee in the same file, gcc may learn that it does
not change a global variable and keep that variable in a register across the
call; once the callee is in another file it reads it again (found with the
move of geometry, in find_cells(), make_boundary_list(), remove_overlaps()).
Temporaries that gcc numbers across the whole file (name.123) are
renumbered inside each function. Then:

- a function that stays in the same file must have the same code;
- a function that moved to another file is reported apart, with whether its
  code is the same (it may not be, if its new file gives the compiler a
  different context, such as the size of an array it uses), with its diff;
- a function that appears or disappears is a difference.

Usage: python3 tests/check_functions_unchanged.py [base]   (default: origin/main)
Exit status: 0 when nothing but moves differ, 1 otherwise.
"""

import difflib
import re
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
IPA = ["-fno-ipa-modref", "-fno-ipa-reference", "-fno-ipa-pure-const", "-fno-ipa-sra",
       "-fno-ipa-cp", "-fno-ipa-icf", "-fno-ipa-vrp", "-fno-ipa-bit-cp", "-fno-ipa-ra"]
FLAGS = ["-O2", "-fno-inline", *IPA, "-w", "-ffp-contract=off", "-fdump-tree-optimized", "-c"]
HEADER = re.compile(r"^;; Function (\S+) \(", re.M)
TEMPORARY = re.compile(r"(?<![\w.])([A-Za-z_][A-Za-z0-9_]*?)\.(\d+)(?=_\d+\b|\b)")


def functions(dump):
    """{function: lines} from one -fdump-tree-optimized file."""
    text = Path(dump).read_text()
    heads = list(HEADER.finditer(text))
    result = {}
    for k, head in enumerate(heads):
        end = heads[k + 1].start() if k + 1 < len(heads) else len(text)
        body = text[head.end():end].split("\n", 1)[1]  # drop the header's uids
        body = re.sub(r"\bD\.\d+", "D", body)
        names = {}
        body = TEMPORARY.sub(
            lambda m: names.setdefault(m.group(0), f"{m.group(1)}.#{len(names)}"), body)
        result[head.group(1)] = [line for line in body.split("\n")
                                 if line.strip() and not line.startswith("Removing basic block")]
    return result


def compile_tree(src, workdir):
    """{function: (file, code)} for every .c file under src/."""
    found = {}
    for c_file in sorted(list(src.glob("*.c")) + list(src.glob("*/*.c"))):
        rel = c_file.relative_to(src.parent)
        out = Path(workdir) / str(rel).replace("/", "_")
        out.mkdir()
        subprocess.run(["gcc", *FLAGS, "-I", str(src), "-I", str(c_file.parent),
                        str(c_file), "-o", "object.o"], cwd=out, check=True)
        dump = next(out.glob("*.optimized"))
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

    same, moved, moved_diff, changed = [], [], [], []
    for name in sorted(set(old) & set(new)):
        (old_file, old_code), (new_file, new_code) = old[name], new[name]
        if old_file == new_file:
            (same if old_code == new_code else changed).append(name)
        else:
            (moved if old_code == new_code else moved_diff).append((name, old_file, new_file))
    gone = sorted(set(old) - set(new))
    added = sorted(set(new) - set(old))

    for name in changed:
        print(f"CHANGED  {name} ({new[name][0]})")
        show_diff(old[name][1], new[name][1])
    for name, a, b in moved:
        print(f"moved    {name}: {a} -> {b}, same code")
    for name, a, b in moved_diff:
        print(f"moved    {name}: {a} -> {b}, different code (other context in its new file)")
        show_diff(old[name][1], new[name][1])
    for name in gone:
        print(f"GONE     {name} ({old[name][0]})")
    for name in added:
        print(f"NEW      {name} ({new[name][0]})")

    ok = not (changed or gone or added)
    print(f"{'OK  ' if ok else 'FAIL'} check_functions_unchanged: {len(same)} functions with the "
          f"same code in the same file, {len(moved) + len(moved_diff)} moved, "
          f"{len(changed) + len(gone) + len(added)} other differences (base {base})")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
