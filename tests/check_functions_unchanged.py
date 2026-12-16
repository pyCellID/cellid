#!/usr/bin/env python3
"""Compare the compiled code of src/ with a base revision, function by function.

Use it when functions move from one file to another (the reorganization by
module, docs/developer/reorganization.md). ``make check-unchanged`` compares
whole files, so it cannot tell a moved function from a changed one.

Every .c file of src/ (and of its module folders) is compiled to assembly, in
the base revision and in the working tree. In the assembly of each function,
constants (.LCn) are replaced by the bytes the instruction reads, local labels
are renumbered, and calls through the PLT are written as plain calls, so the
comparison does not depend on how the compiler numbers or reaches things in
each file. Inlining is turned off (-fno-inline): a function and the one it
calls may end up in different files, and then the compiler can no longer
inline one into the other. This compares each function's own code. Then:

- a function that stays in the same file must compile to the same code;
- a function that moved to another file is reported apart, with whether its
  code is the same (it may not be, if its new file gives the compiler a
  different context, such as the size of an array it uses);
- a function that appears or disappears is a difference;
- a function whose instructions are the same but in another order inside a
  block (between labels and jumps) is reported as reordered, without failing:
  some versions of gcc order independent instructions differently when the
  rest of the file changes (two constant loads swapped in
  calculate_global_stats_from_interior_and_boundary(), found with the move
  of output). Its diff is shown, to be read by eye.

Usage: python3 tests/check_functions_unchanged.py [base]   (default: origin/main)
Exit status: 0 when nothing but moves differ, 1 otherwise.
"""

import ast
import difflib
import os
import re
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FLAGS = ["-O2", "-fno-inline", "-g0", "-w", "-ffp-contract=off", "-ffunction-sections", "-S"]
DATA = re.compile(r"^\s+\.(long|quad|byte|value|word|string|ascii|zero|align)\b")


def to_bytes(directive):
    """Bytes produced by one data directive of the assembler."""
    op, _, arg = directive.replace("\t", " ").partition(" ")
    arg = arg.strip()
    if op == ".string":
        return ast.literal_eval(arg).encode("latin-1") + b"\0"
    if op == ".ascii":
        return ast.literal_eval(arg).encode("latin-1")
    if op == ".zero":
        return bytes(int(arg))
    sizes = {".byte": 1, ".value": 2, ".word": 2, ".long": 4, ".quad": 8}
    try:
        value = int(arg, 0)
    except ValueError:  # an address, such as `.quad name`: keep the name
        return ("<" + arg + ">").encode()
    return (value % (1 << (8 * sizes[op]))).to_bytes(sizes[op], "little")


def width(instruction):
    """Bytes a floating-point or vector instruction reads from a constant."""
    op = instruction.split()[0] if instruction.split() else ""
    if op.endswith("ss") or op == "movd":
        return 4
    if op.endswith("sd") or op == "movq":
        return 8
    if op.endswith(("ps", "pd", "dqa", "dqu")) or op.startswith("p"):
        return 16
    return None


def functions(path):
    """Normalized assembly of each function in one `gcc -S` output."""
    lines = Path(path).read_text().split("\n")
    consts, alias, bodies = {}, {}, {}
    current, i = None, 0
    while i < len(lines):
        line = lines[i]
        m = re.match(r"^\s+\.set\s+(\.LC\d+),\s*(\.LC\d+)(?:\+(\d+))?$", line)
        if m:
            alias[m.group(1)] = (m.group(2), int(m.group(3) or 0))
            i += 1
            continue
        m = re.match(r"^(\.LC\d+):$", line)
        if m:
            data, j = b"", i + 1
            while j < len(lines) and DATA.match(lines[j]):
                if ".align" not in lines[j]:
                    data += to_bytes(lines[j].strip())
                j += 1
            consts[m.group(1)] = data
            i = j
            continue
        m = re.match(r"^([A-Za-z_]\w*):$", line)
        if m and current is None and ".LFB" in "".join(lines[i + 1:i + 3]):
            current = m.group(1)
            bodies[current] = []
        elif current and re.match(r"^\s+\.size\s+" + re.escape(current) + ",", line):
            current = None
        elif current:
            text = line.strip()
            if text and not text.startswith((".cfi", ".p2align", ".loc", ".file", ".LFB", ".LFE")):
                bodies[current].append(text)
        i += 1

    def constant(name, size):
        offset = 0
        while name in alias:
            name, extra = alias[name]
            offset += extra
        if name not in consts:
            return name
        data = consts[name][offset:]
        return "[" + (data[:size] if size else data).hex() + "]"

    result = {}
    for name, body in bodies.items():
        labels = {}

        def label(match):
            return labels.setdefault(match.group(0), ".L%d" % len(labels))

        out = []
        for text in body:
            text = re.sub(r"\.LC\d+", lambda m, w=width(text): constant(m.group(0), w), text)
            text = text.replace("@PLT", "")
            out.append(re.sub(r"\.L\d+\b", label, text))
        result[name] = out
    return result


def blocks(code):
    """The instructions of each block (split at labels and jumps), sorted."""
    result, block = [], []
    for line in code:
        if line.endswith(":"):
            result.append(sorted(block))
            block = [line]
        elif line.split()[0].startswith(("j", "ret", "call")):
            block.append(line)
            result.append(sorted(block))
            block = []
        else:
            block.append(line)
    result.append(sorted(block))
    return result


def compile_tree(src, workdir):
    """{function: (file, assembly)} for every .c file under src/."""
    found = {}
    for c_file in sorted(list(src.glob("*.c")) + list(src.glob("*/*.c"))):
        rel = c_file.relative_to(src.parent)
        out = Path(workdir) / (str(rel).replace("/", "_") + ".s")
        subprocess.run(["gcc", *FLAGS, "-I", str(src), "-I", str(c_file.parent),
                        str(c_file), "-o", str(out)], check=True)
        for name, body in functions(out).items():
            found[name] = (str(rel), body)
    return found


def main():
    base = sys.argv[1] if len(sys.argv) > 1 else "origin/main"
    with tempfile.TemporaryDirectory() as tmp:
        tree = Path(tmp) / "base"
        subprocess.run(["git", "-C", str(ROOT), "worktree", "add", "--quiet", "--detach",
                        str(tree), base], check=True)
        try:
            os.makedirs(Path(tmp) / "old")
            os.makedirs(Path(tmp) / "new")
            old = compile_tree(tree / "src", Path(tmp) / "old")
            new = compile_tree(ROOT / "src", Path(tmp) / "new")
        finally:
            subprocess.run(["git", "-C", str(ROOT), "worktree", "remove", "--force", str(tree)])

    same, moved, moved_diff, changed, reordered = [], [], [], [], []
    for name in sorted(set(old) & set(new)):
        (old_file, old_code), (new_file, new_code) = old[name], new[name]
        if old_file == new_file:
            if old_code == new_code:
                same.append(name)
            elif blocks(old_code) == blocks(new_code):
                reordered.append(name)
            else:
                changed.append(name)
        else:
            (moved if old_code == new_code else moved_diff).append((name, old_file, new_file))
    gone = sorted(set(old) - set(new))
    added = sorted(set(new) - set(old))

    for name in reordered:
        print(f"reorder  {name} ({new[name][0]}): same instructions, other order")
        diff = difflib.unified_diff(old[name][1], new[name][1], "before", "after",
                                    lineterm="", n=2)
        for line in list(diff)[:40]:
            print("         " + line)
    for name in changed:
        print(f"CHANGED  {name} ({new[name][0]})")
        diff = difflib.unified_diff(old[name][1], new[name][1], "before", "after",
                                    lineterm="", n=2)
        for line in list(diff)[:40]:
            print("         " + line)
    for name, a, b in moved:
        print(f"moved    {name}: {a} -> {b}, same code")
    for name, a, b in moved_diff:
        print(f"moved    {name}: {a} -> {b}, compiled differently (different context in its new file)")
    for name in gone:
        print(f"GONE     {name} ({old[name][0]})")
    for name in added:
        print(f"NEW      {name} ({new[name][0]})")

    ok = not (changed or gone or added)
    print(f"{'OK  ' if ok else 'FAIL'} check_functions_unchanged: {len(same)} functions with the "
          f"same code in the same file, {len(reordered)} reordered, "
          f"{len(moved) + len(moved_diff)} moved, "
          f"{len(changed) + len(gone) + len(added)} other differences (base {base})")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
