"""Repeat selected calculations and compare their output with the full transcript."""
import argparse
from contextlib import redirect_stdout
from difflib import unified_diff
from importlib import import_module
from io import StringIO
from pathlib import Path
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent

# The shared frame and window routines print a summary on their first call.
# Run those summaries in the same place as the full driver.
FIRST = {"goldenproduct": "goldenframes",
         "goldenfivebound": "goldenwindow",
         "goldenplain": "goldenwindow"}


def spans():
    """Read the inclusive, one-based intervals in the index, in driver order."""
    spans = {}
    last = 0
    for row in (HERE / "index.md").read_text(encoding="utf8").splitlines():
        if not row.startswith("| ["):
            continue
        name, a, b = re.match(
            r"^\| \[([a-z][a-z0-9_]*)\]\(\1\.py\) \| \[(\d+)(?:[–-](\d+))?\]",
            row).groups()
        lo, hi = int(a), int(b or a)
        assert name not in spans and lo == last + 1 and hi >= lo
        assert (HERE / (name + ".py")).is_file()
        spans[name] = (lo, hi)
        last = hi
    return spans


def batches(table):
    """Keep shared computations in the same process and free earlier caches."""
    names = list(table)
    ends = (20, 39, 56, 69, 92, 105, 117, 124, 134, 142, 145, 157,
            165, 173, 182, 190, 201, 225, 246, 262, 278, 294, 335)
    parts = [names[a:b] for a, b in zip((0,) + ends, ends)]
    # The last three families are interleaved in the manuscript. The first
    # reuses the same C++ calculation for all fourteen of its conclusions.
    tail = names[ends[-1]:]
    for prefix in ("octmultifive", "oct60"):
        parts.append([n for n in tail if n.startswith(prefix)])
        tail = [n for n in tail if not n.startswith(prefix)]
    parts.append(tail)
    assert all(parts) and sorted(n for part in parts for n in part) == sorted(names)
    assert all(FIRST[n] in part for part in parts for n in part if n in FIRST)
    return parts


def main():
    if not __debug__:
        raise SystemExit("Use Python without -O or PYTHONOPTIMIZE")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--list", action="store_true", help="show names and transcript lines")
    parser.add_argument("names", nargs="*", help="calculation names, for example inventory pueight")
    parser.add_argument("--batch", metavar="N", help="one numbered batch, or all for a complete replay in separate processes")
    args = parser.parse_args()
    table = spans()
    if args.batch is not None:
        if args.names:
            parser.error("choose either names or --batch")
        parts = batches(table)
        if args.batch == "all":
            for i, part in enumerate(parts, 1):
                print(f"Batch {i}/{len(parts)} ({len(part)} checks, starting with {part[0]})", flush=True)
                if not args.list:
                    subprocess.run([sys.executable, "-B", str(HERE / "replay.py"), *part], check=True)
            if not args.list:
                print(f"All {len(table)} calculations agree with the transcript.")
            return
        if not args.batch.isdecimal() or not 1 <= int(args.batch) <= len(parts):
            parser.error(f"choose a batch between 1 and {len(parts)}, or all")
        args.names = parts[int(args.batch) - 1]
        if args.list:
            table = {n: table[n] for n in args.names}
    if args.list:
        for name, (lo, hi) in table.items():
            print(f"{lo:4}-{hi:<4} {name}")
        return
    if not args.names:
        parser.error("name at least one calculation, or use --list")
    wanted = set(args.names)
    missing = wanted.difference(table)
    if missing:
        parser.error("unknown calculation " + ", ".join(sorted(missing)) + " (see --list)")
    wanted.update(FIRST[n] for n in args.names if n in FIRST)
    actual = {}
    for name in table:
        if name in wanted:
            print("Checking", name, flush=True)
            capture = StringIO()
            with redirect_stdout(capture):
                import_module(name).run()
            actual[name] = capture.getvalue().splitlines(keepends=True)

    # Compare only after completing the requested calculations.
    expected = (HERE / "expected.txt").read_text(encoding="utf8").splitlines(keepends=True)
    assert len(expected) == max(hi for lo, hi in table.values())
    for name, rows in actual.items():
        lo, hi = table[name]
        reference = expected[lo-1:hi]
        if rows != reference:
            diff = unified_diff(reference, rows, f"expected.txt L{lo}-L{hi}", name)
            raise SystemExit("".join(diff))
        print(f"{name} agrees with lines {lo}–{hi}.")
    print("All selected checks and transcript entries agree.")


if __name__ == "__main__":
    main()
