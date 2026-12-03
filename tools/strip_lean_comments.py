#!/usr/bin/env python3
"""Print Lean sources with comments removed, so a token scan sees code only.

Lean block comments nest, so this keeps a depth counter rather than searching for the first
closing marker. Line comments run to end of line. String literals are preserved verbatim,
because a forbidden token inside one is data, not a definition.
"""
import sys
import os


def strip(src: str) -> str:
    out = []
    i = 0
    n = len(src)
    depth = 0
    in_str = False
    while i < n:
        if in_str:
            ch = src[i]
            if ch == "\\" and i + 1 < n:
                out.append(src[i:i + 2])
                i += 2
                continue
            if ch == '"':
                in_str = False
            out.append(ch)
            i += 1
            continue
        if depth == 0 and src.startswith("/-", i):
            depth = 1
            i += 2
            continue
        if depth > 0:
            if src.startswith("/-", i):
                depth += 1
                i += 2
                continue
            if src.startswith("-/", i):
                depth -= 1
                i += 2
                continue
            i += 1
            continue
        if src.startswith("--", i):
            while i < n and src[i] != "\n":
                i += 1
            continue
        if src[i] == '"':
            in_str = True
            out.append(src[i])
            i += 1
            continue
        out.append(src[i])
        i += 1
    return "".join(out)


def main() -> int:
    for arg in sys.argv[1:]:
        if os.path.isdir(arg):
            for root, _, files in os.walk(arg):
                for f in sorted(files):
                    if f.endswith(".lean"):
                        path = os.path.join(root, f)
                        print("# file: " + path)
                        sys.stdout.write(strip(open(path, encoding="utf-8").read()))
                        print()
        elif arg.endswith(".lean"):
            print("# file: " + arg)
            sys.stdout.write(strip(open(arg, encoding="utf-8").read()))
            print()
    return 0


if __name__ == "__main__":
    sys.exit(main())
