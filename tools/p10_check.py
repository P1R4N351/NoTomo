#!/usr/bin/env python3
"""Static NASA Power-of-Ten checks for NoTomo core C sources."""

import pathlib
import re
import sys

FORBIDDEN = (
    (r"\bwhile\s*\(", "while"),
    (r"\bgoto\s+", "goto"),
    (r"\b(malloc|calloc|realloc|free)\s*\(", "heap"),
)


def find_sig_start(lines, brace_idx):
    idx = brace_idx
    while idx > 0:
        prev = lines[idx - 1].strip()
        if not prev or prev.endswith((";", "}", "*/")) or prev.startswith("#"):
            break
        idx -= 1
    return idx


def check_file(path):
    bad = []
    txt = path.read_text(encoding="utf-8")
    lines = txt.splitlines()
    for pat, label in FORBIDDEN:
        if re.search(pat, txt):
            bad.append(f"{path}: forbidden {label}")

    depth = 0
    fn_start = None
    fn_name = None
    max_span = 0
    fn_count = 0
    for i, ln in enumerate(lines, 1):
        if depth == 0 and "{" in ln and not ln.lstrip().startswith(("typedef", "struct", "enum")):
            sig_idx = find_sig_start(lines, i - 1)
            sig = " ".join(x.strip() for x in lines[sig_idx:i])
            if "(" in sig and ")" in sig and "=" not in sig:
                fn_start = sig_idx + 1
                fn_name = sig.split("(")[0].strip().split()[-1].lstrip("*")
        depth += ln.count("{") - ln.count("}")
        if fn_start is not None and depth == 0:
            span = i - fn_start + 1
            fn_count += 1
            max_span = max(max_span, span)
            if span > 60:
                bad.append(f"{path}:{fn_start} {fn_name} is {span} lines (>60)")
            fn_start = None
            fn_name = None
    return bad, fn_count, max_span


def main():
    files = sorted(pathlib.Path("src").glob("notomo_*.c"))
    bad = []
    total_fns = 0
    overall_max = 0
    for p in files:
        file_bad, fns, mspan = check_file(p)
        bad.extend(file_bad)
        total_fns += fns
        overall_max = max(overall_max, mspan)
    print(f"p10: checked {len(files)} files, {total_fns} functions, max_span={overall_max}, violations={len(bad)}")
    for item in bad:
        print(f"  {item}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
