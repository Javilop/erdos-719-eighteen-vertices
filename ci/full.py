"""Verify the six-point minima by visiting every labelled hypergraph."""
from itertools import product
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATES = ["a16","a17","a18"]
TERMS = 35


def read_weights():
    cases = [json.loads((ROOT / "data" / (name + ".json")).read_text())
             for name in CERTIFICATES]
    values = []

    def append(*parts):
        key = ":".join(map(str, parts))
        for case in cases:
            values.append(case["weights"].get(key, 0))

    for h, i, j, k in product(range(2), range(4), range(4), range(4)):
        append("n3", h, *sorted((i, j, k)))
    for i, j in product(range(5), repeat=2):
        append('sig', *sorted((i, j)))

    if any(type(x) is not int for x in values):
        raise ValueError("noninteger weight")
    if TERMS * max(map(abs, values)) >= (1 << 63):
        raise OverflowError("uncertified 64-bit sum")
    return values, [case["minima"]["U"] for case in cases]


def main():
    values, expected = read_weights()
    with tempfile.TemporaryDirectory() as work:
        exe = Path(work) / "six_full"
        flags = ["-O3", "-Wall", "-Wextra", "-std=c++20"]
        if sys.platform == "darwin" and "CXX" not in os.environ:
            sdk = subprocess.check_output(["xcrun", "--show-sdk-path"], text=True).strip()
            flags += ["-isysroot", sdk, "-isystem", sdk + "/usr/include/c++/v1"]
        subprocess.run([os.environ.get("CXX", "c++"), *flags,
                        str(ROOT / "ci" / "six_full.cpp"), "-o", str(exe)], check=True)
        result = subprocess.run([str(exe)], input=" ".join(map(str, values)),
                                capture_output=True, text=True, check=True)
        truncated = subprocess.run([str(exe)], input=" ".join(map(str, values[:-1])),
                                   capture_output=True, text=True)
        if truncated.returncode != 2 or truncated.stdout:
            raise RuntimeError("expected rejection of truncated table")
    rows = [tuple(map(int, row.split())) for row in result.stdout.splitlines()]
    if result.stderr or len(rows) != len(expected):
        raise RuntimeError("unexpected enumerator output")
    print("All 1,048,576 labelled six-point masks. Certificate, minimum U, witness mask.")
    for name, row, goal in zip(CERTIFICATES, rows, expected):
        value, witness = row
        if type(goal) is not int or value != goal or not 0 <= witness < (1 << 20):
            raise ValueError(f"{name}: got {row}, expected minimum {goal}")
        print(name, value, witness)
    print("All minima agree. Truncated coefficient table rejected.")


if __name__ == "__main__":
    main()
