#!/usr/bin/env python3
"""Reproduce all eleven recorded symbolic and exhaustive checks."""
from pathlib import Path
from subprocess import run
import tempfile
import sys
import os

here = Path(__file__).resolve().parent
checks = 0

def check(cmd, ref):
    global checks
    output = run(cmd, check=True, stdout=-1, cwd=here).stdout
    if output != (here / ref).read_bytes():
        raise ValueError(f"mismatch: {ref}")
    checks += 1
    print("OK", ref, flush=True)

def py(stem):
    check([sys.executable, str(here / (stem + ".py"))], stem + ".log")

if sys.version_info < (3, 10):
    raise SystemExit("Use Python 3.10 or later (integer bit_count is required).")
if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
    raise SystemExit("Use normal Python with assertions enabled.")

# The seven original checks and their unchanged expected outputs.
for stem in ["lead/certificates", "exch/certify", "mix/audit"]:
    py(stem)
with tempfile.TemporaryDirectory() as temporary:
    for name, flags in [("line", ["-DPRIME=7"]),
                        ("p7_explicit", ["-DNDEBUG"])]:
        source = here / "prior/secondcheck" / (name + ".cpp")
        binary = Path(temporary) / name
        run(["g++", "-O3", "-std=c++17", *flags, str(source),
             "-o", str(binary)], check=True)
        expected = "line7" if name == "line" else name
        check([str(binary)], "prior/secondcheck/" + expected + ".log")
for stem in ["prior/opening/boundaries/check", "prior/second/identities"]:
    py(stem)

# Two complete p=5 implementations, additional to the seven checks above.
check(["node", str(here / "p5/check_short_p5.js")], "p5/check_short_p5.log")
with tempfile.TemporaryDirectory() as temporary:
    binary = Path(temporary) / "p5"
    run(["g++", "-O3", "-std=c++17",
         str(here / "p5/check_short_p5_independent.cpp"),
         "-o", str(binary)], check=True)
    check([str(binary)], "p5/check_short_p5_independent.log")

py("lead/ramification")
py("lead/invariants")
if checks != 11:
    raise RuntimeError(f"Expected eleven checks, ran {checks}.")
print("All 11 recorded outputs reproduced.", flush=True)
