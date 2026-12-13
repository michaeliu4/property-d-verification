#!/usr/bin/env python3
"""Reproduce all nineteen recorded symbolic and exhaustive checks."""
from pathlib import Path
from subprocess import run
import tempfile
import sys
import os
import re

here = Path(__file__).resolve().parent
checks = 0

def check(cmd, ref):
    global checks
    output = run(cmd, check=True, stdout=-1, cwd=here).stdout
    if output != (here / ref).read_bytes():
        raise ValueError(f"mismatch: {ref}")
    checks += 1
    print("OK", ref, flush=True)
    return output.decode()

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
# At 6h terms, three exact local checks and five normalized searches.
bd = here / "boundary"
for script, log in [("check_rows", "rows"), ("check_assembly_memberships", "grid"),
                    ("verify_determinants", "determinants")]:
    check([sys.executable, bd / (script + ".py")], "boundary/" + log + ".log")

for k, log, count in [(5, "small/check_boundary_p5.log", 105), (6, "P5-six.log", 0)]:
    out = check(["node", bd / "small/check_boundary_p5.js", str(k)], "boundary/" + log)
    assert f"failures: {count}," in out and f"twoRowFailures: {count}," in out

profiles = {(a, b, 18 - 3*a - 2*b) for a in range(7) for b in range(10)
            if 3*a + 2*b <= 18}
with tempfile.TemporaryDirectory() as temp:
    exe = Path(temp).resolve() / "boundary"
    for k, log, count in [(7, "small/check_boundary_p7.log", 471),
                          (8, "P7-eight.log", 0), (9, "P7-nine.log", 105)]:
        run(["c++", "-std=c++17", "-O3", "-DCHOICES=" + str(k),
             bd / "small/check_boundary_p7.cpp", "-o", exe], check=True)
        out = check([exe], "boundary/" + log)
        visits = re.findall(r"n3=(\d+) n2=(\d+) n1=(\d+).*?terminal_two_row_failures=(\d+)", out)
        assert len(visits) == len(profiles)
        assert {tuple(map(int, case[:3])) for case in visits} == profiles
        assert sum(int(case[3]) for case in visits) == count
if checks != 19:
    raise RuntimeError(f"Expected nineteen outputs, ran {checks}.")
print("Reproduced 11 earlier outputs and 8 boundary outputs.")
