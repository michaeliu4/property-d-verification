# Property D verification

Verification programs and recorded outputs accompanying *Sharp restricted sums
in the prime affine plane and rank-two Property D*,
[arXiv:2612.07936](https://arxiv.org/abs/2612.07936).

The `arxiv-v2-reviewed` tag fixes the verification files accompanying the revised
paper. The earlier `arxiv-v2` and `arxiv-v2-revised` tags remain available.

The suite runs eleven symbolic and exhaustive checks and compares their outputs
byte for byte with the included logs. The two optional ramification checks
replay the invariant identities in the written proof and a separate resultant
calculation. No external dataset or network access is needed. The mathematical reductions and the scope of the computations
are described in the manuscript and the [verification guide](anc/verify/README.md).

## Requirements

- Python 3.10 or later with SymPy
- Node.js
- A C++17 compiler available as `g++`

Run Python with assertions enabled; do not use `-O` or `PYTHONOPTIMIZE`.

## Run all checks

From the repository root:

```sh
cd anc/verify && python3 verify.py
```

A successful run ends with `All 11 recorded outputs reproduced.` The driver
builds C++ executables in a temporary directory. The expected summary is
[`anc/verify/verify.log`](anc/verify/verify.log).
