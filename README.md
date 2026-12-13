# Property D verification

The 20-page revision of [arXiv:2612.07936](https://arxiv.org/abs/2612.07936),
*Prescribed sums at the sharp threshold in the prime affine plane*,
links to the verification programs on pages 2 and 19.

[Download the verification files (ZIP)](https://github.com/michaeliu4/property-d-verification/archive/refs/tags/arxiv-v2-boundary.zip)
or [browse the exact version cited in the paper](https://github.com/michaeliu4/property-d-verification/tree/arxiv-v2-boundary).
The archive includes all programs, expected outputs and a
[guide to the checks](anc/verify/README.md).

## Run the checks

Use Python 3.10 or later with SymPy and assertions enabled, Node.js, and
a C++17 compiler available as both `g++` and `c++`. From the extracted
folder or the root of a checkout, run

```sh
cd anc/verify
python3 verify.py
```

The driver builds the C++ programs in temporary directories and compares
19 outputs byte for byte with the recorded logs. No network connection or
external data is needed. A successful run ends with

```text
Reproduced 11 earlier outputs and 8 boundary outputs.
```

## What is checked

- **At 3p−3 terms**, the [boundary checks](anc/verify/boundary) cover the
  one-row classification at the small primes, polynomial identities, the
  selection of triples, and the searches at five and seven.
- **At 3p−2 terms**, the earlier checks include the searches at five and
  seven, the local classification of six-point configurations, and the
  algebraic identities used in the proof. Two checks independently verify
  calculations in the written ramification argument.

The manuscript explains why these cases suffice. In particular, the extension
of the local incidence checks to larger primes uses the determinant bound in
Section 9. See the [expected run log](anc/verify/verify.log) for the complete list.

The older `arxiv-v2`, `arxiv-v2-revised` and `arxiv-v2-reviewed` tags
preserve previous versions of the computations.
