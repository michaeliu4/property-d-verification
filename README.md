# Property D verification

This repository contains the verification programs and expected outputs for
*Prescribed sums at the sharp threshold in the prime affine plane*,
the revision of [arXiv:2612.07936](https://arxiv.org/abs/2612.07936).

Use the [arxiv-v2-boundary snapshot](https://github.com/michaeliu4/property-d-verification/tree/arxiv-v2-boundary)
to reproduce the calculations in the paper. The [verification guide](anc/verify/README.md)
describes the reductions, scope and expected counts for each calculation.

## Run the checks

Use Python 3.10 or later with SymPy and assertions enabled, Node.js, and
a C++17 compiler available as both `g++` and `c++`. Run the following from
the repository root.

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
