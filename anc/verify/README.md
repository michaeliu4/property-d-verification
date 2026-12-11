# Verification programs

This directory accompanies the paper's proofs of sharp restricted-sum coverage
in the prime affine plane. It contains executable checks and their expected
outputs. The mathematical reductions, affine normalizations, pruning rules,
and characteristic bound are proved in the article.

## Requirements and complete replay

Use Python 3.10 or later with SymPy, Node.js, and a C++17 compiler available
as `g++`. Python 3.10 is required for integer `bit_count`.
Run Python with assertions enabled: do not use `-O` or `PYTHONOPTIMIZE`.
From this directory run:

```sh
python3 verify.py
```

The driver locates inputs relative to its own file, compiles C++ programs in a
temporary directory, and compares all eleven outputs byte for byte with the
recorded logs: the original seven checks, both complete five-element-field
checks, and two optional ramification cross-checks. No network access or other data files are needed. The expected
summary is `verify.log`. These checks were replayed with Python 3.14,
SymPy 1.14.0, and Apple clang 16.0.0.

The original seven checks are:

| Source | Exact scope |
|---|---|
| `lead/certificates.py` | Integer moment vectors for eight specified sextets, the resulting quartic symbols, and four subset-sum inclusions with their doubled centres. These are integer identities. |
| `exch/certify.py` | Bounded local incidence and compatibility classification for the three exceptional seeds at primes 11, 13, 17, 19, 23, 29, 31, 37. Extension to all larger primes uses the determinant bound proved in the article. |
| `mix/audit.py` | A separate implementation of the same bounded local classification and its common-vertex, split-prism and triangle tests. |
| `prior/secondcheck/line.cpp` | Every admissible 19-occurrence sequence over the seven-element field, normalized by a heaviest line. Compiled with `-DPRIME=7`; no support cap, row restriction, `FAST`, or `ROW` option is used. |
| `prior/secondcheck/p7_explicit.cpp` | Every admissible 19-occurrence sequence over the seven-element field, normalized by multiplicities and an affine frame. All forty multiplicity profiles are run, without command-line restrictions. |
| `prior/opening/boundaries/check.py` | Exact polynomial moment identities, the prism Bezout determinant, and the distinct-edge determinant over the rational function field. |
| `prior/second/identities.py` | Exact catalecticant, collinear-prism, opposite-completion, middle-form, pairing and integer-moment identities. Also includes explicitly bounded illustrative local checks at specified small primes; these illustrations do not prove an all-prime claim. |

The two complete seven-element-field searches both verify lengths 6, 7, 8, 9;
complementation gives lengths 10 through 13. Each performs exact subset-sum
updates and discards an unfinished branch for coverage only when every completion
is covered by the proved padding rule. The first search uses row masks and the
second uses packed 49-bit masks. Appendix A proves the frame normalization for the profile search. The row normalization is given below. Deletion and padding extend the result
to every admissible size at least nineteen.

For the independent row search, send a heaviest line of mass M to y=0.
If w is the multiplicity of a point, the eight lines through it give
19+7w <= 8M. Thus 4 <= M <= 10, and each row entry is bounded by
min(3, floor((8M-19)/7)). The code enumerates mass-M bottom rows up
to affine permutations of that line. An affine transformation fixing
the line pointwise sends a heaviest off-line point to (0,1). The remaining
off-line labels are listed by decreasing multiplicity and then by index.
No orbit is lost by these choices. At every insertion the eight incident
line masses are updated. Prefix pruning uses the padding implication in
Appendix A. Unused indices and remaining multiplicity capacity bound
which prefixes can still reach nineteen occurrences.

The profile search reports 198427503 attempted prefix extensions and 876494
attempted mass-nineteen extensions. These numbers are recursion counters, not
numbers of sequences or affine orbits. Some branches terminate earlier after
certifying every completion.

## The five-element-field base case

The two sources under `p5/` exhaust the same affine-normalized 13-occurrence
sequences with point multiplicity at most two and line mass at most seven.
Their arithmetic and line enumeration implementations differ. Both run under
the master command above and are additional to the original seven checks. To
run them separately:

```sh
node p5/check_short_p5.js
c++ -O3 -std=c++17 -Wall -Wextra -pedantic p5/check_short_p5_independent.cpp -o /tmp/property-d-p5
/tmp/property-d-p5
```

The expected outputs are `p5/check_short_p5.log` and
`p5/check_short_p5_independent.log`. Both report 2537450 normalized inputs,
2498249 admissible inputs, and zero failures. Only the C++ program also prints
the per-multiplicity table. The JavaScript version checks
lengths 4, 5, 6, and uses complementation for 7, 8, 9. The C++ version checks all
six lengths directly. The paper proves that the affine frames exhaust the
possibilities, including the separate case of three collinear doubled points.
Deletion and padding extend the result to every admissible size at least thirteen.
The JavaScript replay used Node 25.2.1.

The three-element-field case has an elementary proof in the article and needs
no program. The scripts here do not replace the analytic arguments in the
article or assert exhaustive whole-sequence checks at primes larger than seven.

## Optional ramification cross-check

The revised manuscript proves Lemma 7.3 by a short quartic-invariant argument;
it does not use this computation. The tenth check, `lead/ramification.py`, is
retained as an independent check of the same ramification conclusion. It
verifies the exact discriminant and homogeneous partial-resultant identities
for the sextic Wronskian. It certifies the resultant by integer
Bareiss determinants on a 41-by-41 grid, with proved degree bounds of 40 in
each parameter; interpolation therefore establishes a polynomial identity,
not a finite-field sample. It also checks the projective point at infinity.
For every prime at least eleven, nonvanishing under the stated prism
hypotheses follows from the displayed integer factors. Its expected output
is `lead/ramification.log`. It runs under the master command and can also
be run separately with `python3 lead/ramification.py`.

## Optional invariant-identity replay

The eleventh check, `lead/invariants.py`, verifies the seven displayed or
immediately used identities in Lemma 7.3 by exact polynomial expansion:
the arc factorization, the formulas for I and J, the elimination identity,
the consequence of kappa*lambda=s*nu without division, and I=J=0 for a
general quartic with a triple root. It samples no primes or parameter values.
The written proof gives the projective contradiction and ramification argument;
this short script is an optional replay of its algebra. Its expected output is
`lead/invariants.log`, and it runs under the complete driver or separately with
`python3 lead/invariants.py`.

## Names retained in earlier executable checks

The seven earlier expected-output files are retained unchanged. A few source
comments and output lines use names from their original mathematical notes;
these are not missing input files and are never read by the programs:

- `proof.md` in the opening comment of `exch/certify.py` means the bounded
  compatibility classification now proved in Section 6.1, “The finite local calculation.” Its comment's Python 3.9 statement
  concerns that file alone; the complete suite requires Python 3.10 or later.
- `exchange.md` in `prior/opening/boundaries/check.log` identifies auxiliary
  order-choice checks related to Section 7, “The prism case.” The 1000 triples
  check the elementary three-order assertion proved in Lemma 7.2. The
  additional reduced order-choice cases are retained supporting arithmetic,
  not an external mathematical dependency.
- The parallel-row inequalities in that same log are finite supporting checks
  for the analytic reduction in Section 4, “Reduction to blocks of six.” The
  full proof in the article does not infer all sizes from those finite tests.

- Numbered identity labels such as `(4)` and `(5)` in the earlier symbolic logs refer to the identities in those scripts. Their labels are independent of the manuscript equation numbering.
