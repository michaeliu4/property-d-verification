# Prescribed sums at the sharp threshold in the prime affine plane

Run `python3 verify.py` in this directory. Use Python 3.10 or later with assertions enabled, SymPy, Node.js, and a C++17 compiler on the path as both `g++` and `c++`. The checks were tested with Python 3.12.7, SymPy 1.14.0, Node 25.2.1 and Apple clang 16.0.0. They need no network connection. Compiled programs live in temporary directories.

The driver compares nineteen outputs byte for byte with their recorded logs. The expected terminal output is in `verify.log`. The first eleven checks accompany the earlier full-coverage argument. Eight further outputs concern the boundary theorem. No whole-plane search over sequences for any prime larger than seven is used. The uniform argument for the local incidence calculation relies on the determinant bound in the paper.

## Boundary at 6h terms

All paths in this table are relative to `boundary/`. For a prime p = 2h + 1, each point has mass at most h and each line mass at most 3h.

| Program | Scope | Expected log |
|---|---|---|
| check_rows.py | Direct p-term sums on all 1, 45 and 1918 row vectors for p = 3, 5, 7. Verify each missing set against all translated and scaled patterns in the table. | rows.log |
| verify_determinants.py | Exact rational-polynomial identities for the arc and one-triple prism minors, plus two auxiliary minors. The second needed factorization follows by setting u = 1. | determinants.log |
| check_assembly_memberships.py | Three translated triple grids and the exceptional selection with one triple in the all-deficient case. | grid.log |
| small/check_boundary_p5.js | The same 1,236,027 admissible normalized inputs at each of k = 5, 6. The length is an explicit argument. | small/check_boundary_p5.log, P5-six.log |
| small/check_boundary_p7.cpp | All multiplicity profiles at each of k = 7, 8, 9. Compile once per value with -DCHOICES=k. | small/check_boundary_p7.log, P7-eight.log, P7-nine.log |

For each k, every nonfull terminal visit must have its support on two parallel lines. The programs require full coverage at the even lengths. At p = 5 the nonfull visit counts are 105 and 0, and at p = 7 they are 471, 0 and 105. These count visits, not affine classes. The proof in the small-prime appendix explains the affine frames. Within a prefix, the sets of attainable sums are updated in descending order of the selection count, once per occurrence. Line excess and a full layer persist under extension. The verifier also compares the profile keys at p = 7 to the integer solutions of 3n3 + 2n2 + n1 = 18. The p = 3 argument in the paper is direct.

## Pair spaces and full coverage at 6h + 1 terms

The first eleven checks and their recorded outputs are also in the [earlier public archive](https://github.com/michaeliu4/property-d-verification/tree/arxiv-v2-reviewed). This package includes all the inputs for the new boundary result as well.

The original seven checks are listed below.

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
second uses packed 49-bit masks. The small-prime appendix proves the frame normalization for the profile search. The row normalization is given below. Deletion and padding extend the result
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
the small-prime appendix. Unused indices and remaining multiplicity capacity bound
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

The manuscript proves the ramification lemma by a short quartic-invariant argument. The tenth check, `lead/ramification.py`, is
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
immediately used identities in the ramification lemma by exact polynomial expansion. These include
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
  compatibility classification now proved in the subsection “The finite local calculation.” Its comment's Python 3.9 statement
  concerns that file alone; the complete suite requires Python 3.10 or later.
- `exchange.md` in `prior/opening/boundaries/check.log` identifies auxiliary
  order-choice checks related to the prism products. The 1000 triples
  check the elementary three-order assertion proved in the outer-length appendix. The
  additional reduced order-choice cases are retained supporting arithmetic,
  not an external mathematical dependency.
- The parallel-row inequalities in that same log are finite supporting checks
  for the analytic reduction in “Reduction to six-point blocks.” The
  full proof in the article does not infer all sizes from those finite tests.

- Numbered identity labels such as `(4)` and `(5)` in the earlier symbolic logs refer to the identities in those scripts. Their labels are independent of the manuscript equation numbering.
