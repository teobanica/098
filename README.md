# Hadamard matrices and the art of getting stuck

Companion to 098.tex, Lynx 2.2 and GPT 6.3. All data are included.
Python 3.10 or later needs only the standard library. The simulations and
exhaustive prefix count use C++17 with GCC or Clang. Run from this directory.

## Read and check the results

```sh
python3 summarize.py
python3 verify.py
python3 recovery.py
python3 examples.py
python3 shortlist.py
python3 trades.py
```

For the slower independent order-8 proof by row recursion, use
`python3 verify.py --sweep`. This calculation can take several minutes.
Keep assertions enabled. It starts with a positive first row and first
column and counts coin factors on each dephased completion. In a row
sweep, rows below the current row and columns to the right of the current
column add no constraints along a true path beyond those tested here, by
the increasing-order theorem. The C++ calculation checks all partners.

## The final eight holes

In Section 11 the starting solution is the labelled Walsh matrix. The
marked cell (0,0) is one of the holes. We ask whether changing its sign
can pass every pair and triple test while destroying the last completion.

* trades.py constructs the trades of Theorem 11.5 using binary subspaces
  and alternating matrices. It checks the small maps by enumerating the
  permutations, checks every resulting matrix, and rules out duplicates.
  At order 8 the subtotals by row-space dimension are 1, 14, 42, 30.
  At order 16 they are 1, 30, 210, 450, 206. It also checks all 256
  assignments on each of the 21 crosses, including the individual repairs
  of the affected triples.
* independent/holes.c searches the masks directly. With 7 holes, none
  of 67,945,521 masks passes after the reversal. With 8 holes, 108 of
  553,270,671 masks pass. Testing every remaining assignment on each
  survivor gives 87 trades and 21 losses. The program checks the crosses
  cell by cell. These are counts of labelled masks for a fixed origin.

## Independent checks

Claude wrote four independent checks for the review of the previous
draft. The C versions here add assertions, remove an unused shift in
orders.c, precompute its triple masks, and extend holes.c to classify
the survivors. The Python checks keep the original computations. The
last line of walsh.py now also prints the energy at flip 155. To run
them with GCC or Clang, keep assertions enabled.

~~~sh
mkdir -p rerun
cc -std=c11 -O3 independent/holes.c -o rerun/holes
cc -std=c11 -O3 independent/orders.c -o rerun/orders
rerun/holes
rerun/orders
python3 independent/words.py
python3 independent/walsh.py
~~~

* orders.c checks all 12 exact success probabilities of Section 4 on the
  151200 dephased matrices of order 8 and the minimum row-sweep cost.
* words.py recomputes both order-48 examples, the fourth-word obstruction
  and the four-row counting asymptotic.
* walsh.py computes the four Walsh coin counts and locates the peak and
  first return to or below the initial energy in the stored walk.
  examples.py recomputes the walk from the matrices.

## Reproduce the logs without overwriting the originals

```sh
mkdir -p rerun
c++ -std=c++17 -O3 visits.cpp -o rerun/visits
c++ -std=c++17 -O3 descent.cpp -o rerun/descent
c++ -std=c++17 -O3 switches.cpp -o rerun/switches
rerun/visits > rerun/exact.csv
rerun/visits cross > rerun/cross.csv
rerun/visits 8 4000 > rerun/n8.csv
rerun/visits 16 4000 > rerun/n16.csv
rerun/visits 32 1000 > rerun/n32.csv
rerun/descent > rerun/descent.csv
rerun/switches > rerun/switches.csv
for file in exact.csv cross.csv n8.csv n16.csv n32.csv descent.csv switches.csv
do
    cmp "$file" "rerun/$file" || exit 1
done
```

## Contents

* visits.cpp without arguments enumerates all dephased solutions at 4 and
  8, normalizes along the first-visit tree and sums the weights of unique
  prefixes. Each row of exact.csv gives P(V >= t) as an exact fraction.
  The plot uses level 1 at order 8 with the rows, squares and triangle
  orders. The last survival probability is the hit probability.
* With argument cross, visits.cpp enumerates the two endings in Section 11.
  The first 56 cells are visited by rows, with indices 1 through 7 then 0
  in both directions. The missing cells are visited with the center first
  (cross) or with the arm cell (4,0) first (arm). File cross.csv records
  all three rules for the two orders. The last loss under triples with
  the center first has exact mass 895/2097152 at visit 57.
* With arguments N and trial count it produces the n8, n16 and n32 logs.
  Each run shares proposed site signs across visiting orders and rules.
  Rules 1 and 2 use pair and triple feasibility. Rule 0 logs the independent
  process up to its first pair violation, for diagnostic purposes. This
  truncation does not affect its probability of reaching a Hadamard.
  The filled field counts accepted entries, first_forced is one-based
  with N*N+1 for absence. A completed board is checked in both directions.
* descent.cpp uses F for single flips, S for balanced swaps and W for
  four words. Plateau 1 accepts equal energies. A first_hit of -1 means
  the proposal limit was reached unsuccessfully. Squared errors are full
  Frobenius errors, recomputed from scratch at the end of each run.
* switches.cpp performs exact steepest descent at length 12. Primary E
  minimizes e and D maximizes d. Fallback 1 tries the other score if
  needed. The start integer packs the four words, low bits first.
  Hits across the four policies on each start are paired.
* verify.py checks the Fourier examples by exact elimination, all 4096
  fourth words, the Paley and mixed examples at orders 20 and 40, all
  3 by 4 partial sign arrays against exhaustive triplet completion, and
  bit-reversed Walsh counts through order 128.
* examples.py checks the prefix-tree recurrence in Section 3, calculates
  the energies along the 168-flip walk in Figure 38, and verifies the
  small Goethals-Seidel array. It also checks the unique solution and
  the locally allowed wrong choice on the crosses of orders 8 and 16.
  It checks each affected row triple by exhaustive sign assignment.
  The example and its transpose are identical.
* shortlist.py implements the deterministic decoder of Section 5.
  Import shortlist(rows), using 0 for each hole and -1 or 1 elsewhere.
  It uses exact elimination from recovery.py. It visits rows in orders
  given by polynomials of degree at most four over a binary extension
  field. It skips duplicate orders and stops when an entire traversal
  finishes without pruning for cost. The function lottery_bill(H,h)
  calculates the exact expected cost along H for the counting proof.
  The tests include brute force for small masks, the bill 10/9, all
  768 labelled solutions at order 4 and the two crosses.
* recovery.py also includes the alternative decoder from version 5.
  Import completions(rows) with 0 for each hole and -1 or 1 elsewhere.
  It returns a set of tuple matrices. It enumerates distinct anchor
  subsets instead of ordered repeated draws. An anchor set belonging to
  a successful draw sequence is always included. Exact row constraints
  depend only on the finished rows. The program also closes any newly
  full-rank systems within each stage. The polynomial bound for fixed c
  can have a large exponent. The tests use small examples, including all
  768 labelled solutions at order 4 and comparisons against exhaustive
  sign assignment.
* summarize.py prints the manuscript statistics from the CSV files,
  including the overlap and the four rescued starts of Figures 4 and 43.

The Mersenne Twister generators and their seeds are specified in the C++
sources. All sampling, scoring, tie breaking and exact comparisons in
those sources use integer arithmetic. The experiments count starts or
proposals, not elapsed times. No external files or network are needed.
