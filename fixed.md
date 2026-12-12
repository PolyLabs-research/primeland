# Hold the square component fixed

[The previous argument](harmonics.md) left a gap when one small square component stays fixed while many nonsquare components join the map. We tested this directly and developed a [new proof draft](rank.md) for sufficiently large effective systems.

**Every one of the 1,141 combinations tested had a full-length example.** Across 1,972,368 eligible product remainders we found 23 shorter lists. A full-length example is what we need for the common repeat. A shorter list shows why the choice of product can still matter.

## What we held fixed

Choose p from 5, 7, 11 and 13. Require the product remainder N to be a square modulo p. Multiply p by a product Q of other distinct primes, requiring N to be a nonsquare at each one. For each combination we checked every invertible N modulo pQ with those properties.

The main panel takes up to four other primes from 5 through 43, with Q ≤ 20,000. The extension adds single primes from 47 through 503. This [study plan](fixed-plan.md) overlaps the earlier census, so the counts below include some known examples.

| Nonsquare primes | Combinations | Eligible remainders | Early repeats |
|---|---:|---:|---:|
| None | 4 | 16 | 2 |
| One through 43 | 44 | 2,038 | 17 |
| Two | 220 | 114,592 | 4 |
| Three | 510 | 1,585,252 | 0 |
| Four | 35 | 97,062 | 0 |
| One from 47 to 503 | 328 | 173,408 | 0 |

[Cases and first full-length examples](fixed_cases.csv) · [All 23 early repeats](fixed_early.csv)

## Follow the same product when a prime joins

For each child remainder, reduce it modulo each parent obtained by dropping one nonsquare prime. This gives 2,482 additions of a prime and 5,548,634 comparisons of lists. A list can have several parents, so these comparisons are dependent.

| Parent | Child | Comparisons |
|---|---|---:|
| Full | Full | 5,524,090 |
| Full | Early | 20 |
| Early | Full | 24,519 |
| Early | Early | 5 |

The extension alone accounts for 21,676 of the early-to-full transitions. Each parent has (q−1)/2 eligible extensions at the new prime q, so large primes give more comparisons. The event counts do not estimate the effect of adding a uniformly chosen prime. [All transitions](fixed_steps.csv)

## How to see a repeat on a circle

For these lists there are two positive weights. Place the surviving positions at equal intervals on a circle and mark the smaller weights. Imagine an arrow from the centre to each marker. The length of the average arrow is the size of the first harmonic, a wave that makes one turn around the circle.

If the list contains two identical blocks, markers come in opposite pairs. If it contains k identical blocks, each set of k copies forms a regular polygon. Either way, the arrows cancel. A nonzero average therefore proves that the list uses its full length. A zero average by itself does not establish a shorter repeat.

![The marker wave for product 278 vanishes at 385 but remains nonzero at 55 and 5,005](rank.png)

Here p stays at 11, and Q goes from 5 to 35 to 455. At modulus 5,005 the wave size is about 0.00029. Rounding to three decimal places would hide it. The [plot script](plot_rank.py) checks for exact cancellation by reducing the marker polynomial, with coefficient one at each marked index, modulo the cyclotomic polynomial of the list length. For the three lengths L here this polynomial is X^(L/3) − X^(L/6) + 1. The [actual periods](symmetry.md) are checked separately by integer comparisons.

## What changed in the proof

The [new argument](rank.md) first measures the difference between the marker distribution and the distribution of all surviving positions on the original grid. It then estimates how much the wave can change as we close the gaps and place survivors at equal distances. The two distributions share every nonsquare component. Subtracting them makes the error small enough on average to guarantee a nonzero wave at some product remainder, even when the square part stays fixed.

The first draft gave a sufficient threshold of 10^160. The [revised argument](tightening.md) lowers it to 10^10 for the effective modulus. The effective modulus keeps square prime powers and replaces each nonsquare power by its prime. Here it is simply pQ. The threshold is a conservative analytic bound. All combinations in the table are far below it and were checked directly. The subsequent [finite verification](closure/README.md) covers the interval below this bound.

## Checks

[The driver](fixed.py) compiles [a direct square-count scan](fixed.cpp) and compares it with [the ordered-pair construction](symmetry_audit.cpp) using an independent period test. It checks the expected number of remainders, rebuilds each early example and verifies a full-length witness for every combination. The [rank diagnostics](rank_check.py) check the analytic identities numerically on smaller effective systems, including prime powers. Their [results](rank_check.json) cover 2,536 lists in 118 prescribed choices through effective modulus 151, plus the fixed-panel exceptions, which overlap the smaller examples.
