# When does a pattern repeat early?

A list repeats early when a shorter block appears two or more times in one cycle of [positive midpoint weights](proof.md). We count constant lists separately. The [previous study](overlap.md) found two early repeats at 1,155 and none at 15,015. We asked whether adding primes always removes these symmetries.

**Adding a prime can create a repeat as well as destroy it.** Yet early repeats were rare in the larger systems we tested. We found none in 2,443,482 nonconstant lists over the four- and five-prime panels without 3. The [mathematical argument](harmonics.md) gives a reason to expect rarity under specific growth conditions. It leaves the possibility of exceptional lists elsewhere.

## One product, three maps

Keep the product at 278. With 5 and 11 the list uses all 12 positions. Include 7 and the list consists of two identical blocks of 18. Include 13 as well and all 216 positions are needed.

![Three weight lists for product 278. The halves match only in the middle panel at modulus 385.](symmetry.png)

The local weights give a clue. At 11 the product is a square and the weights vary. At 5, 7 and 13 it is a nonsquare, so each of these components gives a constant weight on its surviving positions. Those components change **which positions survive and their order in the combined list**. The lower weight accounts for exactly one third of the list in all three maps. Its frequency alone cannot tell us when the halves will match.

## Full census

We fixed the [ranges and checks](symmetry-plan.md) before the sweep. A squarefree modulus uses each prime at most once. The main panel covers every squarefree product of one to four primes from 5 through 43 up to 50,000. The five-prime panel uses the same primes up to product 160,000. For each modulus we tested every invertible product remainder.

| Number of primes | Moduli | Moduli with early repeats | Nonconstant lists | Early repeats |
|---:|---:|---:|---:|---:|
| 1 | 12 | 3 | 132 | 7 |
| 2 | 66 | 14 | 23,247 | 31 |
| 3 | 217 | 2 | 1,730,344 | 4 |
| 4 | 104 | 0 | 1,896,270 | 0 |
| 5 | 8 | 0 | 547,212 | 0 |

All four exceptions in the three-prime panel have exactly one prime at which the product is a square.

| Modulus | Product remainder | Square at | List length | Shortest period |
|---:|---:|---:|---:|---:|
| 385 | 38 | 11 | 36 | 12 |
| 385 | 278 | 11 | 36 | 18 |
| 455 | 76 | 5 | 54 | 27 |
| 455 | 257 | 13 | 42 | 21 |

### Why put 3 in a separate control?

At 3 both local choices have constant weights among survivors. In particular the nonsquare choice keeps just the multiples of 3. Reading x = 3j on the remaining modulus and dividing the product by 9 reproduces a previous list, with every weight doubled. It can increase the number of prime factors without changing the repeat. The four-prime example 1,155 already shows why simply counting primes can mislead.

We multiplied each main modulus up to 15,000 by 3. The 259 controls contained 46 early repeats, including the two known at 1,155. The four exceptions among controls with three primes besides 3 are exactly the inherited cases from 385 and 455. No control with four primes besides 3 had a shortened nonconstant list.

The panels overlap arithmetically and have different size limits. The counts describe the ranges scanned. They do not establish a universal threshold or isolate the effect of prime count from modulus size.

[Summary](symmetry_summary.csv) · [All exceptions](symmetry_exceptions.csv) · [Counts by modulus and nonsquare prime product](symmetry_profiles.csv)

## A quick test from weight counts

For squarefree moduli every surviving weight is a power of two. Put the number of positions of weight 2^j at coefficient j of a polynomial. The Chinese remainder theorem multiplies these polynomials, because weights multiply.

* At a square prime component p the polynomial is 2 + ((p−3)/2)z. There are two weight-one entries and the rest have weight two.
* At a nonsquare component q it is ((q−1)/2)z.

If there are k copies of one block then k divides every coefficient. The greatest common divisor of the coefficients of a product is the product of the separate greatest common divisors. To see why, remove each local common divisor first. For any prime, the remaining polynomials are nonzero modulo that prime, so their product is also nonzero.

Thus k divides the product of the nonsquare counts (q−1)/2, times two for each square prime component congruent to 3 modulo 4. In the [profile table](symmetry_profiles.csv) this divisor is count_gcd. If it equals one the list is forced to use every position. This explains just 4,992 of the 1,896,270 four-prime results and none of the five-prime results. The ordering is doing most of the work.

## Beyond the finite scan

Let S be the product of prime powers at which the product remainder is a square. Let Q be the product of the other distinct primes. Repeated powers on the nonsquare side duplicate the raw list, so we study the effective modulus H = SQ.

The [proof](harmonics.md) measures selected points on a circle at frequencies 1, 2, 4, 8 and 16. Repeated blocks force cancellation at certain frequencies. The positions of the roots prevent all five cancellations once S is sufficiently large at fixed Q.

* **With Q fixed**, the fraction of early repeats tends to zero as S grows. Eventually the only possible numbers of identical blocks are 1, 2, 4, 8 and 16. An odd list length then guarantees the full period.
* **With Q allowed to grow**, for any fixed δ > 0 and sufficiently large H, at least one full-length example exists whenever S ≥ H^δ. This concerns existence within a prescribed square and nonsquare choice.

These results were derived after designing the scan. Their proofs do not rely on the outcome of the scan. The example with 278 keeps S = 11 fixed and varies Q, precisely the direction that needs more work. A next test is to hold one varying square component fixed and study which intersections of the other survivor sets can make the marked positions repeat.

## Verification

The [first implementation](symmetry.cpp) counts square roots, reconstructs the list by reflection and tests the possible prime divisors of the repetition count. It checks the coefficient formula on every list. The [second implementation](symmetry_audit.cpp) counts ordered pairs locally and intersects their positions using bit masks. It scans the whole list and measures the shortest period with a prefix function. The [driver](symmetry.py) checks the expected coverage, the two counts of constant and variable lists at every modulus, and every exception including the exact period. It also rebuilds the exceptions directly from modular inverses.

The two methods agreed on all 666 moduli, with 5,807,961 nonconstant lists, 623,563 constant lists and 88 early repeats among the nonconstant ones. The [separate numerical check](symmetry_harmonics.py) tested the marker factorisation, cancellation bound and angle-doubling identity on [28,972 nonconstant effective lists](symmetry_harmonics.json) through modulus 501, including higher powers and 264 early repeats. Those floating-point checks are diagnostics. The census uses integers and the mathematical argument is independent of numerical tolerances.
