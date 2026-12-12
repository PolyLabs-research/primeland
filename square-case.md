# The full period for square product remainders

This extends the [basic bound](proof.md). It is a proof with a finite computation. The original study plan covered the conjecture and the numerical experiments. This argument came afterwards.

**Theorem.** For every odd M ≥ 3 other than 3 and 9 there is an invertible square N modulo M for which the list of positive weights has shortest period equal to its entire length. In the notation of the basic bound this length is L = ∏ A over **all** exact prime powers, including 3 or 9 when present. Consequently L divides R(M).

This is an existence claim. Some square remainders give shorter periods. At M = 11, for example, N = 1 gives period six and N = 5 gives period three.

## 1. Why only a half-turn matters

Write M as the product of r coprime prime powers P. For square N the local weight is odd exactly at the two roots of N modulo P. The count at a root is a power of the odd prime, and other solutions pair off. Thus exactly 2^r entries of the full list have odd weight.

If the list repeats more than once, the number of copies divides 2^r and is even. The second half would then equal the first. In particular every odd entry would have an odd partner L/2 places away **in the list of survivors**. For odd L this already rules out a shorter period.

## 2. Two measurements on a circle

Place x at x/M on a circle of circumference one. We measure distances in the original positions before discarding zeros. For each P let S be the local surviving residues for N = 1. We may dilate S independently by any unit a modulo P and add the resulting fractions a·s/P on the circle, one from each component.

Indeed, multiplying this sum by M gives x ≡ (M/P)·a·s modulo P. Choose N ≡ ((M/P)·a)² modulo P for every P by the Chinese remainder theorem. All tuples give distinct points and all weights multiply, because the scale factor is invertible. The two local roots come from s = ±1.

Write 2a ≡ h modulo P with 1 ≤ h ≤ (P−1)/2, reversing sign if necessary. The mean of the two unit vectors at the local roots has magnitude cos(πh/P). Adding angles multiplies unit vectors, so the magnitude of the mean vector over **all odd entries** is

    C = ∏ cos(πh/P).

For one chosen component define g as the length of its shortest closed arc containing strictly more than half its local survivors. If there are A local points, use the smallest forward distance from a point to the point floor(A/2) places ahead, wrapping round. Thus g ≤ 1/2.

Every arc shorter than g contains at most half the global survivors. To see this, fix the choices at all other components. What remains is a translated copy of the chosen local set. Sum the bound over these disjoint copies.

If a half-turn in survivor order paired two odd entries, **each** closed arc between the partners would contain L/2+1 survivors, counting both endpoints. Both arcs must therefore have length at least g. The mean of the two unit vectors has magnitude at most cos(πg). Averaging the pairs gives the necessary inequality C ≤ cos(πg).

Consequently a single component with

    cos(πg) / cos(πh/P) < ∏ cos(π/Q)     over all other components Q

rules out a repetition. Choose h = 1 on those other components. This argument allows large gaps between the raw positions and never identifies a half-turn in the list with a geometric half-turn.

## 3. A uniform target

The product on the right is greater than 3/10. Replacing prime powers by their primes and inserting missing odd primes only decreases it. For primes through 53 use the lower polynomial 1−t²/2+t⁴/24−t⁶/720 with t = 22/(7p). For the remaining primes use cos(π/p) ≥ 1−5/p². The sum of 1/n² over odd n ≥ 55 is at most 1/106 by integration on successive intervals of length two starting at 53. Thus the finite product of the polynomial bounds times (1−5/106) suffices. The [checker](square_check.py) verifies the strict inequality with fractions.

In particular it suffices to have h ≤ P/6 and g ≥ 1/2−0.08. Indeed cos(πg) ≤ sin(0.08π) < 0.08 × 22/7, and cos(πh/P) ≥ √3/2.

## 4. Large primes

Let P = p ≥ 10,000 be prime. There are A = (p+1)/2 local survivors. Choose a uniformly random nonzero dilation. For the dilated points u on the circle, define

    f(t) = average over u of (1/2 − {t−u}),

where braces denote fractional part. The function has mean zero, slope −1 between points and jumps upwards by 1/A. Let D be its range, including one-sided limits. The proportion of points in any closed arc of length b < 1 is at most b+D by subtracting the appropriate one-sided values. Thus g ≥ 1/2−D.

We need two elementary estimates.

* The integral of f² over one turn is at least D³/12. On the way from its maximum to its minimum it must descend through every intermediate height. Jumps only go upwards and every downward segment has slope −1. The integral is therefore at least the integral of y² over the interval of heights, minimised when that interval is centred at zero.
* Its expected integral is (p−A)/(12Ap). For one point the integral of the squared sawtooth is 1/12. For two distinct points their difference after random dilation is uniform over j/p for 1 ≤ j < p. Splitting the integral at a displacement z gives the product integral 1/12−z(1−z)/2. Averaging this at j/p gives −1/(12p). Combining A diagonal terms and A(A−1) other terms proves the formula.

Hence the expected value of D³ is less than 1/p. The fraction of dilations giving h ≤ p/6 is 2 floor(p/6)/(p−1), greater than 1/4. At least one of them has D³ < 4/p ≤ 0.0004 < 0.08³. This gives the required local choice.

## 5. Large higher powers

Let P = p^e ≥ 10,000 with e ≥ 2. Take h = 1. The local support for N = 1 is a disjoint union of

    J = (p−3)/2 + (p−1) floor((e−1)/2) + 2

uniformly spaced grids, counting singletons. The ordinary residues give (p−3)/2 grids. For each valuation 2t strictly between zero and e, write x = ±1 + p^(2t) y. The leading digit of (x²−1)/p^(2t) is ±2y modulo p. For each sign, (p−1)/2 choices of the nonzero digit give a square and all higher digits are free. Finally include the two roots. Unit dilation preserves each grid's spacing.

An arc of length b contains at most bA+J points, so g ≥ 1/2−J/A. Here J/A < 0.08, as follows.

* At p = 3, e ≥ 9, use J ≤ e+1 and A ≥ 2·3^(e−3).
* At p ≥ 5, e = 2, we have p ≥ 101 and J/A ≤ (p+1)/(p(p−3)).
* At p ≥ 5, e ≥ 3, use J ≤ ep and A ≥ p^e/5. The bound 5e/p^(e−1) is below 0.08 at the smallest possible p for e = 3, 4, 5 and 6, respectively 23, 11, 7 and 5. For e ≥ 6 it decreases at fixed p.

## 6. Finite remainder

Run `python3 -B square_check.py` with assertions enabled. The [arc table](square_arcs.csv) gives the integer h and the numerator of g with denominator P for all 1,267 odd prime powers below 10,000. The checker constructs the sets from squares, sorts their dilations and checks every candidate arc with integer differences. For angles πx with 0 ≤ x ≤ 1/2 it uses the degree-six lower polynomial above at 22x/7 and the degree-eight upper polynomial at 3.14x. These follow from the alternating cosine series and monotonicity. Every comparison uses rational arithmetic.

All but the following components meet the uniform target by themselves.

    3, 5, 7, 9, 11, 13, 17, 19, 25, 81

For these ten we test the actual product of lower bounds over the other components. Only one power of each prime can occur. The [check](square_check.json) covers all 373 combinations of at least two components. Six cases remain. Direct enumeration of ordered pairs verifies unequal halves for each of these square choices.

| M | N | L |
|---:|---:|---:|
| 15 | 1 | 6 |
| 45 | 4 | 6 |
| 75 | 1 | 14 |
| 195 | 1 | 42 |
| 255 | 1 | 54 |
| 3,315 | 1 | 378 |

Single prime powers were proved in the [basic argument](proof.md). At 3 and 9 the surviving weights are constant. This completes the square case.

## What remains

For at least one varying component, write Bᵢ = (pᵢ−1)/2 for each component other than 3 and 9. We now have

    L divides R(M), and R(M) divides L × ∏ Bᵢ / gcd(B₁,…,Bₛ).

For example, at 105 we have proved the general contribution 24 from squares. The remaining multiplier is 6. Its necessity at 105 is certified by the actual periods 18 and 16, but the square argument alone cannot force it. In a mixed choice the nonsquare components contribute Bᵢ equally weighted survivors. Repetitions can now have odd order, and the two-root argument no longer applies.

The [mixed-case proof](mixed-case.md) handles repetitions of any order and completes the formula for every modulus supported on 3, 5, 7 and 11.
