# Measuring a whole window distribution without listing it

## Setting

Take distinct odd primes p < q and a number N coprime to both. Write a(x) = 1 if x² − N is a square modulo p, including zero, and 0 otherwise. Define b in the same way at q. Their periods are p and q. Let A and B be the totals of their ones. Set H = pq. At each start x we count the simultaneous ones in the next p positions, including x.

    X(x) = Σ a(x+i) b(x+i)     for 0 ≤ i < p.

The histogram tells us exactly how many starts give each possible X. Sometimes we need just the mean and spread. We can get these exactly by doing arithmetic on the two individual cycles, even though the histogram may be expensive.

## Counting pairs at each distance

Write Cₐ(d) = Σ a(j)a(j+d) over one full cycle of length p, with wraparound. This counts the ordered pairs of ones separated by d steps. Define Cᵦ in the same way at q. Let S₁ and S₂ be the sums of X and X² over all H starts.

    S₁ = p A B
    S₂ = p A B + 2 Σ (p−d) Cₐ(d) Cᵦ(d)     for 1 ≤ d < p.

To see the first identity, each marked position belongs to exactly p windows. For the second, expand the square of the sum. Equal offsets contribute S₁ because the masks are binary. Two different offsets at distance d have p−d possible placements in either order. As x runs through all starts, each remainder at p occurs with each remainder at q exactly once by the Chinese remainder theorem. This gives the product of the two local pair counts. The mean is S₁/H and the population variance is S₂/H − (S₁/H)².

This uses the same idea as the previous [64-position moment calculation](../windows/README.md). Here the window can be millions of positions wide. A direct loop over every distance and local position would be quadratic for comparable primes.

## Computing all distances together

Both masks have reflection symmetry, a(−x) = a(x) and b(−x) = b(x). So Cₐ(d) is also the sum of a(j)a(d−j), the coefficient of degree d when the mask polynomial is squared with exponents taken modulo p. This is a cyclic convolution.

The [integer implementation](moments.cpp) obtains its masks independently of the histogram engine. For each nonzero u at a prime r it marks (u + N/u)/2 using modular inverses. This is exact because x² − N = y² means (x+y)(x−y) = N, and either factor can play the role of u.

For a cycle of length r, pad to the next power of two L ≥ 2r, transform once, square each entry, invert and add the coefficient at i+r to that at i. This last step wraps the polynomial back round the cycle. The transform evaluates the polynomial at powers of a root of unity using arithmetic modulo 469,762,049. The code checks the modulus is prime by trial division. It checks the chosen root raised to L/2 equals −1, so the order is exactly L because L is a power of two.

* The modulus minus one equals 7 × 2²⁶. With L ≤ 2²⁶ this supports r ≤ 2²⁵. Every folded coefficient is at most r, so no information is lost by the modular calculation.
* The pair counts are combined using signed 128-bit sums. Even H times p² is below 2¹⁰⁰ in this range. The variance is computed as a rational number in Python before rounding for display.
* Work is O(p log p + q log q) and space O(p + q). The transform length, available memory and integer bounds limit this implementation. Knowing S₁ and S₂ alone does not determine the tails or the complete histogram.

The code checks each local sum of correlations equals the square of the number of ones. On small grids it checks each lag directly. Wherever we have a full histogram it independently checks S₁, S₂ and the symmetry condition below.

## A separate check from reflection

A window starting at x has the same count as the window starting at 1−p−x modulo H. The second window is the first read backwards and reflected. As H is odd, exactly one start maps to itself. It is (1−p)/2 modulo H. Every other start has a distinct partner. Exactly one frequency must therefore be odd, at the count in the window centred on zero. We calculate that count directly from the independent masks.

## How much can we predict from the longer cycle alone?

A useful comparison keeps the exact A and B and shuffles the locations of ones, independently within each mask. For fixed a, the selected A offsets sample A distinct positions of b without replacement. The [two-mask model](../ratio/mathematics.md#why-a-fourth-root-appears) has variance

    V_both = A (B/q) (1−B/q) (q−A)/(q−1).

Now keep b exactly as observed and shuffle only a. Each window still contains A selected offsets. Two distinct offsets are both selected with probability A(A−1)/(p(p−1)). Let Y(y) be the total ones in b over the p positions starting at y, and T = Σ Y(y)² for 0 ≤ y < q. There are T − pB ordered pairs of distinct live offsets summed over all y. Applying that selection probability gives the expected variance over shuffles of the short mask,

    V_short = AB/q + A(A−1)(T−pB)/(p(p−1)q) − (AB/q)².

T itself takes one sliding pass over b. We also verify it against pB + 2 Σ (p−d) Cᵦ(d). These two shuffle formulae are predictions for the arithmetic masks. The first two moments above use the actual masks.

The difference has a useful exact form. Define Dₐ(d) = Cₐ(d) − A(A−1)/(p−1) for d from 1 to p−1 and define Dᵦ(d) at q in the same way. Then

    Var X − V_short = 2/(pq) Σ (p−d) Dₐ(d) Dᵦ(d)     for 1 ≤ d < p.

Indeed, the sum of Dₐ over nonzero lags is zero. Since Dₐ(d) = Dₐ(p−d), its weighted sum with weights p−d is also zero. Subtract the short-mask prediction from the distance calculation and the constant part of Cᵦ drops out. This describes precisely what the longer cycle alone misses for the variance. It places no requirement on how large that remainder will be on another grid.
