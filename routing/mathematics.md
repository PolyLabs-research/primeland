# Why four more bits roughly halve the chance of a hit

This calculation extends the project's earlier smooth model for the first window to the actual six-window schedule. The window boundaries are arithmetic statements. Turning their lengths into probabilities uses a continuous reference distribution, so the probabilities are predictions for prime pairs.

## What is known before searching

Let the product N have even width B in bits. Its two distinct prime factors p and q are known to have B/2 bits each, with p smaller. Put

    U = 2^(B/2)         x = N/U²          t = log(q/p).

Then 1/2 ≤ x < 1. In units of U the factors are √x exp(−t/2) and √x exp(t/2). The upper bound on q gives 0 < t < −log x. The lower bound on p follows from x ≥ 1/2 and q < U. Thus the product itself restricts the possible ratio. This reasoning uses a property of the source. An arbitrary product of width B does not guarantee equal factor widths.

For a reference model draw two independent uniform real numbers on [1/2,1), sort them and retain products x ≥ 1/2. The absolute Jacobian of the transformation from (x,t) to the two sorted numbers is 1/2. The joint density on the allowed region is constant. Hence t given x is uniform on [0,−log x], and x has density (−log x)/Z with Z = (1−log 2)/2. Uniform draws from the primes need not obey this exactly.

## The six ratio intervals

For a multiplier pair (a,b) put M = ab, R = √(MN) and c = log(a/b). The midpoint for this assignment and its distance from R satisfy

    m = (ap + bq)/2 = R cosh((t−c)/2)
    (m−R)/2 = R sinh²((t−c)/4).

The search starts at the first integer at least R of the required parity and proceeds by twos. The true midpoint has that parity. Its zero-based index is precisely floor((m−R)/2). It falls in the first H positions exactly when

    |t−c| < d(H) = 4 asinh √(H/R).

A stage checking offsets L through H−1 uses the part with d(L) ≤ |t−c| < d(H). This matters for the extra 7 to 5 stage if its earlier prefix is absent. The index formula also gives the [independent integer check](contributions.py).

| Centre q/p | a | b | M | Sides at large widths |
|---|---:|---:|---:|---:|
| 1 | 1 | 1 | 1 | 1 |
| 5/3 | 5 | 3 | 15 | 2 |
| 7/5 | 7 | 5 | 35 | 2 |
| 5/4 | 10 | 8 | 80 | 2 |
| 6/5 | 12 | 10 | 120 | 2 |
| 9/7 | 9 | 7 | 63 | 2 |

The two even search multipliers use four times the reduced product so their midpoint is integral. A successful square gives (m−y)(m+y) = Mpq. Since p and q exceed M, a proper divisor requires the two primes on opposite sides. Enumerating factor pairs of M and enforcing parity gives the table for ratios between 1 and 2. For M even the two assigned multipliers must both be even and sum to 2 modulo 4. Other assignments have centres outside the allowed range and are too distant to meet these short windows at the widths tested. [The audit](audit.py) separately checks the actual results using all possible splits, including reverse assignments.

For a given x we take the union of the stage intervals, clip it to [0,−log x], then divide its length by −log x. The frozen table uses the centre of each product bin, so even within the model this lookup has finite resolution. The audit reconstructs the probability from the separate scheduled stages and an alternative expression for the inverse hyperbolic function. The additional scale calculation below followed the experiment. It did not choose the table.

## Averaging over the products

As B increases with bounded stage lengths,

    d(H) = 4 √H M^(−1/4) x^(−1/4) 2^(−B/4) + O(2^(−3B/4)).

This follows by expanding asinh at zero. For sufficiently large B the different centres are disjoint. Only one side of the centre at 1 is allowed. A full two-sided interval at any other centre fits up to x near b/a. Replacing the clipping transition by a sharp cutoff at b/a affects a range of x of width O(2^(−B/4)) by an interval length of the same order. The density factor −log x cancels the denominator of the conditional probability. Thus the integrated transition error is O(2^(−B/2)), including the end near x = 1.

On a band [u,v] of constant schedule, use h = min(v,b/a) and ignore the term if h ≤ u. With s the number of sides in the table, each stage contributes the following coefficient of 2^(−B/4).

    C_stage = 4s (√H−√L) M^(−1/4) × (4/3)(h^(3/4)−u^(3/4)) / Z

Adjacent stages telescope. With a bounded number of schedule bands, summing gives the leading smooth probability C(B) 2^(−B/4) with error O(2^(−B/2)). This statement concerns the continuous model using the schedule at each width, before lookup rounding. The coefficient can change if the schedule changes. It need not be universal.

[Computing the integral](law.py) gives coefficients from **4,572.31 to 4,572.96** across the seven schedules tested. No hit counts enter that calculation. At 86 bits the 1 to 1 window contributes about 2,591.46 of 4,572.91, or 56.7%. The other five together account for the remaining 43.3%. See the [coefficients by width](law.csv) and [counts by window](contributions.csv). The leading calculation and the frozen bin forecasts differ slightly because the latter retain clipping and use actual observed products.

This explains a decline in coverage under this reference distribution, with fixed search budgets. It gives no general bound on prime gaps and no proof that the same percentage applies to a different generator.
