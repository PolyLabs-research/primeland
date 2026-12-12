# Predicting the number of individual checks

Let H = pq, with p < q distinct primes. At a midpoint x, let a(x) and b(x) indicate that x²−N is a square, including zero, at p and q respectively. Extend both binary masks periodically. Write A and B for the numbers of ones in their periods. For a unit product at odd primes these are (p±1)/2 and (q±1)/2, using the plus sign at primes where the product is square.

Let X be the number of simultaneous ones in p successive places. Let L and R be the inclusive sparse and dense thresholds from the [global shuffle](../tails/README.md). Each is defined by a one-sided 1% probability, subject to integer rounding.

## Exactly which pieces need individual checks?

The [counting method](../scale/README.md) advances in blocks of 512 starts. It divides uncertain blocks into pieces of w = 64 starts and inspects a piece individually only if its interval of possible counts straddles a threshold. All blocks end at the row boundary q if necessary. The last piece may be shorter.

For a piece beginning at count X, write D and U for the number of downward and upward steps, respectively, including the step to the next piece. Its interval is [X−D, X+U]. Every subpiece's interval lies inside its parent's interval. Any rises and falls before the subpiece have already been incorporated in its starting count, and its own rises and falls are a subset of those remaining. Thus we can analyse all 64-step pieces directly, even those bypassed by the 512-step check.

A piece requires individual checks exactly when

    X−D ≤ t < X+U    for t = L or t = R−1.

The two events are disjoint because R−L > w here. This is a test of how much work the algorithm does. A piece may straddle the threshold without containing an extreme count.

## Keep the longer cycle

Write each start as tq+y. At a fixed y, the p rows traverse all starting phases at p exactly once. The model replaces a by a uniformly chosen mask containing A ones, leaving b unchanged. We only need a marginal expectation for each piece. No assumption of independence between overlapping windows is needed.

Take the p bits of b beginning at y. On the first w offsets, compare each bit with its replacement p places ahead.

* For the **lower** mask, keep a one only when both bits are one.
* For the **upper** mask, keep a one if either bit is one.
* Leave the other p−w offsets unchanged in both masks.

For every a, the intersections of a with these masks are exactly X−D and X+U. Let m and n be their numbers of permitted offsets, with m ≤ n. Under the model a set of k offsets has a hypergeometric overlap with a, the count of marked objects in k draws without replacement from p with A marked. Write S(k) and T(k) for the probabilities of a count at most L and at least R.

Because the masks are nested, the probability of individual checking is exactly

    S(m) − S(n) + T(n) − T(m).

For a 512-step group, subdivision occurs with probability S(m)+T(n) when n−m < R−L. The code verifies that inequality on every such group in the two panels. We weight each probability by the actual group length, sum and divide by q. Prefix sums give m and n without visiting pq starts. Only p, A, the cutoffs and the known q mask are needed.

## Shuffle both cycles

In this model independently choose uniform subsets of sizes A and B. At a piece's start, X has the hypergeometric law for A draws from q with B marked. For the tested q ≥ p+w, all incoming q positions are distinct and lie outside the original p positions. Conditional on X=x, the x active hits and A−x active misses are exchangeable among the p offsets.

For the boundary t, only t−w+1 ≤ x ≤ t+w can contribute. Write HG(M,K,k) for a hypergeometric draw count.

* If x > t, draw Y from HG(p,x,w), the number of active hits among changed offsets. Given Y, the down count D follows HG(q−A,q−A−B+x,Y). We need D ≥ x−t.
* If x ≤ t, draw Y from HG(p,A−x,w), the corresponding number of active misses. Given Y, U follows HG(q−A,B−x,Y). We need U ≥ t−x+1.

The pool size is q−A because only the A active original bits have been conditioned upon. Sum over Y and x, then both boundaries. Account for the short final piece using its own length.

[models.py](models.py) uses the probability that the required success first arrives at draw k to build the conditional tails. [The probability routines](../tails/laws.py) evaluate finite sums numerically, dropping terms below 10⁻³⁰ of the mode on the decreasing tails. The formulas are exact for the stated random models. Their floating-point values and their use as predictions of actual arithmetic masks are approximations. Enumeration of all pairs of masks for four tiny parameter sets checks the two predictions, including each fixed longer mask, within 10⁻¹².

## Why a fourth root appears

This is a large-size approximation for the two-mask shuffle. Hold r = q/p greater than one, with fixed piece length w. The exact starting variance is

    A (B/q)(1−B/q)(q−A)/(q−1).

Its leading term is σ² = p(1−1/(2r))/8. The global shuffle instead samples p positions from H with AB marked, giving leading variance 3p/16. The two distributions have the same mean AB/q. The global cutoffs therefore sit approximately z standard deviations from the local mean, where

    z = Φ⁻¹(0.99) √(3p/16) / σ.

Here Φ is the standard normal cumulative distribution and φ its density. Within w positions of either boundary, approximate each starting probability by φ(z)/σ. For the central counts involved, each offset has limiting probability 1/8 of an active fall and 1/8 of an active rise. For fixed w this follows from the conditional draws above as x/p approaches 1/4. Summing the crossing probabilities over the possible integer distances to the boundary gives the mean number of downward plus upward changes, approaching w/4. There are two boundaries. The leading estimate for the fraction checked individually is therefore

    (w/2) φ(z)/σ.

At fixed ratio this scales as 1/√p, or **H^(−1/4)**. A tenfold increase in H gives a multiplier of about 0.562. At fixed p the estimate rises with q/p. To see this, put d = 1−1/(2r). The ratio-dependent part is proportional to exp(−c/(2d))/√d, with c = 3[Φ⁻¹(0.99)]²/2 > 1. Its logarithmic derivative with respect to d is (c−d)/(2d²) > 0. At fixed H there is an additional increasing factor r^(1/4).

The normal approximation tracks the finite shuffle closely on the tested grids. Real masks can give quite different counts. The fourth-root estimate concerns the **fraction of starts** examined individually. The implementation still processes every 512-step block. There is no corresponding fourth-root runtime guarantee.
