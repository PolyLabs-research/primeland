# How frequently can a survivor list repeat early?

This is a mathematical argument for the [symmetry study](symmetry.md). The numerical checks are separate. The starting point is the [circle argument](mixed-case.md). Here we use several frequencies and allow arbitrary product remainders.

## Statements and scope

Fix which prime powers of an odd modulus see a square product remainder and which see a nonsquare. Use only invertible product remainders. Let

* S be the product of the square components P = p^e, with s distinct primes,
* Q be the product of the distinct nonsquare primes q, each taken once,
* H = SQ be the effective raw modulus.

These labels describe whether **the product remainder** is a square modulo each prime. S need not itself be a perfect square. Higher nonsquare powers simply duplicate the raw cycle and give equally many lifts to each effective remainder. Work with the effective list after deleting zero weights. Its length L is the product of the [local counts](proof.md). Write k for L divided by the shortest period. Thus k > 1 means the list contains k copies of a shorter block.

We obtain three results.

1. **Frequency.** Fix Q and let S grow, with no bound on the number of square components. For each ε > 0, the fraction of remainders of that prescribed type with k > 1 is at most a constant depending on Q and ε times S^(−1/4+ε). In particular it tends to zero.
2. **Possible symmetries.** For fixed Q and all sufficiently large S, every k divides 16. If L is odd this forces k = 1 for every remainder of that type.
3. **Existence with varying Q.** For every fixed δ > 0 and sufficiently large H, any type with S ≥ H^δ admits at least one full-length list. This guarantees attainment of the corresponding length in the [common repeat](proof.md). The [rank argument](rank.md) removes this relative-size condition for sufficiently large H. The [revised proof](tightening.md) gives the explicit cutoff 10^10.

These are asymptotic statements. They do not give a threshold of four primes, explain every small exception, or establish that the proportion decreases at every step.

## 1. The marker test at several frequencies

Represent a raw position x by x/H on a circle of circumference one. Addition on that circle combines the local choices independently by the Chinese remainder theorem. At a component of size m the local coordinate is the raw residue multiplied by the inverse of H/m modulo m, then divided by m. Multiplying the local product by a unit square dilates its support by the corresponding unit.

Mark positions where the weight has the fewest factors of two. A square component contributes its two roots, since only there does its local weight have odd parity. A nonsquare component contributes every survivor. The marked set is their Cartesian product. Write C(h) for the magnitude of the average of exp(2πiht) over marked points t. The average factors, so

    C(h) = C_Q(h) × ∏ |cos(2πh a_P/P)|,

where ±a_P are the scaled local roots and C_Q(h) is the product of the nonsquare marker magnitudes. Each a_P is a unit.

Let D be the largest absolute difference between the proportion of **all** survivors in a half-open arc and the length of that arc. For sorted survivors tᵢ the offsets tᵢ−i/L have range at most D. After a common rotation each tᵢ is within D/2 turns of its equally spaced position. If k does not divide h, each group of k repeated markers sums to zero on the equally spaced circle by a geometric series. Moving back to the actual positions gives

    C(h) ≤ πhD     for positive h with k not dividing h.           (1)

For fixed Q the factor C_Q(h) is bounded below by a positive constant c_Q uniformly in h and all remainders. Indeed at q the average is one if q divides h. Otherwise its numerator is the sum of a nonempty proper subset of the q-th roots of unity. Such a sum cannot vanish. The minimal polynomial of a primitive q-th root is 1+x+…+x^(q−1), since shifting by one gives a polynomial irreducible by Eisenstein's criterion at q. A zero sum would therefore require all coefficients equal. There are only finitely many local subsets and frequencies modulo each q. For Q = 1 take c_Q = 1.

## 2. A bound on the spread of all survivors

For a finite set on the circle write F(h) for the average of exp(2πiht) over its points. Products of local sets give products of these averages. For each square component P = p^e we claim

    |F_P(h)| ≤ 14 e P^(−1/4) gcd(P,h).                            (2)

**Prime case.** At p write χ(t) = exp(2πit/p). If h is a multiple of p the bound is immediate. Otherwise after incorporating the coordinate scale into h, the weighted sum over midpoints equals

    K(a,b) = Σ χ(au + b/u),      u ≠ 0 modulo p,

with a = h/2 and b = hN/2 both nonzero. This follows by pairing u with N/u. The unweighted survivor sum is half this sum plus half the sum at the two roots. We give an elementary estimate so that no sharp bound on exponential sums is required.

Expand the fourth power of the absolute value of K and sum over all a,b. Orthogonality gives p² times the number of quadruples of nonzero residues with equal pair sums and equal reciprocal pair sums. For nonzero pair sum, the product is determined because the reciprocal sum is the pair sum divided by the product. Thus there are at most two choices for the second ordered pair once the first is fixed. For sum zero there are (p−1)² quadruples. In total the count is at most 3(p−1)². For a,b nonzero the p−1 pairs (at,b/t) give the same K by substitution. Hence

    |K(a,b)|⁴ ≤ 3p²(p−1).

Dividing the bound for the unweighted sum by the (p+1)/2 survivors gives (2).

**Higher powers.** The [grid decomposition](square-case.md) uses J = (p−3)/2 + (p−1) floor((e−1)/2) + 2 equally spaced grids. The same decomposition holds after any unit scaling. On a grid of size d the sum vanishes unless d divides h, and otherwise has magnitude d ≤ gcd(P,h). Since J ≤ ep and the local survivor count A is at least P/14, the normalised magnitude is at most 14e P^(−1/2) gcd(P,h). Here A ≥ P/5 for p ≥ 5. For p = 3 use A ≥ 2P/27 from e = 3 onwards and check 9 directly. This proves (2).

Put K_S = ∏ (14e) over the square components. For their combined support,

    |F_S(h)| ≤ K_S S^(−1/4) gcd(S,h).

For any probability distribution on the grid of denominator T, Fourier inversion on that grid gives the following bound on its arc discrepancy.

    D_T ≤ 1/T + Σ |F(h)|/h,      1 ≤ h ≤ floor(T/2).             (3)

Indeed, the uniform grid differs from the arc length by at most 1/T. The grid points in the arc are consecutive cyclically. The normalised geometric sum at frequency h has magnitude at most 1/(T sin(πh/T)), at most 1/(2h) for 1 ≤ h ≤ T/2. Pair h with T−h. We also have

    Σ gcd(T,h)/h ≤ τ(T)(1+log T),      1 ≤ h ≤ T,

where τ counts positive divisors and log is natural. Bound each gcd by the sum of common divisors, sum first over multiples of each divisor, then use the harmonic sum bound.

Adding the nonsquare components averages translated copies of the square support and cannot increase discrepancy. Applying (3) with T = S therefore gives

    D ≤ 1/S + K_S S^(−1/4) τ(S)(1+log S) = S^(−1/4+o(1))         (4)

as an upper bound. Here a factor T^o(1) is bounded by a constant times T^ε for every ε > 0. The products K_S, τ(S), 2^s and ∏ 6(1+log P) all have this property. For each such product its local factor grows at most polynomially in e and log p. For any ε, at sufficiently large p the local factor is bounded by p^(εe) for every e ≥ 1. At the finitely many smaller primes a fixed multiplier per prime suffices.

## 3. How many lists can repeat?

For a uniform invertible residue of the prescribed type we may choose each local root a_P uniformly from the units, independently. Both signs yield the same absolute cosine. We have the elementary bound

    average of 1/|cos(2πa_P/P)| ≤ 6(1+log P).

To see this, let j be the distance from 4a_P to the nearest odd multiple of P, so 1 ≤ j ≤ P. The cosine magnitude is sin(πj/(2P)) ≥ j/P. At most four residues have a given distance, and there are at least 2P/3 units.

If k > 1 then (1) at h = 1 gives C(1) ≤ πD. Thus the indicator of an early repeat is at most the right side of (4) times π/C(1). Averaging and using the reciprocal estimate gives

    fraction with k > 1 ≤ (π/c_Q) × [bound (4)] × ∏ 6(1+log P).

This proves statement 1.

## 4. Why only powers of two can remain

Suppose k does not divide 16. Then k divides none of 1, 2, 4, 8 and 16. Multiply (1) at these five frequencies. By repeated angle doubling, for each square component

    ∏ |cos(2πh a_P/P)| = |sin(64πa_P/P)| / (32 |sin(2πa_P/P)|)
                         ≥ 1/(16P).

The numerator is at least sin(π/P) ≥ 2/P because P is odd and a_P is a unit. Consequently

    c_Q⁵ /(16^s S) ≤ ∏ C(h) ≤ 1024 (πD)⁵.

The lower bound is at least S^(−1−o(1)) for fixed Q. The upper bound is at most S^(−5/4+o(1)) by (4). These are incompatible for sufficiently large S. This proves statement 2. For example L is odd when all square primes are 1 modulo 4 and all nonsquare primes are 3 modulo 4, by the local counts. In that family every sufficiently large S at fixed Q has full period for every allowed remainder.

## 5. Letting Q vary for an existence result

We can avoid the small constant c_Q if we need just one example. On every square component take 2a_P ≡ 1 modulo P. Its marker magnitude at h = 1 is cos(π/P) ≥ 1/2. On each nonsquare prime choose an independent uniform unit dilation. Let B = (q−1)/2 and let μ_q be the average magnitude of its local survivor vector at frequency one. The [mean square calculation](mixed-case.md) gives μ_q ≥ (q+1)/(q−1)² ≥ 1/q because magnitudes lie between zero and one.

Put μ = ∏ μ_q. Then the expected value of C(1) is at least 2^(−s) μ. At any frequency h, a nonsquare component has expected magnitude μ_q if q does not divide h, by permuting dilations. Otherwise its magnitude is one, at most q μ_q. Combining this with (2) and taking expectations in (3) at T = H gives

    E[D] / μ ≤ 1/S + K_S S^(−1/4) τ(H)(1+log H).

Here 1/(Hμ) ≤ 1/S, and gcd(S,h) gcd(Q,h) = gcd(H,h). If

    2^(−s) > π [1/S + K_S S^(−1/4) τ(H)(1+log H)],               (5)

then E[C(1)−πD] > 0. Some choice violates the necessary condition (1) for an early repeat. The local dilations correspond to an allowed product remainder by the Chinese remainder theorem.

For S ≥ H^δ with fixed δ > 0 the factor S^(−1/4) beats all the subpower factors in (5) as H grows. This proves statement 3. To use it for the full common repeat one must still check that the [choices needed to attain each prime exponent](overlap.md) have sufficiently large square parts. The argument leaves room for a large nonsquare product paired with only a few small square components.
