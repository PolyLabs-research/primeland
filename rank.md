# A full-length example for every sufficiently large effective modulus

**Proof draft for review.** This extends the [harmonic argument](harmonics.md) to the case of a small fixed square component and a growing nonsquare product. It concerns the [midpoint weights](proof.md) only.

The [centred argument](tightening.md) now gives a sufficient bound of 10^10. The [finite verification](closure/README.md) covers the remaining interval. This page records the original derivation.

## Statement

Prescribe whether an invertible product remainder N is square or nonsquare at each prime dividing an odd modulus. Keep the full prime power P = p^e at a square choice and just the prime q at a nonsquare choice. Write S for the product of the retained square powers, Q for the product of the nonsquare primes and **H = SQ**. We call H the effective modulus. A higher power at a nonsquare choice merely repeats the raw block, since every surviving local weight is two.

Assume there is at least one varying square component, meaning a square power other than 3 or 9. Read the midpoint positions in order modulo H, deleting zeros. Write L for the resulting length, the product of the [local survivor counts](proof.md). It depends only on the prescribed choices.

**Claim.** If H ≥ 10^160, some allowed N has shortest period L. The bound is sufficient and deliberately loose. No assumption on the relative sizes of S and Q is needed.

For a squarefree modulus M, every choice has H = M. Consequently the [common repeat formula](proof.md) is exact for every squarefree M ≥ 10^160. For general M the argument applies separately to each choice. An arbitrarily large M may have a small H for some choices. A choice with no varying component has constant weights and contributes period one.

It would suffice for the unrestricted formula to verify full-length attainment on the finite set of remaining effective choices. There is no practical exhaustive check up to this bound here. Even if one choice fails to attain its length, the least common multiple over all choices might still be the predicted one.

## 1. Compare two distributions on the same grid

Work on the cyclic grid of H positions. Let U put equal probability on each survivor. Mark the survivors whose weight contains the fewest factors of two and let V put equal probability on the markers. Set D = V−U, a signed measure of total mass zero and total variation norm at most two.

At a square power the markers are precisely the two roots of N. Only there is the local weight odd. At a nonsquare prime all survivors are markers. The Chinese remainder theorem makes both distributions products of local distributions, with the coordinates added on the circle as in the [circle proof](mixed-case.md). The coefficient at frequency h of a measure B is

    B̂(h) = Σ_x B(x) exp(2πi h x/H).

Thus the coefficient of a product is the product of the local coefficients. Write U_S and V_S for the square components, and R for the distribution common to U and V on the nonsquare components. Then

    Û(h) = Û_S(h) R̂(h),      D̂(h) = (V̂_S(h)−Û_S(h)) R̂(h).

Fix one allowed N and independently dilate each local coordinate by a uniform unit. This corresponds to multiplying its local N by the square of that unit. It preserves the prescribed choices. Fixed unit factors from the coordinate conversion are absorbed by the random dilations. All expectations below are over these dilations.

## 2. Change to survivor order

Define f₀(x) = Σ_{0 ≤ y < x} U(y) − x/H. Subtract its mean over the H grid points to obtain f. This only changes a common phase. At the survivor of zero-based rank j, x/H + f(x) equals j/L minus that mean.

Consider the first harmonic in survivor order,

    T = Σ_x D(x) exp(2πi (x/H + f(x))).

If the weights consist of k > 1 equal blocks, the markers repeat in the same blocks. The k copies of each marked rank give a vanishing geometric series, and the equally weighted survivors also sum to zero. Thus **T ≠ 0 is sufficient for a full-length list**. We need only one such dilation.

Expand f(x) = Σ_{h ≠ 0} c_h exp(2πi h x/H), taking signed frequencies −(H−1)/2 through (H−1)/2. The cyclic difference f(x+1)−f(x) is U(x)−1/H. Therefore

    c_h = Û(−h) / [H (exp(2πi h/H)−1)],     |c_h| ≤ |Û(h)|/(4|h|).

This uses sin(π|h|/H) ≥ 2|h|/H. Taylor's inequality |exp(it)−1−it| ≤ t²/2 now gives

    T = D̂(1) + J + E,
    J = 2πi Σ_{h ≠ 0} c_h D̂(1+h),          |E| ≤ 4π² ‖f‖∞².          (1)

The h = −1 term vanishes exactly because D̂(0) = 0. Subtracting U before expansion is important. It removes a term that would otherwise be as large as the signal under study.

## 3. Size of the leading term

### Square components

For a local square power P, let A_P be its number of survivors and let m_P be the mean square of its marker coefficient at frequency one. Choose the local reference product 1, so that the roots before dilation are ±1. Averaging exp(2πi a x/P) over units a gives 1 for x = 0 modulo P, −1/(p−1) for nonzero multiples of P/p, and zero otherwise. This follows by subtracting the sum over multiples of p from the full geometric sum.

The local marker coefficient is cos(2πa/P). Consequently

    m_P = (p−2)/(2(p−1)) if e = 1,      m_P = 1/2 otherwise.

Both local coefficients are real by reflection. Their expected product b_P is the average over surviving x of the unit average above evaluated at x−1, using symmetry to combine the roots ±1. The point x = 1 contributes one. At most p−1 other points can contribute −1/(p−1). Thus 0 ≤ b_P ≤ 1/A_P. Also b_P = m_P for the flat cases 3 and 9.

At a varying component with p ≥ 5 we have A_P ≥ 3 and m_P ≥ 3/8. For p = 3 and e ≥ 3 we have A_P ≥ 4 and m_P = 1/2. Hence b_P ≤ (8/9)m_P at every varying component. Since there is at least one and |V̂_S(1)| ≤ 1,

    E |V̂_S(1)−Û_S(1)| ≥ E [(V̂_S(1)−Û_S(1)) V̂_S(1)]
                        = ∏ m_P − ∏ b_P ≥ (∏ m_P)/9.               (2)

### Nonsquare components

At a nonsquare q put β_q = (q+1)/(q−1)². The local magnitude X = |R̂_q(1)| has E X² = β_q by averaging pair differences over the (q−1)/2 surviving residues, as in the [mixed proof](mixed-case.md).

We also have E X⁴ ≤ 6β_q². Here are the details. At a fixed nonsquare n, the ordered pairs with product n give uniform mass at survivors, since each has two pairs. Under dilation a the local coefficient is K(a/2,an/2)/(q−1), where

    K(u,v) = Σ_{z ≠ 0} exp(2πi(uz+v/z)/q).

All arithmetic inside the character is modulo q. The sum of |K|⁴ over all u,v is at most 3q²(q−1)². Indeed orthogonality multiplies by q² the number of pairs of ordered pairs with equal sums and equal reciprocal sums. For nonzero sum the product is determined and there are at most two orderings of the second pair. Zero sum contributes (q−1)² choices.

For nonzero u,v the value of K depends only on uv by substitution, with q−1 pairs per nonzero product. As a varies, a²n/4 visits each product at most twice. Thus the average of |K(a/2,an/2)|⁴ over a is at most 2/(q−1)² times the full fourth-moment sum, hence at most 6q². Division by (q−1)⁴ proves the asserted bound.

Hölder's inequality gives E X² ≤ (E X)^(2/3) (E X⁴)^(1/3), so E X ≥ √(β_q/6). With t the number of nonsquare primes and β = ∏ β_q, independence and (2) give

    E |D̂(1)| ≥ (∏ m_P) √β / (9 · 6^(t/2)).                        (3)

## 4. The change of order costs less

Define

    α = ∏ P/(φ(P) A_P),     W = 1 + log H,

where the product is over square powers, φ counts units and log is natural. Both α and β are at most one. At any frequency h a square component has expected squared survivor coefficient at most gcd(P,h) P/(φ(P) A_P). Indeed multiplying a unit by h has at most gcd(P,h) preimages, and Parseval gives the sum of squared coefficients over all P frequencies as P/A_P. At q the corresponding expectation is β_q unless q divides h, when it is one, at most qβ_q. Consequently

    E |Û(h)|² ≤ αβ gcd(H,h),       E |D̂(h)|² ≤ 4β gcd(Q,h).          (4)

The second bound uses the factorisation in section 1 and |V̂_S−Û_S| ≤ 2.

Let τ count positive divisors. Over nonzero signed frequencies we have

    Σ gcd(H,h)/|h| ≤ 2 τ(H) W,
    Σ_{h ≠ 0,−1} gcd(Q,1+h)/|h| ≤ 3 τ(H) W.

For the first, bound a greatest common divisor by the sum of common divisors and sum over multiples. For the second, on positive h use 1/h ≤ 2/(h+1), and for h ≤ −2 use 1/|h| ≤ 1/|h+1|. The resulting harmonic sums run no further than H and τ(Q) ≤ τ(H).

Apply Cauchy–Schwarz first to the expectation of each product in J and then to the sum over h, omitting −1. By (1) and (4),

    E |J| ≤ πβ √α Σ_{h ≠ 0,−1} √(gcd(H,h) gcd(Q,1+h))/|h|
          ≤ π √(6α) β τ(H) W.

For the remainder, ‖f‖∞ ≤ Σ |c_h| and weighted Cauchy–Schwarz give

    E ‖f‖∞² ≤ (2W/16) Σ_{h ≠ 0} E |Û(h)|²/|h|
             ≤ αβ τ(H) W²/4.

It follows that

    E (|J|+|E|) ≤ π √(6α) β τ(H) W + π² αβ τ(H) W².                 (5)

No independence between frequencies is assumed. The sharing of the nonsquare distribution in (4) contributes a factor β to (5), whereas the main term in (3) has only √β.

## 5. A uniform sufficient bound

When (3) exceeds (5), the triangle inequality gives E |T| > 0. We give explicit, conservative constants. Since π√6 + π² < 18, the ratio of the upper error bound to the lower signal bound is at most

    162 τ(H) W² × ∏ [√(P/(φ(P) A_P))/m_P] × ∏ √(6β_q).            (6)

In the square product, multiply each bracket by √P. The resulting factor is at most 19 for p = 3, at most 10 for p = 5 or 7, and at most 4 for p ≥ 11. To verify this, use the [local count](proof.md).

* At 3, A_P ≥ P/14 and m_P ≥ 1/4, giving at most 4√21.
* At 5 or 7, A_P ≥ P/5, P/φ(P) ≤ 5/4 and m_P ≥ 1/4, giving at most 10.
* At p ≥ 11, A_P ≥ (p−3)P/(2p), P/φ(P) = p/(p−1) and m_P ≥ 4/9. The bound is at most (9/4)√(2·11²/(10·8)) < 4.

For nonsquares, √(6qβ_q) ≤ 4 for q ≥ 5 and is below 19 at 3. With r distinct primes in H, (6) is therefore bounded by

    5000 · W² · 4^r τ(H) / √H,

using 162 · 19 · 10² / 4³ < 5000. For p^e in H, the factor 4(e+1)/p^(3e/8) decreases for e ≥ 1 since 3/2 < 3^(3/8). Therefore

    4^r τ(H)/H^(3/8) ≤ ∏_{odd primes p < 256} 8/p^(3/8) < 2·10^10.

The last finite comparison is checked by raising to the eighth power in [rank_constants.py](rank_constants.py). The cutoff 256 is where 8/p^(3/8) equals one. The ratio is now at most

    5000 · (2·10^10) · (1+log H)² / H^(1/8).

This decreases for log H > 15. At H = 10^160 use log 10 < 3 to get an upper bound of 5000 · (2·10^10) · 481² / 10^20 < 1. This proves the claim.

## Checks and limitations

[The diagnostic script](rank_check.py) checks the Fourier expansion, moment inequalities and cancellation on small effective lists and on all shortened examples from the [fixed-component study](fixed.md). These are numerical diagnostics. Only the small integer comparisons in [rank_constants.py](rank_constants.py) enter the final cutoff calculation. The mathematical argument has not been externally peer reviewed or formalised.

The bound concerns the existence of one suitable remainder for each assignment. It allows other remainders to have early repeats. It gives no computational speed claim. Reducing the large interval of undecided effective choices is a separate problem.
