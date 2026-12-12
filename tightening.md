# Reducing the sufficient bound to ten billion

**Proof draft for review.** The [first rank argument](rank.md) gave a uniform sufficient bound of 10^160. This version gives **10^10** for the same statement. Three changes matter. We centre the displacement at each survivor, sum the energy of the whole distribution before bounding individual frequencies, and bound each small prime separately. The last step uses an [exact rational calculation](tightening.py).

## What the bound means

Take an odd modulus and prescribe, at each of its prime factors, whether the invertible product remainder N is a square or a nonsquare. A square choice keeps the full power P = p^e. A nonsquare choice needs just q, since higher powers duplicate a block. Let H be the product of these retained components. It is the **effective modulus** of this choice.

**Claim.** If H ≥ 10,000,000,000 and some square component is different from 3 and 9, at least one allowed N needs the entire list of positive [midpoint weights](proof.md) over H. All choices without such a component give constant weights.

For squarefree moduli, H is the original modulus for every choice. Thus for every odd squarefree modulus at least ten billion, the least common repeat equals the [predicted bound](proof.md). Repeated prime factors need more care. An arbitrarily large original modulus may have a small H when a high power lies on the nonsquare side.

This is a sufficient cutoff. The subsequent [finite verification](closure/README.md) uses the estimates below to cover all smaller choices. Only the existence of a full-length example is at issue. Individual lists can repeat early.

## 1. Centre the change of coordinates

Use the [rank argument](rank.md) with L surviving points and M markers, the points whose weights have the fewest factors of two. In this note M counts markers. Let U and V be the uniform probability measures on survivors and markers respectively. Write D = V−U and v = L/M. The circle has circumference one. A hat denotes the sum against exp(2πiht) at frequency h. Average over independent uniform unit dilations of the local sets. They preserve the prescribed square status.

Let f be the cumulative mass of U minus position, centred to have integral zero over the circle. At a jump take the midpoint of its left and right limits. At the j-th survivor in increasing order, starting at zero, position plus f is (j+1/2)/L up to a common rotation. The change from the earlier convention is a constant on survivors, so it preserves the magnitude of the rank harmonic.

    T = ∫ exp(2πi(t+f(t))) dD(t) = D̂(1) + J + R.

A shorter repeat forces T = 0 by cancellation of equally spaced copies. Here J is the linear term of the exponential expansion in f and R is the remainder. We will show that E|J| + E|R| < E|D̂(1)|.

Put n = (H−1)/2 and take signed grid frequencies −n through n. The grid mean of f equals its integral since f is linear between grid points and uses midpoint values at jumps. Thus its constant coefficient is zero. The difference formula from the rank argument acquires half the mass at each grid point. For h ≠ 0 the grid Fourier coefficients are

    c_h = Û(−h) [1/(exp(2πih/H)−1) + 1/2] / H,
    |c_h| = |Û(h)| |cot(πh/H)|/(2H) ≤ |Û(h)|/(2π|h|).

In particular J = 2πi Σ c_h D̂(1+h). Its h = −1 term vanishes.

## 2. Sum over a frequency class before bounding it

Let B be either U or D, and let b_h = E|B̂(h)|². Multiplying h by a unit permutes the dilations, so b_h depends only on gcd(H,h). Write W = log H and

    G = W + 1 + Σ_{p dividing H} log(p)/(p−1).

We claim

    Σ_{h=1}^n b_h/h ≤ G Σ_x |B(x)|².                              (1)

On the right, x runs over grid points and B(x) means the mass there. The sum of squares does not depend on dilation.

To prove (1), fix a divisor g = gcd(H,h), set t = H/g > 1 and write h = gj. The permitted positive j are at most (t−1)/2 and coprime to t. Their reciprocal sum is at most

    (φ(t)/t) [log t + 1 + Σ_{p dividing t} log(p)/(p−1)].

Indeed, let F(y) sum 1/j over j ≤ y coprime to t. Put y = (t−1)/2. Factor each integer up to y uniquely as dj, with every prime of d dividing t and j coprime to t. The ordinary harmonic sum is therefore Σ_d F(y/d)/d. For every d, F(y/d) ≥ F(y)−1−log d by integral comparison. Over all such d the sum of 1/d is t/φ(t), and the sum of (log d)/d divided by that is Σ log(p)/(p−1), by geometric series. The ordinary harmonic sum to y is at most log(2y+1) = log t, by integrating 1/x over intervals centred at each integer. These facts give the stated bound.

After dividing by g, the reciprocal sum for this class is at most G φ(t)/H. There are φ(t) signed frequencies in the class. Summing the classes and using discrete Parseval proves (1).

For H ≥ 10^10 we have G ≤ 1.2 W. Primes at least 11 contribute at most one tenth of their logs. The excess at 3, 5 and 7 totals less than one, and W > 20.

## 3. Bound the linear term

For B = U the mass sum in (1) is 1/L. For D it is 1/M−1/L. For the shifted frequencies with b_h = E|D̂(h)|² we have

    Σ_{0<|h|≤n} b_{1+h}/|h| ≤ (9/4) Σ_{j=1}^n b_j/j.

Here b₀ = 0. The coefficient at j = 1 is 1/2. For 2 ≤ j < n it is 1/(j−1)+1/(j+1), at most (9/4)/j for j ≥ 3. The excess at j = 2 is absorbed at j = 1 because b₂ = b₁, as 2 is a unit. At j = n the coefficient is 1/(n−1)+1/n, also within the bound for n ≥ 5.

Cauchy–Schwarz over dilations and frequencies now gives

    E|J| ≤ (3/√2) G √[(1/M−1/L)/L]
         ≤ 2.55 W √(1−1/v) / √(LM).                              (2)

## 4. Two independent bounds on the remainder

First, on the grid the absolute value of f is bounded by the sum of the absolute Fourier coefficients. Cauchy–Schwarz, (1) and the harmonic sum bound give E max |f|² ≤ WG/(π²L). Since the absolute masses of D sum to 2(1−1/v), Taylor's inequality gives

    E|R| ≤ 4(1−1/v) WG/L ≤ 4 WG/L.                                 (3)

The second bound uses the centred jumps. Between jumps f has slope −1. Integrate the derivative of f³ around a full turn, including the jumps of size 1/L. The jump of the cube at a midpoint value z is 3z²/L + 1/(4L³). Consequently

    ∫ f² dt = ∫ f² dU + 1/(12L²).                                 (4)

The Fourier series of the continuous-circle sawtooth, or integration by parts followed by Parseval, gives

    E ∫ f² dt = Σ_{h≥1} E|Û(h)|² / (2π²h²) ≤ K/(12L).

Here h ranges over all positive integers, and K is a product with the following local factors.

| Component | Factor in K |
|---|---:|
| Square at a prime p with exponent one | (p+1)/(2p) |
| Square at P = p^e with e ≥ 2 | 1+1/p |
| Nonsquare at q | (q+3)/(2q) |

For details, normalise the weights 1/h² to sum to one. The valuations at different primes are independent by the Euler product, with probability (1−1/p²)/p^(2j) for valuation j. At a component P = p^e let a_j be the expected local squared coefficient for frequencies of valuation j, grouping all j ≥ e at e. Averaging over units makes it constant within each group. For a uniform grid frequency the probabilities are (1−1/p)/p^j below e and 1/P at e. Their weighted sum of a_j is 1/A by Parseval, where A is the local support size. Under the reciprocal-square weights, the ratio of probabilities is at most 1+1/p, proving the higher-power bound. At a prime, a₁ = 1 and a₀ = (p−A)/(A(p−1)). Multiplying the reciprocal-square average by A gives the other two factors by substitution. Independence of dilations and multiplication of support sizes give the global bound.

At a marker, the absolute mass of D is v−1 times that of U. At other survivors it equals the mass of U. Applying (4) yields

    E|R| ≤ (π²/6) K max(1,v−1)/L.                                 (5)

Take the geometric mean of (3) and (5), using max(1,v−1) ≤ v. This gives

    E|R| ≤ 2.82 W √K / √(LM).                                      (6)

If exactly one square component varies and v ≤ 5, we instead use E|R| ≤ 5 √K / √(LM). Indeed all nonsquare factors of K are at most one. Besides a possible flat component 3 or 9, the only remaining factor is the varying one. Hence K ≤ (4/3)(6/5), and (5) implies this stronger bound.

## 5. A lower bound on the signal

Local coefficients at frequency one are real by reflection. On a square component P write m = cos(2πa/P) for the marker coefficient under dilation a, and u for the local survivor coefficient. Let d_P be a positive lower bound on E|m|. On a nonsquare prime q both coefficients coincide, and d_q is a positive lower bound on their mean absolute value. Put d = ∏ d_i over all components.

For each varying square power let ρ_P bound |E[sign(m)u]|/d_P. Flat components have identical marker and survivor coefficients, so they factor out. Test the difference of the square products against the sign of the marker product. Independence gives

    E|D̂(1)| ≥ d · gap,       gap = 1 − ∏ ρ_P,

where the product in the gap runs only over varying square components. With a single varying component one may increase the gap to any larger certified lower bound on E|m−u|/d_P. If there are several, using any two of their ρ values gives a valid, possibly smaller, gap since all of them are below one.

Define the two dimensionless quantities

    X = H^(1/4) √(1−1/v) / (√(LM) d · gap),
    Y = H^(3/10) √K / (√(LM) d · gap).

The [exact checker](tightening.py) proves the following bounds.

| Varying square components | X at most | Y at most |
|---|---:|---:|
| Exactly one, v ≤ 5 | 4.5 | 4.5 |
| All other nonconstant choices | 3.9 | 3.4 |

### How the checker covers arbitrarily many primes

Apart from the gap and the factor √(1−1/v), X and Y are products. At a square component the contribution to √(LM) is √(2A) with A the number of local survivors. At a nonsquare prime it is (q−1)/2. The [local table](tightening_local.csv) stores upper bounds x and y on the resulting two factors. S and N in its labels mean square and nonsquare. The column single is the optional single-component gap.

* For odd prime powers below 600, plus 729, the checker uses support sets obtained from squares modulo the component. It averages over units up to sign. It uses rational bounds on π from the alternating arctangent series and Machin's identity. Cosines are reduced by reflection to the first quadrant, bounded by Taylor polynomials of degrees 14 and 12, then rounded outwards. Fractional powers are bounded by raising rational candidates to integer powers.
* For a nonsquare q ≥ 600 the [fourth-moment estimate](rank.md) gives d_q ≥ √(q+1)/(√6 (q−1)). Thus both x and y are at most one, as verified at 600 with decreasing upper bounds.
* For a remaining square P, take d_P = 3/5. The mean of |cos(2πt)| over the circle is 2/π. Summing over a grid of size m differs from m times this mean by at most π/2, using the Lipschitz bound 2π on intervals centred at the grid points. Subtract the grid of multiples of p. The unit average is at least 2/π−π/φ(P) > 3/5. Cauchy–Schwarz and Parseval give ρ_P ≤ √[p/((p−1)A)] / d_P. For p ≥ 5 use A ≥ P/5 and P ≥ 600. For p = 3 use A ≥ P/14 and P ≥ 2,187. The latter prime has its own entry. The generic entry for p ≥ 5 has x and y below one.

For each underlying prime the checker takes the maximum of one and each possible local factor, separately for X and Y. Omission contributes one. For one varying square component, replace that prime's maximum by its actual bound and include the gap and √(1−1/v). For two or more varying square components, replace the maxima for any two, use their gap, and bound the square root by one. Two distinct primes above the table can use the same generic entry. That entry may also represent a high power of a small prime. Leaving a redundant maximum in place only increases the bound. This reduces the verification to single entries and pairs, including the two tail bounds.

## 6. Final comparison

For one varying component with v ≤ 5, divide (2) and the stronger version of (6) by the lower signal bound and add. For all other choices use (2) and (6) directly. The two ratios are bounded respectively by

    4.5 [2.55 W/H^(1/4) + 5/H^(3/10)],
    3.9 · 2.55 W/H^(1/4) + 3.4 · 2.82 W/H^(3/10).

Both decrease for H ≥ 10^10. At the endpoint, using log H < 23.1 and H^(1/4) > 316, they are below 0.862 and 0.949. Thus E|T| > 0, which proves the claim.

## Verification and scope

Run `python3 -B tightening.py` with assertions enabled for the rational verification. The [diagnostic](tightening_check.py) independently reconstructs the local sets from ordered pairs, then checks the centred displacement, energy identity and harmonic estimates numerically on [2,536 effective lists](tightening_check.json) through modulus 151. Those floating-point calculations do not enter the proof. Neither the old nor the new argument has been externally peer reviewed or formally verified.
