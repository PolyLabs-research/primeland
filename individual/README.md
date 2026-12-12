# When does an individual list repeat early?

**Research draft · 12 December 2026.** The [common width](../closure/README.md) must work for every invertible product remainder N at a given odd modulus. Here we ask for the shortest period of **one** list. We give a classification for prime powers, an exact test for arbitrary odd moduli and a shorter sufficient test for N = 1. The proofs have not been externally reviewed.

At each midpoint x count the ordered pairs with product N. This weight equals the number of solutions to d² = x²−N modulo the modulus. Delete zero weights and read the rest cyclically in increasing order of x. Use [effective modulus](../proof.md) H, replacing nonsquare prime powers by their prime. Write L for the number of survivors. Constant lists have period one and are counted separately. A nonconstant list repeats early if its period is less than L. A change of starting point rotates the list. For a coprime stride t use product N/t².

![At modulus 77 the two halves agree for product 45. For product 1 only the lightest weights align. For 26 even those disagree.](halves.png)

The [eight retries](../closure/retries.csv) motivated this study. At 45 and 117 with product 1, and at 77, 91 and 105 with products 45, 66 and 31 respectively, the full weights repeat. At 77, 891 and 6,237 with product 1 only the marked positions repeat. A mark records whether the weight has the fewest factors of two in the list. The second row of the figure shows what such a mark can miss.

## 1. Reflection restricts the number of copies

Let c(w) count occurrences of weight w. If the list contains k identical copies, k divides g = gcd of all the c(w). We can get these counts by multiplying local weights and their multiplicities without ordering the full list.

Here is another restriction. The weight at −x equals the weight at x. If x = 0 survives then L is odd, and the rank reflection is j ↦ −j using ranks from zero. Otherwise L is even and the reflection is j ↦ −1−j. Either reflection descends to the repeated block of length D = L/k. For odd D there is exactly one fixed position. For even D the second reflection applies and has none. All other positions pair off.

Consequently **at most one weight can occur an odd number of times in the block**. When g is even and more than one of the c(w)/g is odd, k cannot contain the entire power of two in g. Replace the upper divisor g by g/2. This constraint can rule out a repeat before looking up any positions.

## 2. Complete classification for an odd prime power

For H = pᵉ with a square unit N, the only odd weights occur at the two roots of N. Hence an early repeat must be two equal halves. Nonsquare choices and the square cases at 3 and 9 are constant.

**Claim.** A nonconstant list can repeat early only for p ≥ 11 with p ≡ 3 modulo 8 and e = 1 or 2. Every short remainder at p has exactly one short lift at p², and every short remainder at p² arises this way.

* If p ≡ 1 modulo 4 then −N is square, zero survives and L is odd.
* If e ≥ 3, the two odd weights form one class of size two. There is also a class of weight 2p of size φ(p^(e−2)), from positions where x²−N has exactly two factors of p. For p ≡ 3 modulo 4 this size is 2 modulo 4. Both classes would have odd counts in the half block, contradicting reflection. This includes p = 3.
* For e = 1 or 2 the other class has weight two and size p^(e−1)(p−3)/2. If p ≡ 7 modulo 8 this too is 2 modulo 4, giving the same contradiction.

### Which remainders pass?

Write p = 8t+3 with t ≥ 1. For a unit u between 1 and p−1 let F(u) count the integers 1 ≤ x < u for which x²−u² is a **nonzero** square modulo p. There are 4t such ordinary positions over the whole prime cycle. Reflection gives F(p−u) = 4t−F(u), since neither root counts as ordinary.

For each integer 1 ≤ a ≤ (p−1)/2, the list at N = a² modulo p repeats exactly when

    F(a) = t.

Indeed zero fails. The two special positions have ranks r and L−1−r. They must lie half a cycle apart, which is also sufficient since the other weights are all equal. Thus r = (L−2)/4. Here L = 4t+2 and r = F(a).

At p² write the smaller root as b = jp+u. The ordinary positions lift in whole columns and there are no additional positive weights except the two special roots. Hence r = 4tj+F(u) must equal pt. Since p = 8t+3 and 0 ≤ F(u) ≤ 4t, this forces j = 2t and F(u) = 3t. Reflection gives u = p−a for exactly the solutions above. In particular u lies in the upper half since the lower half contains only 2t ordinary positions. The lift from a to the smaller root at p² is

    b = p(p+1)/4 − a,       N' = b² mod p².

This is a smaller root, and N' reduces to a² modulo p. The formula is bijective on the early remainders. For example, 5 and 9 modulo 11 lift to 115 and 53 modulo 121. The period goes from 3 of 6 to 23 of 46. At 11³ every nonconstant list uses its full length.

### One calculation for all products at a prime

Let χ(x) be 0 at zero, 1 at a nonzero square and −1 otherwise modulo p. Square the polynomial with coefficients χ(0), …, χ(p−1) and call the coefficient at j C(j). In the sum at 2a, pair indices a−x and a+x. The centre contributes 1. Since χ(−1) = −1, each of the F(a) ordinary positions contributes −2 and each remaining pair contributes 2. Therefore

    4F(a) = 2a−1−C(2a),      so the test is C(2a) = 2a−(p−1)/2.

[convolution.cpp](convolution.cpp) uses an exact number-theoretic transform, a fast polynomial multiplication modulo 998244353. The code checks primality and the generator. The transform is long enough to avoid wrapping and all coefficient magnitudes are below p, so signed recovery is exact. One transform-based product handles all the remainders in O(p log p) arithmetic operations. The lift needs no scan at p².

Of the **2,408 eligible primes through 100,000**, 2,085 had at least one short remainder and 323 had none. The first empty case was 563. We found 4,785 short remainders at prime level and therefore as many at the corresponding squares. [The table](primes.csv) gives the smaller roots a. The largest count observed was eight, at 43,579 and 83,243. This finite observation gives no universal maximum.

[An independent direct check](powers.cpp) enumerated ordered pairs for every unit product at odd prime powers pᵉ ≤ 10,000 with p ≤ 1,000. A prefix function measured the period. The [206 moduli](power_check.csv) gave 83,532 constant, 83,412 full-length nonconstant and 112 shortened lists. The predicted and actual sets of shortened products and periods agreed exactly.

## 3. Test the rare weights first

For a candidate k dividing the count bound, sort the raw positions of each weight w, and write r₀ < … < r_(c−1) for their ranks among **all** survivors. The following test is exact.

    r_(i+c/k) − r_i = L/k       for 0 ≤ i < c−c/k.

Check this for every weight except the most frequent. A repeat moves each occurrence forward c/k places in its own class. Conversely the equalities arrange the ranks in k translated copies of the first c/k ranks, so the class is invariant under the shift. The omitted class is the complement and must also be invariant. One wrong distance rules out that k. Testing successive prime powers dividing the bound finds the exact number of copies because the valid k are precisely the divisors of the maximal copy count.

[The implementation](ranks.py) orders classes by increasing count. It splits the prime powers into two groups. The Chinese remainder theorem writes each surviving position as (a+b) mod H for exactly one pair from two local lists A and B. The lists carry local weights. To get rank at z, write B(t) for the number of entries of B strictly below t. Then

    rank(z) = Σ over a in A of [B(z−a) + B(z+H−a) − B(H−a)].

The first term counts sums without wrapping, the other two those crossing H. Sorted B supplies each count by binary search. Thus we can look up ranks without listing the entire cycle. Local enumeration, sorting the positions of each class reached and computing each rank still cost work. On difficult inputs the direct scan can be cheaper.

### Measured coverage

[The composite check](panels.py) used ordered pairs and a prefix function as the reference for every unit product with effective H ≤ 1,001 having at least two distinct primes. For a second comparison it sampled up to 16 products per composite modulus in the [earlier squarefree census](../symmetry.md), with a fixed seed. It also checked all 88 distinct archived exceptions, including the 23 from the [fixed panel](../fixed.md), and both products in every retry. The panels overlap.

| Result | Exhaustive through 1,001 | Earlier census sample |
|---|---:|---:|
| Lists | 108,555 | 10,452 |
| Nonconstant | 77,954 | 8,968 |
| Shortened | 319 | 17 |
| Full length from counts alone | 7,130 | 166 |
| Extra full lengths from reflection | 7,436 | 259 |
| Needed rank queries | 63,388 | 8,543 |
| Settled with at most eight ranks among these | 63,037 | 8,503 |
| Period disagreements | 0 | 0 |

In the exhaustive panel, 56,310 of the 63,388 lists needing rank queries were certified full by the first pair tried for each candidate prime. The algorithm has no eight-query limit. [All shortened cases](early.csv) · [Panel totals](panels.csv).

**How much storage would shorter repeats save?** Storing just the shortest period of each nonconstant list in the exhaustive panel would remove 10,380 of 11,661,422 entries (0.089%). In the archived sample it would remove 117 of 10,580,115 (0.0011%). These totals count entries before any costs for describing the periods. They exclude savings from discarding constants or duplicate raw cycles. In these panels, proving the period from a few ranks looks more useful than compressing the final list by repetition.

## 4. A single intervening midpoint can suffice

For N = 1, the odd weights occur at the 2ˢ roots of 1, with s the number of distinct primes. An early repeat must therefore include a half-turn. If zero survives the length is odd. Otherwise ±1 are adjacent survivors across zero. For s = 1 the two odd weights cannot be opposite in a nonconstant list since they are adjacent.

For s ≥ 2 the half-turn would send this adjacent pair to the **two middle roots** in sorted order. If any survivor lies strictly between those middle roots, the pair cannot be adjacent. This proves full length. One can produce a survivor by choosing an invertible a and forming z = (a+1/a)/2 modulo H.

At H = 1,000,003 × 1,000,099 = **1,000,102,000,297** and N = 1, the four roots are 1, 104,177,312,532, 895,924,687,765 and H−1. Take a = 2. Its inverse is 500,051,000,149 and the midpoint 750,076,500,224 lies between the inner roots. Hence all **250,026,000,100** weights are needed.

As a cross-check, the third root has rank 223,981,704,958. A half-turn from the first would require 125,013,000,050. [Two rank implementations](scale.py) agreed for this and four smaller examples. At each power of ten from 100 to one million we used the next two primes congruent to 3 modulo 8. These are deliberately structured examples with known factors.

In an [exploratory check](middle.csv) of the 10,757 all-square choices in the earlier catalogue, the odd-length and single-prime rules settled 850 cases. Trying a from 2 through 32 settled another 8,034. Testing up to 32 raw positions just below H/2 settled 1,332 more, leaving 541 undecided. The budgets were chosen during exploration. Failure to find an intervening point does not imply a repeat. The exact weight test above remains available.

## Reproduce

From the repository root, using Python 3.10 or later and g++ with C++17 and OpenMP, run with assertions enabled.

    python3 -B individual/run.py
    sha256sum -c results.sha256

The optional figure uses Matplotlib via `python3 -B individual/plot.py`. The integer checks do not depend on the plot. All reported calculations assume the modulus and its local structure are accessible. Counting rank queries measures one part of the work. The [follow-up timing study](../speed/README.md) compares end-to-end costs for products of two primes. It measures period calculation only.
