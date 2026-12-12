# How long can the repeat be?

Take an odd modulus M ≥ 3 and a product remainder N coprime to M. The weight at x is the number of solutions d to

    d² ≡ x² − N  (mod M).

Each solution gives an ordered pair (x−d, x+d) of product N. Conversely every such pair (u,v) has midpoint x = (u+v)/2 and d = (v−u)/2 because 2 is invertible. Read the weights at x = 0, …, M−1, discard zeros and repeat the resulting list forever. Call its shortest period D(M,N). Let R(M) be the least common multiple of those periods over all allowed N.

Starting elsewhere only rotates the list. With a stride t coprime to M, divide both x and d by t modulo M. This gives a consecutive scan with product remainder N/t², so R also covers every invertible stride. Neither non-invertible strides nor non-unit products are assumed here.

## Counting the local possibilities

For each exact prime power P = p^e in M we need two counts. First work modulo p. The sum of the weights is p−1 because each nonzero u has one partner N/u. The weight is two at a nonzero square difference x²−N, one at zero and zero elsewhere. Thus the number of entries of weight two is (p−1)/2 if N is a nonsquare and (p−3)/2 if N is a square.

A nonzero root d modulo p lifts uniquely at each step. Adding a multiple of p^j to d changes the next digit of d² by that multiple's coefficient times 2d, which is invertible modulo p.

* **N nonsquare modulo p.** The difference never vanishes modulo p. All surviving weights are two, and the raw pattern already repeats after p positions. Use B = (p−1)/2 survivors over that shorter block, even for higher powers.
* **N square modulo p.** The ordinary weight-two positions have (p−3)p^(e−1)/2 lifts. Two more positions have x² = N modulo P, each of weight p^floor(e/2), since d must be divisible by p^ceil(e/2).
* For the remaining positions, the exact power of p dividing the difference must be even, say 2t with 0 < 2t < e. After removing that power the remaining unit must be a square. There are φ(p^(e−2t))/2 such units, where φ counts invertible remainders. Each has two square roots. Each corresponding difference δ gives two positions x because N+δ is a nonzero square modulo p and both roots lift. Each position has weight 2p^t because each root of the reduced equation for d/p^t has p^t extensions.

Consequently the survivor count for a square N over the full P positions is

    A = 2 + (p−3)p^(e−1)/2 + Σ φ(p^(e−2t)),    1 ≤ t < e/2.

These weights vary except at P = 3 or 9, where A = 2 and both weights are identical. Since p ≡ 1 modulo B, the middle term is congruent to −1 and all the terms in the sum vanish modulo B. Hence A ≡ 1 modulo B and gcd(A,B) = 1.

## A bound for every odd modulus

Use the Chinese remainder theorem to combine the choices. Each combination of square and nonsquare cases is possible. Weights multiply. Over one raw cycle using P for each square case and p for each nonsquare case, the number of surviving positions is the product of the corresponding A and B counts. This gives a period after deleting zeros. When all surviving weights are equal, use period 1 instead.

Let U be the least common multiple of these periods. Then **R divides U**. For a shorter expression, set aside the component 3 or 9 if present, taking F = 2 in that case and F = 1 otherwise. Keep powers of 3 from 27 upwards. If no components remain, U = 1. Otherwise

    U = F × ∏ (Aᵢ Bᵢ) / gcd(B₁, …, Bₛ).

To see this, first allow every choice on the remaining components. For each prime ℓ the largest exponent in a product is the sum of its largest local exponents. Since Aᵢ and Bᵢ are coprime, this gives ∏ (Aᵢ Bᵢ). Now require at least one A, as the all-B list has constant weights. If some Bᵢ lacks ℓ, choose Aᵢ there without losing any exponent. If every Bᵢ contains ℓ, choosing one A costs at least the smallest exponent among the Bᵢ, and that cost is attainable. This removes exactly their greatest common divisor. The component set aside independently offers a multiplier of 1 or 2 on each remaining product. This explains F.

For a prime p ≥ 5 with e = 1, A B = (p²−1)/4. At M = 105 the bound is 2 × 6 × 12 / gcd(2,3) = 144. Adjoining 11 adds A = 6, B = 5 and multiplies the bound by 30. Replacing 3 by 9 preserves the bound in general. Equality of the actual repeats under that replacement is verified for the matched cases in the [study](README.md).

## When the bound is attained

**Every odd prime power.** The cases 3 and 9 have constant weights. Otherwise U = A. Use N = 1. Exactly two survivors, x = ±1, have odd weight. If the list consists of several identical blocks their number divides two. Two blocks would put the odd entries half a cycle apart. The distance between them through x = 0 is one if −1 is a nonsquare and two otherwise. In the first case A > 2. In the second, a square root of −1 has order four, so p ≡ 1 modulo 4. Then A is odd for e = 1 and at least seven for e ≥ 2. In neither case is that distance half the list. Thus D(P,1) = A.

**A prime power P = p^e with p ≥ 5 multiplied by m = 3 or 9.** Here M = mP and U = 2A. Take N = a². For m = 3 take a = 1. For m = 9 take the unique a among 1, 2, 4 with 2a ≡ ±P modulo 9. The three choices cover the units up to sign.

The surviving positions modulo m are ±a, both of odd weight. Exactly four survivors have odd weight modulo M, where x is also ±a modulo P. In order they are

    a,  y,  M−y,  M−a.

Here y is the unique one of P−a and P+a that is ±a modulo m, by the choice of 2a. The order follows from P > 2a for P ≥ 11 and from the small cases below. The outer two are adjacent across zero because no smaller nonnegative position than a survives modulo m. If the list repeated nontrivially, the number of blocks would divide four, forcing a half-turn symmetry. It would send those adjacent odd entries to the inner two. It suffices to find one survivor strictly between y and M−y.

* For e ≥ 2 the interval has length at least (m−2)P−2a > mp. Choose any of the (p−3)/2 ordinary surviving residues modulo p. Every lift survives, and pairing it with a modulo m gives a survivor every mp positions.
* For e = 1, m = 3 and p ≥ 11, the interval contains p+t for 2 ≤ t ≤ p−2. These t include all (p−3)/2 ordinary survivors modulo p. At most ceil((p−3)/3) of the positions fail modulo 3, fewer than that count.
* For e = 1, m = 9 and p ≥ 13, there are p−3 ordinary survivors in total after imposing both conditions. Outside the open interval there are 2y+1 ≤ 2p+9 consecutive cyclic positions. At most 2 ceil((2p+9)/9) ≤ (4p+34)/9 < p−3 of these can be ±a modulo 9.
* The remaining cases have the following direct witnesses z. In each, y < z < M−y and z²−a² is a square modulo M.

| m | p | a | y | z |
|---:|---:|---:|---:|---:|
| 3 | 5 | 1 | 4 | 5 |
| 3 | 7 | 1 | 8 | 10 |
| 9 | 5 | 2 | 7 | 20 |
| 9 | 7 | 1 | 8 | 10 |
| 9 | 11 | 1 | 10 | 26 |

This rules out the half-turn, proving D(M,a²) = 2A. The [circle argument](square-case.md) extends the full period for square choices to any number of prime powers. The [mixed-case argument](mixed-case.md) and its [extension through 13](overlap.md) prove equality for every modulus supported on 3, 5, 7, 11 and 13. The [computer-assisted proof draft for all odd moduli](closure/README.md) combines a uniform harmonic estimate with a finite verification.

## What the digits encode

Fix the pattern and its starting alignment. The last k base-b digits of the surviving position index give its remainder modulo b^k. That information determines its weight on arbitrarily long lists exactly when every shift by b^k preserves the weight. For every pattern at modulus M this is equivalent to R dividing b^k.

Write R as a product of prime powers ℓ^v. The smallest base for k ≥ 1 digits is the product of ℓ^ceil(v/k). The smallest base for any finite number of digits is the product of the distinct primes ℓ. If R = 1 the list is constant, so zero digits suffice and we use base 2 by convention. Finite lists can appear to fit other bases simply because no two positions share the same digits.
