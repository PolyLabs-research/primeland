# Mixed remainders and the full repeat formula

**Theorem.** For M = 3^a · 5^b · 7^c · 11^d with nonnegative integer exponents and M > 1, the smallest common repeat R(M) equals the [predicted bound U(M)](proof.md). There is no limit on the exponents. This is a proof with a finite computation.

**General reduction.** Fix any finite set of odd primes. The conjecture for *all* exponents on those primes reduces to finitely many cases. The number of cases depends on the primes. The later [general proof draft](closure/README.md) addresses arbitrary primes.

The [extension through 13](overlap.md) handles shared factors in the nonsquare counts and groups components to reduce the finite work.

## 1. The circle test for any number of repetitions

Fix which components see the product N as a square and which see it as a nonsquare. Use the effective raw modulus, replacing each nonsquare prime power q^e by q. The extra powers only repeat the raw block, since the weight there depends on x modulo q. Assume at least one square component has varying weights. Write L for the product of the local survivor counts for this choice.

Use the circle from the [square argument](square-case.md). For each square component P choose the local scaling a with 2a ≡ 1 modulo P. For a nonsquare component q take any nonsquare product and allow any nonzero local scaling. These choices are independent. Scaling the positions by a unit multiplies the local product by the square of that unit, including the coordinate conversion factor from the Chinese remainder theorem. The square status is preserved.

Mark the survivors whose weights have the smallest exponent of 2. Every nonsquare component contributes weight two. At a square component, exactly its two roots have odd weight. Thus a marker is a choice of a root at each square component and any survivor at each nonsquare component. The magnitude C of the mean unit vector at the marked positions factors into the local magnitudes.

At a square component the magnitude is cos(π/P). At a nonsquare prime q there are B = (q−1)/2 survivors. Average the squared magnitude over the q−1 nonzero scalings. Diagonal terms in the squared sum contribute one and each unequal pair contributes −1/(q−1) on average, since its scaled difference runs over all nonzero residues. The result is

    (q−B)/(B(q−1)) = (q+1)/(q−1)².

Choose one scaling at least as good as that average at each nonsquare component. Then

    C ≥ ∏ cos(π/P) × ∏ √(q+1)/(q−1),

where the first product runs over square components and the second over nonsquare primes.

Suppose a local square component has the following bound D. Every circular interval of length b contains a proportion of local survivors differing from b by at most D. By fixing the other components and averaging translated copies, this also holds globally. Use half-open arcs and sort the global points as 0 ≤ t₀ < … < t_{L−1} < 1. For i < j,

    |(tⱼ − j/L) − (tᵢ − i/L)| ≤ D,

because the arc from tᵢ inclusive to tⱼ exclusive contains j−i points. Thus after a common rotation, every tᵢ is within D/2 turns of its equally spaced position i/L. Each unit vector changes by at most πD.

If the weights repeat k > 1 times, marker indices repeat k times too. On the equally spaced circle each group of k copies sums to zero, by the geometric series. This would imply C ≤ πD. Consequently **C > πD forces the full period L**. This works for odd as well as even k.

## 2. Why finitely many powers suffice

For a square component P = p^e with A survivors, use the grid count from the square proof,

    J = (p−3)/2 + (p−1) floor((e−1)/2) + 2.

Each grid contributes an error at most one in the count on an arc. Therefore D ≤ J/A. For fixed p the numerator grows at most linearly and A grows exponentially. At p = 3 use A ≥ 2·3^(e−3) for e ≥ 3. The lower bound for C stays positive for a fixed set of primes since cos(π/P) ≥ cos(π/p).

The threshold can be made permanent. For A ≥ 4 and J ≥ 3, the [local formula](proof.md) gives A at the next power at least p(A−2)+2, while J increases by at most p−1. The first ratio is at least 1+(p−1)/2, the second at most 1+(p−1)/3. Hence J/A decreases from there onwards.

For any fixed choice of square and nonsquare components, sufficiently high powers on **any one square component** therefore force the full period for a suitable N. If all square powers are below their thresholds, only finitely many effective moduli remain. Nonsquare exponents do not affect those lists. Each remaining case can in principle be decided by enumerating every invertible N of that choice.

To decide the common repeat for all exponents on a fixed set of primes, take the largest needed threshold at each prime over the finitely many choices, above the exceptions 3 and 9. Specify which powers are high and the exact values of the low ones. Choices with a high square component contribute their full lengths. All other choices contribute constants independent of the high exponents. The only primes ℓ needing a comparison divide one of the finitely many constant predicted lengths. A choice using only low square powers has the **same** high-component factor ∏ B for every such choice. For a high component with ℓ dividing B, its A is coprime to ℓ. For one with ℓ not dividing B, switching that component from B to A never decreases the ℓ exponent, giving a full choice. Thus a possible shortfall needs ℓ to divide every high B. In that case every high A has ℓ exponent zero, and all relevant exponents in the comparison are fixed. When no components are high the comparison is finite directly. This proves the reduction.

One immediate consequence is that for any fixed odd n coprime to 3, R(3^a n) = U(3^a n) for all sufficiently large a. The component 3^a can always be chosen square when maximising any prime exponent because its B is one.

## 3. Completing the family through 11

The B counts at 3, 5, 7 and 11 are 1, 2, 3 and 5. The three nontrivial counts are pairwise coprime. A component 3 or 9 has constant surviving weight and can be set aside as in the basic bound. With zero or one varying component the basic proof applies.

With at least two varying components the gcd in the bound is one. The [square theorem](square-case.md) supplies the product of all A counts. For each present q among 5, 7 and 11, take only q nonsquare and all the other components square. If this list has its full effective period, it replaces A at q by B at q. Since these two counts are coprime, this supplies the full extra prime factor B at q in the least common multiple. Hence these choices suffice for equality.

The [finite checker](mixed_check.py) treats each q separately. At a candidate square component P it uses cos(π/P) and lower bounds the other square factors by cos(π/p) at the underlying primes, even inserting absent primes to be conservative. It uses the rational cosine bound from the square proof, the upper bound 22/7 for π and squares both positive sides of the comparison. The grid inequality applies from the powers in the following table onwards.

| Nonsquare q | At 3 | At 5 | At 7 | At 11 |
|---:|---:|---:|---:|---:|
| 5 | 729 | — | 2,401 | 1,331 |
| 7 | 729 | 625 | — | 1,331 |
| 11 | 2,187 | 625 | 2,401 | — |

Below those cutoffs the checker first uses the exact local discrepancy. For A local points tᵢ in increasing order this is the range of tᵢ−i/A plus 1/A, since the empirical count minus arc length has slope −1 and jumps of 1/A. The remaining powers, with 1 meaning that the prime is absent, are as follows.

| q | Powers of 3 | Powers of 5 | Powers of 7 | Powers of 11 |
|---:|---|---|---|---|
| 5 | 1, 3, 9, 27, 81 | — | 1, 7, 49 | 1, 11, 121 |
| 7 | 1, 3, 9, 27, 81, 243 | 1, 5, 25, 125 | — | 1, 11, 121 |
| 11 | 1, 3, 9, 27, 81, 243 | 1, 5, 25, 125 | 1, 7, 49 | — |

Each row excludes three combinations with no varying square component. This leaves 42 + 69 + 69 = **180 cases**. The checker constructs the sorted positions by combining local lists and finds a [full-length witness](mixed_examples.csv) in each. The [independent audit](mixed_audit.py) scans 93,055,678 raw positions using square counts at the full modulus and a different shortest-period test. It checks the square status and length of every witness. Run both scripts with assertions enabled.

At 105 this recovers periods 24, 16 and 18. At 1,155 it recovers 144, 96, 108 and 120. The conclusion covers all powers of those primes, including moduli much larger than any of the finite examples.
