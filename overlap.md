# What changes when we add 13?

**Theorem.** Let M > 1 be any product of powers of 3, 5, 7, 11 and 13, with any of the primes allowed to be absent. For invertible product remainders the smallest common repeat R(M) equals the [counting bound U(M)](proof.md). The exponents are unrestricted. The argument uses a finite computation.

We prove a stronger statement for this family. Prescribe, at each prime dividing M, whether the product is a square or a nonsquare modulo that prime. For every such choice with varying weights, **some product remainder has shortest period equal to the whole effective list**. The effective list uses just q positions before filtering at a nonsquare prime q, even if a higher power divides M. Higher powers there only duplicate the list. Constant lists have period one.

## Why single changes miss a factor of six

For M = 15,015 the possible numbers of surviving positions at each prime are as follows.

| Prime | Square count A | Nonsquare count B |
|---:|---:|---:|
| 3 | 2 | 1 |
| 5 | 3 | 2 |
| 7 | 4 | 3 |
| 11 | 6 | 5 |
| 13 | 7 | 6 |

Start with a product that is a square at every prime. Change one prime at a time to a nonsquare and take the least common multiple of the periods. Even reaching the full length each time gives only 30,240. Here are explicit product remainders, verified by the [audit](overlap_audit.py). Each row starts from the all-square choice and changes exactly the primes shown.

| Nonsquare at | N modulo 15,015 | Shortest period | Running common repeat |
|:---|---:|---:|---:|
| None | 1 | 1,008 | 1,008 |
| 5 | 6,007 | 672 | 2,016 |
| 7 | 6,436 | 756 | 6,048 |
| 11 | 1,366 | 840 | 30,240 |
| 13 | 6,931 | 864 | 30,240 |
| 5 and 13 | 12,937 | 576 | 60,480 |
| 7 and 13 | 13,366 | 648 | **181,440** |

The count at 13 is six, so it supplies both a factor of two and a factor of three. To obtain the highest power of two, take the nonsquare counts at 5 and 13 together. The period 576 contains 2⁶. For the highest power of three, take 7 and 13 together. The period 648 contains 3⁴. No individual pattern needs 181,440 positions. That width works for all of them.

### A general rule for choosing the tests

Set aside a component 3 or 9 as in the [bound](proof.md), taking it square whenever there is another varying component. Start with the all-square choice. For each distinct prime ℓ dividing any remaining B, take nonsquares **simultaneously at all components whose B is divisible by ℓ** and squares elsewhere. If this would leave no varying square component, switch one of those choices back to square where B contains the smallest power of ℓ.

This maximises the exponent of ℓ in a nonconstant list length. The reason is that A and B at the same component are coprime, so switching to B gains the whole exponent of ℓ there. When every B contains ℓ, requiring one varying square incurs exactly the loss encoded by the greatest common divisor in the bound. For instance at 65 the two B counts are 2 and 6. Taking both would give a constant list. The bound divides out gcd(2,6) = 2, giving 126.

Thus one all-square test plus at most one choice per distinct prime dividing the B counts suffices **if** the required lengths are attained. This selection rule holds for arbitrary odd moduli. Proving attainment is the part that still needs work outside the families covered here.

## Proof for all powers through 13

We use the [circle test and the bound for high powers](mixed-case.md). A nonsquare at 3 can be omitted. It allows exactly x = 0 modulo 3 with weight two. Reading x = 3j in the other components gives their usual consecutive scan after dividing the product by 9, a bijection preserving their square status. The factor of two in every weight leaves periods unchanged. If no components remain the list is constant.

The [square proof](square-case.md) covers the case where no nonsquare primes remain. Otherwise let Q be the nonempty set of nonsquare primes among 5, 7, 11 and 13. There are 15 such sets. Write S for the remaining square prime powers. If S contains nothing except possibly 3 or 9, every weight is the same. For every other choice we proceed as follows.

### 1. Bound the high powers

Mark the entries where the weight contains the fewest factors of two. The circle argument permits independent local scalings such that the magnitude C of the mean vector of those markers satisfies

    C² ≥ ∏ cos²(π/P) × ∏ (q+1)/(q−1)²,    P in S and q in Q.

For any square component, let D bound the discrepancy, meaning the largest difference between the share of survivors on a circular interval and its length in turns. If πD < C the list cannot repeat early. Indeed an early repeat would place the markers in cancelling groups on the equally spaced circle. Moving them to their raw positions after a common rotation changes their mean vector by at most πD.

For each q in Q only its first power matters. For each remaining prime p and P = p^e, bound D by J/A using the number of equally spaced grids J from the mixed proof. In the lower bound for C use the underlying primes for all other possible square powers, even if absent. This is conservative because cos(π/P) increases with P. Once the inequality holds with A ≥ 4 and J ≥ 3 it continues to hold for every higher exponent by the monotonicity proved there.

The [threshold table](overlap_limits.csv) records a sufficient power for each p, with zero marking a nonsquare. The first column encodes Q by multiplying its primes. For example 65 means 5 and 13. The table and all subsequent comparisons use fractions, the degree-six lower cosine bound from the square proof, and 22/7 as an upper bound on π.

### 2. Combine square components before testing the remaining cases

Below the thresholds, the [generator](overlap.py) enumerates every combination of lower powers, including omissions. A useful improvement is to measure the discrepancy of a **group of components together**. This can give a tighter bound than any single component.

For a group with product G, form its circular positions by adding x/P for each component P, where x runs over its local survivors for product 1 scaled by the inverse of 2 modulo P. Other components translate this group around the circle. Averaging the translated copies preserves its discrepancy bound. This also holds when the other components include nonsquares, so their scalings can still be chosen to obtain the stated lower bound for C.

For sorted positions tᵢ, starting with i = 0, and count K, the exact discrepancy is the range of tᵢ−i/K plus 1/K. This follows by taking the extremes of the empirical cumulative count minus position, immediately before and after its jumps. Try groups of one, two and three square components in order. If none suffices, construct an explicit product and check its shortest period.

| First successful check | Cases |
|:---|---:|
| One square component | 1,051 |
| Two together | 534 |
| Three together | 68 |
| Direct example | 396 |
| **Total** | **2,049** |

### 3. Verify every case independently

The [case table](overlap_cases.csv) gives the effective modulus, product of the nonsquare primes, and either the group product G or an explicit product remainder and shortest period. The [audit](overlap_audit.py) verifies every threshold by the local count formula, reconstructs the required finite set and checks that each case occurs exactly once.

For group entries it uses the local group modulus directly. Take the product remainder equal to the square of the sum of (G/P)/2 modulo G, with division by two interpreted modulo G. Reducing the sum at P gives exactly the specified scaling of the local root. A direct scan then measures the discrepancy without sorting combinations of lists.

For the 396 direct examples the generator combines local lists and tests periods with a prefix function. The audit counts square roots at the full effective modulus and tests periods by successive prime divisors of the length. It scanned **134,112,670 raw positions**. Each example had its prescribed square status, the predicted length and no shorter period.

Consequently every nonconstant choice admits a full-length list. Taking their least common multiple proves the theorem.

## How often does a shorter repeat occur?

This is a separate measurement. We [counted every invertible product remainder](overlap_census.csv) at both original maps, checking the lists by square counts and ordered pairs independently.

| M | All remainders tested | Constant lists | Nonconstant lists | Full length among nonconstant lists |
|---:|---:|---:|---:|---:|
| 1,155 | 480 | 60 | 420 | 418 |
| 15,015 | 5,760 | 360 | 5,400 | 5,400 |

At 1,155 the two exceptions have 36 entries. Remainder 962 repeats every 18 positions and 1,112 every 12. Each has twelve invertible extensions when 13 is added. All 24 extensions use their entire lists. The example below splits each list into three equal rows, revealing the old repetition and its disappearance. The period tests also check every other possible shorter repeat.

![For product 1,112 at modulus 1,155 all three rows match. Two extensions modulo 15,015 give distinct rows and full periods of 216 and 252.](overlap.png)

The theorem guarantees at least one full-length example per nonconstant choice. The stronger observation that **every** nonconstant list reaches full length at 15,015 is specific to that census. The [follow-up study](symmetry.md) tests other prime sets and derives conditions under which early repeats become rare.
