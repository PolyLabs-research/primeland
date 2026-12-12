# The common repeat for every odd modulus

**Computer-assisted proof draft · 12 December 2026.** This joins the [counting formula](../proof.md), the [large-modulus proof](../tightening.md) and an exhaustive finite check. It has not been externally peer reviewed or formally verified.

## Result and meaning

Take an odd modulus and a product remainder N coprime to it. Count the ordered pairs with that product at each midpoint, scan in order and delete zero counts. A width works if the resulting list, repeated indefinitely, always starts a new row at the same place in its pattern.

**Claim.** The smallest width working for every such N is exactly U from the [counting formula](../proof.md). This includes every starting point and every stride coprime to the modulus.

We prove a stronger statement. Prescribe at each prime whether N must be a square or a nonsquare. Keep each square prime power P in full and replace each nonsquare power by its prime q. Call the product of these components H, the effective modulus. **For every choice with at least one square component other than 3 or 9, some allowed N needs the full list over H.** Individual N can have shorter repeats. If there is no such component, all weights on the list are equal.

For example, at 105 with N square at 3 and 5 and nonsquare at 7, the list has 18 entries. At N = 31 the repeat is 6. At N = 19 the repeat is 18. The common width for all choices together is 144. No example of length 144 is needed.

## 1. Reduction

The [local count](../proof.md) gives A survivors at a square power and B = (q−1)/2 at a nonsquare prime. Their product L is the length over H. A nonsquare power above the first only repeats the raw block. A choice of local remainders combines by the Chinese remainder theorem and lifts to the original modulus. Hence full-length examples for all nonconstant choices force their least common multiple U to divide any common width. The counting proof already gives the reverse divisibility. For a coprime stride t, divide the midpoint and half-difference by t, replacing N by N/t².

We may also omit a nonsquare at 3. Its only surviving midpoint is zero modulo 3, of weight two. Reading x = 3j in order at the other components is equivalent to reading j with the product divided by 9. Given a witness on the remaining components, multiply its product by 9 there and take a nonsquare at 3. This preserves all statuses and the length, and doubles every positive weight. In what follows H and Q omit this optional nonsquare at 3. Write Q for the product of retained nonsquare primes, with Q = 1 for an all-square choice.

Mark the survivors with the fewest factors of two in their weight. At a square power, precisely the two roots of N have odd weight. At a nonsquare, every positive weight is two. Thus the number M of markers is the product of 2 for each square power and B for each nonsquare. Here M always counts markers. The marked positions are determined by the weight list, so a full-period binary list of marks suffices.

The [centred rank argument](../tightening.md) gives the claim at H ≥ 10¹⁰. The rest of this proof covers 1 ≤ H < 10¹⁰.

## 2. A test for an individual choice

Use the notation and estimates of [sections 2–5 of the centred proof](../tightening.md). Put

    W = log H,    G = W + 1 + Σ log(p)/(p−1),    v = L/M,
    b = 1/(d √(LM)),    gap = 1 − ∏ ρᵢ.

The sum uses distinct primes. The product in the gap runs over varying square components. For one varying component take the larger of this gap and its certified single-component bound. The number d is the product of the local lower bounds on the mean absolute marker coefficient. Write K for the product of κᵢ, equal to (p+1)/(2p) at a square prime, (p+1)/p at a higher square power and (q+3)/(2q) at a nonsquare.

For H ≥ 11, before imposing the large-H simplifications, the first bound in (2) and the bounds (3) and (5) of that proof give a sufficient test

    b [ (3/√2) G √(1−1/v)
        + min(4 W G (1−1/v), (π²/6) K max(1,v−1)) / √v ] < gap.       (1)

Indeed the left side bounds the expected combined errors divided by d. The expected signal divided by d is at least the right side. Strict inequality forces a nonzero first harmonic in survivor order for some allowed dilation. A shorter repeat would cancel that harmonic. The shifted frequency estimate needs (H−1)/2 ≥ 5. We send 5 and 7 straight to direct verification.

## 3. How the search covers the whole interval

Let bᵢ be the local contribution to b, and set tᵢ = bᵢ max(1,√κᵢ). We use three uniform bounds for local component size m.

    tᵢ ≤ 1,       tᵢ ≤ 6/√m,       gap ≥ 1/2 for nonconstant choices.

For the [small entries](../tightening_local.csv), [local.py](local.py) and [map.cpp](map.cpp) check these by rational and integer comparisons. Each varying component has ρ ≤ 0.70 and single-component gap at least 1/2 after taking the better bound. Two or more give at least 1−0.70². At 3 square we use d₃ = 1/2 exactly.

For the tails, a nonsquare has bᵢ ≤ √(24/(q+1)) by the [fourth moment](../rank.md). At a square power above the small table, dᵢ ≥ 3/5 and ρᵢ ≤ √(p/((p−1)A))/dᵢ by the [local estimates](../tightening.md). Here A ≥ m/5 for p ≥ 5 by the ordinary lifts, and A ≥ m/14 for p = 3 from the first totient term. The table includes 729, so the tail at 3 starts at 2,187. Hence ρᵢ < 1/2 there and throughout the other square tail starting at 600. Also tᵢ² ≤ (25/9)(14/2)(4/3)/m < 36/m. These inequalities cover components of arbitrarily large size.

Now W < 23.1 and G ≤ 1.1 W + 2 < 28 by the small-prime estimate in the centred proof. The linear term in brackets in (1) is below 60. Take the geometric mean of the two remainder bounds and use max(1,v−1) ≤ v. This gives less than 66√K, since 4 × 23.1 × 28 × 1.645 < 66². Therefore the left side is at most 126 ∏ tᵢ. A product strictly below 1/252 settles every nonconstant extension because each further tᵢ ≤ 1.

For a partial product bounded above by T, the next component need only satisfy

    m ≤ floor((6 × 252 × T)²).

Larger components would put the product strictly below 1/252. The initial ceiling is 2,286,144. Enumerate underlying primes in increasing order, allowing every square power within the ceiling and one nonsquare option except at 3. Also impose H ≤ 9,999,999,999. Unique prime factorisation gives each choice one path. **Passing the individual test never prunes extensions.** Only the size and product limits do that. A constant partial choice can still acquire a varying component later.

### Rounding and arithmetic

The proof uses [map.cpp](map.cpp), with assertions enabled. The [rational checker](../tightening.py) regenerates the input table. Its x column bounds m^(1/4) bᵢ. We divide by the fourth root with upward integer rounding. We round b, ρ, κ, t and their products up in units of 10⁻⁸ and the extra single-component gap down. The search consequently uses upper bounds on the error and a lower bound on the gap.

For log n, write n = 2ⁱ(1+x). Replace log 2 by 0.694, round x up to a multiple of 1/32 and use x−x²/2+x³/3. This polynomial increases and exceeds log(1+x) for x > 0 by differentiation. The code uses 2.122 and 1.645 as upper bounds on 3/√2 and π²/6. It also drops the factor 1−1/v from the grid remainder. Both terms in brackets are rounded up in units of 10⁻⁴. For √v−1/√v, subtract one unit less than the rounded-up reciprocal. Square roots use a floating starting guess corrected in both directions by exact integer comparisons. Equality at a test boundary always retains the case.

The main scale D is 10⁸. Lengths and marker counts are at most H, so their products with D are below 10¹⁸. The running K is checked at most 10, and its next multiplier is at most 4/3 rounded up. Local products at scale D thus fit unsigned 64-bit integers. Products involving the squared prefix bound, the scaled local square roots and the integral remainder use 128-bit intermediates where necessary. The bounds W < 24 and G < 30 on rounded values are asserted in the individual test. The two witness programs use the checked maximum H below 10⁹ and local sizes at most 2,286,144.

## 4. Checking the remaining lists

The search visited 238,272,333 nodes including the empty choice. It retained **316,563 choices at 123,925 distinct effective moduli**. Of these, 305,806 were mixed and 10,757 all-square. The largest H was 703,227,525. All had a full-period example.

![Direct checks by effective modulus, with the largest number between one hundred thousand and a million and most of the raw positions between ten and a hundred million](map.png)

The [size table](map.csv) counts each choice once. The sum of H is 1,343,494,399,921 raw positions. The first witness search can skip the raw scan when L and M are coprime. The separate replay scans all positions using blocks of 64.

**Construction.** Set N to 1 at square powers and to the least positive nonsquare at each nonsquare prime. If needed, multiply all these local remainders by 4, a unit square. [witness.cpp](witness.cpp) finds the live positions by testing whether x²−N is a square, including zero. It combines the local masks, removes empty positions in order and compares the resulting binary word with shifts L/r for all primes r dividing gcd(L,M). Indeed k identical blocks force k to divide both L and M, and taking any prime r dividing k also gives r identical blocks. Thus failure of all those equalities proves full period.

**Separate replay.** [replay.cpp](replay.cpp) builds the local weights by enumerating ordered pairs (a,N/a) and counting their midpoints. It records the ranks of markers among all survivors and checks the counts L and M. For every integer c > 1 dividing both counts, c copies would put each marker exactly L/c ranks before the marker M/c places further on, whenever both exist. It finds a mismatch for each c in every saved example.

**Retries.** Only eight binary words needed the second choice. [Direct full weights](retries.csv) show that five initial lists actually repeated early. In the other three the binary projection hid distinctions between weights. For example, at H = 77 with all components square and N = 1 the binary period is 12 and the weight period is 24. With N = 4 both periods are 24. Every mixed retry had Q = 7, at H = 77, 91 and 105. This is an observation about the finite catalogue.

**Additional diagnostic.** [audit.cpp](audit.cpp) reads the rational table separately, generates components by a largest-prime-factor sieve, orders them by decreasing tᵢ and relaxes the product threshold to 1/252.1. It uses floating-point arithmetic with the tighter expression (1). It visited 238,528,460 nodes. All 311,327 choices flagged by this calculation were present in the integer search. This cross-check shares the analytical estimates and is outside the proof.

Together the analytic tail, the search bounds and the verified examples give the stated claim. This determines the width needed to preserve known weights. It supplies no estimate of how well the weights locate an unknown factor.

## Reproduce

From the repository root, use Python 3.10 or later and g++ with C++17, 128-bit integers and OpenMP. Keep assertions enabled.

    python3 -B tightening.py
    OMP_NUM_THREADS=12 python3 -B closure/run.py
    sha256sum -c results.sha256

The [driver](run.py) builds in a temporary directory and checks the regenerated catalogue byte for byte. The [compressed catalogue](witnesses.txt.gz) has one space-separated row per choice in ascending (H,Q) order. Its columns are H, Q, retry (0 or 1), L and M. The uncompressed SHA-256 is `660706a78f7198cee5204f0e9f447e291fed488119d0f90b48c14f3f911f2f99`. The driver also runs [the eight full-weight checks](retries.py). To redraw the optional chart use `python3 -B closure/plot.py` with Matplotlib.
