# Can an individual product choose a faster grid?

**12 December 2026 · PolyLabs Research**

Keep the last two filter primes fixed for this workload. Choosing them from the product cut the number of full square tests, but cost more time than it saved. Adding the [interaction estimate](../interaction/README.md) to the simpler density rule gave no repeatable improvement.

The useful change was **how the fixed filters advance**. Two shifts and a bitwise OR give exactly the next 64 decisions. The first-window scanner used 46–51% less CPU. A separate check in the earlier multi-window solver saved **9.35% of complete CPU time at 40 bits and 15.45% at 48 bits**. All successful searches stopped in exactly the same places.

![Complete CPU time saved by product-based selection and by shifting the existing masks. Both selection rules were slower. The fixed shift update saved time in both tested solvers.](decision.png)

[Initial plan](plan.md) · [Decision tables](fitted.json) · [Follow-up](follow.md) · [Results with intervals](scores.csv) · [Reproduction](reproduce.md)

## One decision with a measurable cost

We drew distinct pairs of 20-bit primes giving 40-bit products, and of 24-bit primes giving 48-bit products. At each width 65,536 products were used to fit decisions. Two separate pools of primes supplied 32,768 test products each. Only the product went to the scanner. The generating factors were reserved for verification.

For a product $N=ab$ of two odd primes, the midpoint $m=(a+b)/2$ satisfies $m^2-N=((a-b)/2)^2$. Start at the first integer at least $\sqrt N$ with the required parity, odd when $N$ leaves 1 modulo 4 and even otherwise. Search 12,032 positions two apart, stopping on the first exact square. On a miss, pass the product to FLINT. On a hit, verify both factors. This first experiment isolates the first equal-ratio window. The earlier multi-window schedule is tested separately below.

A mask is a row of bits indicating which positions can give squares modulo a chosen number. Keep the masks for 64, 9, 5, 7, 11, 13, 17 and 19. Use two more primes from 23, 29, 31, 37, 41, 43, 47 and 53. An assignment is one of 28 grids. The fixed choice is 23 and 29. Every choice preserves the true midpoint, so no choice can improve the number of products in range. The question is whether it saves work before the stop.

## The interaction has a different job from density

At each optional prime $r$ let $s_r=1$ when the input is a square and $-1$ otherwise. The passing fraction is $(r+s_r)/(2r)$. One way to see this is to count solutions of $(x-y)(x+y)=N$ modulo $r$. There are $r-1$ solutions, and $1+s_r$ have $y=0$. Pairing the rest by the sign of $y$ gives $(r+s_r)/2$ distinct positions. Stepping by two visits each position once per cycle.

For two primes the product of their fractions is the **exact density** over a full joint period by the Chinese remainder theorem. It also gives the expected passing fraction at any fixed position if the starting phase is uniform and independent. The actual start is tied to the product and a hit ends the search early. That leaves room for the experiment to differ from the simple prediction.

The earlier interaction $I$ describes a joint effect in **squared errors of predicted variance**, averaged over input groups. It cancels out of the exact full-period density. We tested whether it nevertheless helped with the actual finite prefix by minimising

$$
\frac{(p+s_p)(q+s_q)}{4pq}+\beta\,s_p s_q I(p,q).
$$

We used the earlier 80% squared-weight estimate for $I$ and also repeated the fit using its exact value. The coefficient was fitted separately at each width, allowing zero and either sign. It minimised the actual number of full square tests on the training pool. Each combination of the eight signs gives one lookup-table entry, so the per-product decision needs no online calculation of $I$. A more flexible comparison learnt the cheapest grid directly for each of the 256 sign patterns. A separate control applied all eight optional masks, relaxing the two-mask budget.

## What happened on the held-out products?

| Choice | 40-bit tests | 48-bit tests | 40-bit complete CPU | 48-bit complete CPU |
|---|---:|---:|---:|---:|
| Fixed 23 and 29 | 147,947 | 267,348 | 0.901 µs | 12.393 µs |
| Density | 142,242 | 251,680 | 0.937 µs | 12.496 µs |
| Density plus estimated interaction | 142,251 | 251,720 | 0.943 µs | 12.497 µs |
| Density plus exact interaction | 142,212 | 251,679 | 0.937 µs | 12.501 µs |
| Learnt separately by sign pattern | 144,485 | 253,840 | 0.993 µs | 12.665 µs |
| All eight optional masks | 62,154 | 25,635 | 0.899 µs | 12.427 µs |

Each count includes any successful test. Each CPU entry is per product, including the choice, search, answer checks and fallback. The window found 61,046 of 65,536 products at 40 bits and 22,041 at 48 bits, identically on every route. Timings use reusable tables. One-off costs are given below.

* Density saved 3.86% and 5.86% of tests versus fixed. Complete CPU **rose** by 3.95% and 0.83%.
* The estimated interaction changed the density decision on 26,324 products at 40 bits and 1,582 at 48 bits. It saved 93 and 54 tests in cohort A, then added 102 and 94 in cohort B. The paired 95% intervals on tests saved relative to density were −0.25% to +0.24% and −0.07% to +0.04%. The primary recommendation criteria failed.
* Even exact interaction saved only 30 and 1 tests overall relative to density. The learnt table by sign pattern did worse than density at both widths. These results concern these particular features and decision rules.
* Applying all eight masks cut tests by 58.0% and 90.4%. It saved 0.18% of complete CPU at 40 bits and cost 0.27% at 48 bits. The scanner pays for producing and combining masks, and the fallback dominates many 48-bit calls.
* In hindsight the best pair on each input would have needed 83,043 and 115,295 tests. That choice uses the outcome of the search. It shows room to reduce counts but gives no corresponding timing guarantee.

The [one-off measurements](setup.json) were 2.41 ms to build the common mask bank and 6.21 ms to calculate both interaction features for the 28 pairs together. The latter alone comes to about 95 ns per product if charged to one group of 65,536. Auditing the training cases and fitting all policies together took another 36.11 ms at 40 bits and 63.80 ms at 48 bits, excluding input generation. The fixed route requires neither training nor interaction features. The adaptive choice already lost with those one-off charges excluded.

## A different way to advance a mask

For an odd period $r<64$, let the unsigned word $w$ hold the decisions for 64 consecutive candidate indices, with the earliest at bit zero. Write $k=64\bmod r$. The next word is exactly

    (w >> k) | (w << (r - k))

To prove it, bit $i$ needs the old periodic sequence at $i+64$. The right shift supplies bit $i+k$ whenever that index is below 64. The left shift supplies $i+k-r$ whenever it is nonnegative. Both indices agree modulo $r$ with the one needed. The valid ranges overlap since $r<64$. Both shifts agree wherever they overlap. For the common even modulus 64 the word already repeats unchanged. The single-word update does not cover longer periods such as 81 or 143.

[The implementation](shift.cpp) checked the update on all 13,343 target and starting residue combinations across the 15 odd masks. A later pass used an independent [Python integer mask reconstruction](verify.py) to check every one of the 262,144 test products across both trials, including the counterfactual counts for all 28 grids.

## Timed on new pairs

We drew another 65,536 products at each width from the same two test prime pools, excluding all previous pairs. On these fresh pairs the interaction rule again needed more square tests than density, by 545 and 6. The main follow-up measured the cost of changing and advancing the masks. Times below are nanoseconds per product.

| Scanner path | 40 bits | 48 bits |
|---|---:|---:|
| Original fixed filters | 279.3 | 678.6 |
| Selector with constant answer | 284.1 | 683.5 |
| Density selector | 326.9 | 782.0 |
| Density choice supplied for free | 319.2 | 774.3 |
| Shift just the final two fixed masks | 241.7 | 575.7 |
| Shift all odd masks, fixed choice | **151.2** | **333.9** |
| Shift all odd masks, density | 168.9 | 379.8 |
| Shift all odd masks, interaction | 168.9 | 379.7 |

Supplying the pair index for free still left a penalty of about 14% against fixed in the original implementation. The comparison includes dispatch, different code paths and table access. It does not establish which hardware effect dominates. The shared shift loop also favoured the fixed pair.

| Complete pipeline | Original fixed | Shifted fixed | CPU saved | Adjusted 95% interval |
|---|---:|---:|---:|---:|
| 40 bits | 0.905 µs | 0.777 µs | 14.15% | 13.93% to 14.38% |
| 48 bits | 12.401 µs | 12.057 µs | 2.78% | 2.75% to 2.81% |

We repeated both trials with the same inputs on a second physical core of the same AMD Ryzen AI Max+ 395. The [second run](replica-scores.csv) found **14.02%** and **2.79%** complete savings for the shifted fixed masks. Choosing by estimated interaction cost 4.70% and 0.84% against the original fixed filters. This checks timing sensitivity within one processor. It gives no extra independent products.

## Does the change transfer to the earlier solver?

We compiled temporary variants of the earlier GMP multi-window solver. All variants kept its schedules, input handling, square tests, output checks and FLINT fallback. We ran its standard modulo-9 path. We left its separate modulo-81 option unchanged. On each width we used the earlier archive's 12,288 ordinary products. All factors, window and phase identifiers, stopping offsets, prefix visits, prefix tests and total visits agreed.

| Complete CPU per input | 40 bits | 48 bits |
|---|---:|---:|
| Earlier implementation | 1.773 µs | 6.334 µs |
| Shift the short masks and keep the compressed 11 × 13 lookup | **1.607 µs** | **5.355 µs** |
| Split 11 and 13 and shift them separately as well | 1.621 µs | 5.465 µs |

Keeping the compressed lookup saved **9.35%** and **15.45%** of complete CPU time. The exploratory block intervals adjusted over four complete comparisons were 9.01–9.68% and 15.11–15.79%. The two pipelines have different schedules, wrappers, inputs and fallback rates. Only compare times within each experiment. The [transfer harness](legacy.py) needs the separate earlier source archive. The [paired observations](legacy.csv) and [interval calculation](transfer.py) are included here.

**Recommendation.** Keep the fixed grid and advance its short masks by shifts. In the earlier solver keep the compressed 143 lookup. Next, measure the same change at widths with different fallback rates and on another processor. These small generated products give no evidence of improved search reach, gains on large inputs or a change in the mathematical difficulty of finding the factors.
