# Can the product tell us when to search?

**12 December 2026 · PolyLabs Research**

The geometry gave a useful forecast for a group of products. It predicted **15,659 hits** in the six search windows and we observed **15,687** on 3,670,016 synthetic products. At 86 bits, searching 22% of the inputs retained 36% of the hits. Simply taking the largest products at that width retained almost exactly as many.

**Keep the existing solver unchanged.** At 86 bits we estimated a small benefit after cancelling shared work. Neither complete timing test demonstrated a speed advantage over both fixed choices. In the larger live test the product rule used **0.27% more CPU than always searching**.

![Forecast and observed counts by width, the size-only ranking at 86 bits, and complete and incremental CPU savings against both controls.](routing.png)

[Initial plan](plan.md) · [Derivation](mathematics.md) · [Main results](comparisons.csv) · [Live follow-up](repeat.md) · [Verification](reproduce.md)

## What could we know in advance?

The [preceding study](../handoff/README.md) found that even a small number of expensive misses could dominate total time. Here a hit means that the [shifted scanner](../decision/README.md) finds a proper divisor within its fixed budget. On a miss, FLINT, a maths library, finishes the factorisation. We tested whether to open those windows at all. Every route must return the complete, correct factorisation when timed in full.

Each input N is a product of two distinct primes, both exactly half the product's bit width. That property of the source matters. For example, if N reaches 95% of the upper end of its range, the ratio of the larger prime to the smaller one must be less than 1/0.95, or about 1.053. Each search window covers a narrow interval of ratios. The fraction of allowed space those intervals cover gives an estimate of the chance of a hit.

We calculated that fraction for 8,192 product-size bins at each width. We measured search, verification and direct factoring costs on a calibration sample. For each bin we asked whether the estimated chance of success justified the cost of the search. This gave a [fixed table](calibration.json) indexed by the leading 14 product bits. The leading bit is constant, so 13 bits select an entry. The decision uses no factor labels. Time spent looking up the entry, choosing and packing inputs, scanning and restoring results is charged.

## Coverage on ordinary prime pairs

We drew two cohorts of 262,144 products at each width after freezing the rule. These are ordinary same-width prime pairs conditioned on product width. No close pairs were deliberately inserted. To check what was lost by skipping searches, we also ran all windows on every case.

| Bits | Forecast hits | Actual hits | Inputs searched | Hits retained | Retained share |
|---:|---:|---:|---:|---:|---:|
| 72 | 9,105.1 | 9,105 | 100% | 9,105 | 100% |
| 80 | 2,280.7 | 2,284 | 100% | 2,284 | 100% |
| 82 | 1,611.3 | 1,624 | 100% | 1,624 | 100% |
| 84 | 1,143.6 | 1,159 | 94.98% | 1,127 | 97.24% |
| 86 | 806.5 | 784 | 22.01% | 283 | 36.10% |
| 88 | 569.3 | 595 | 6.84% | 98 | 16.47% |
| 96 | 142.6 | 136 | 1.04% | 15 | 11.03% |

At 86 bits, 283 of the 115,404 selected products yielded a hit, about **one in 408**. Using every product gave 784 hits, about **one in 669**. Selection improved the hit rate by a factor of 1.64 but lost 501 early recoveries. Even in the selected set 99.75% needed fallback. The close agreement of the pooled counts describes a frequency. It does not identify the successful products.

A later [size-only comparison](law.csv) took the highest product bins first, using the same number of searches and prorating the last bin. At 86 bits that gives about **282 hits** against the table's **283**. At 88 bits it gives 98 against 98 and at 96 bits 15 against 15. This comparison measures coverage after seeing the results. We did not time this alternative. A genuinely new signal would need to distinguish products **within** narrow size bands.

## What the timing tests say

The first analysis cancels the direct calls required by every route on shared misses. On every actual hit we timed both direct factorisation and checking the known divisor. This prices the early recoveries a route gives up. It also lets us compare the decision costs on millions of products without repeating the same expensive finishing work. [Accounting and intervals](reproduce.md)

Only **86 bits** cleared both fixed comparisons in both cohorts using the prespecified incremental test. The model had also chosen that width for the live test before seeing any evaluation inputs. Positive values below mean the table saved CPU. Units are **microseconds per product**. Brackets give 95% intervals, adjusted within each experiment except the first live run.

| Comparison at 86 bits | Products | Against direct FLINT | Against always scanning |
|---|---:|---:|---:|
| Shared work cancelled | 524,288 | +0.306 [0.116, 0.503] | +1.126 [0.860, 1.379] |
| [First complete timing](complete.csv) | 8,192 | −13.07 [−26.07, −0.94] | −10.09 [−22.54, 1.44] |
| [Larger complete timing](confirmation.csv) | 131,072 | −5.11 [−10.52, 0.38] | −5.85 [−9.69, −2.13] |

The initial estimate of 0.306 µs was about **0.014%** of a complete direct call. Generating the calibration data, measuring prices and building the table at 86 bits took about 1.08 CPU seconds, excluding shared compiler and engine setup. Even if the estimated saving held, recovering this cost would take about 3.53 million inputs. We have no observed live break-even point.

We ran the [larger comparison](repeat.md) because the first complete timings went in the opposite direction. It included two copies of the identical direct route. Their mean times differed by 4.18 µs per product, with an adjusted interval for the signed difference of −10.71 to +1.78 µs. Averaging the two direct controls gave 2,164.04 µs. Always searching took 2,163.30 µs and selecting took 2,169.15 µs. The two direct controls show that small timing differences are hard to resolve here. They cannot explain away the measured loss against always searching.

For the same 131,072 products, cancelling common work again gave a much smaller estimated advantage, +0.169 µs against direct FLINT with a descriptive interval from −0.016 to +0.353 µs. Timing components separately leaves out variation and possible interactions in the whole call. Both complete measurements count against adopting the rule.

## How coverage changes with width

The earlier factor-spacing model suggested that adding four bits roughly halves first-window coverage. After the trial we [integrated the six scheduled windows](mathematics.md). For these schedules the leading smooth estimate is about **4,573 × 2^(−B/4)** for a product of B bits. The coefficient comes from the window lengths and the permitted ratios. It was calculated without fitting the hit counts.

| Window centre | First hits in the main trial |
|---|---:|
| 1 to 1 | 8,826 |
| 5 to 3 | 179 |
| 7 to 5 | 2,357 |
| 5 to 4 | 1,833 |
| 6 to 5 | 1,174 |
| 9 to 7 | 1,318 |

The five unequal ratios supplied **43.7%** of the hits. [Per-width records](contributions.csv) separate the contribution of each ratio from the number retained by the table. The leading expression is a prediction for a continuous reference population. The actual trial used a finer per-product forecast. Neither calculation establishes a universal law for prime pairs.

## What to test next

Use the forecast as a baseline for groups. To test for information beyond size, match products on width, fine product bin and schedule, then compare hit rates using only cheap information available at entry. A useful result would predict which members of a matched group hit on a new cohort, then beat both fixed choices in complete timings after charging for the extra feature. All results here are specific to generated inputs and one Ryzen AI Max+ 395. The original solver was left unchanged.
