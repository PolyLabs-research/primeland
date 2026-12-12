# How far do faster masks help?

**12 December 2026 · PolyLabs Research**

Shifting the short masks saved the most complete CPU time on ordinary products around **46–48 bits**, about **16%**. The gain from changing the scan was still clear at 64 bits. From 68 bits up, none of the adjusted intervals on ordinary products excluded zero. We found exactly the same factors in the same places with both scanners.

What matters is how much of the total time the scan occupies. At **128 bits** the new scan cost 22.56% less on ordinary pairs, but all 256 ordinary products went to the fallback. On a separate sample deliberately chosen to finish in the first window, the complete saving was **6.02%**. Just **one ordinary pair per 512 products** reduced that saving to **0.62%**.

![Scan and complete CPU savings across 25 widths. Two smaller plots show forecasts and measured savings as ordinary pairs replace close ones at 80 and 128 bits.](handoff.png)

[Save the offline explorer](rare-misses.html) · [First trial](plan.md) · [Follow-up plan](sparse.md) · [All widths](summary.csv) · [Rare misses](sparse-results.csv) · [Reproduction](reproduce.md)

## What changed

The solver looks for an exact square in six short searches, called windows. Each mask marks which positions could give a square after taking a remainder. In the [previous study](../decision/README.md) we found that for a short odd period, two shifts and a bitwise OR give the next 64 decisions exactly. We used that update everywhere it applied and kept the compressed lookup for the joint period of 11 and 13. The search budget, order, exact tests and stopping rules were fixed. The original implementation stayed untouched. We used temporary builds of both versions.

A hit sends the recovered divisor and its partner for checking. A miss hands the whole product to FLINT, a maths library, for factorisation. **Complete CPU** includes both possible outcomes, input conversion and the choice of search plan. We also timed FLINT alone on the ordinary draws. All comparisons use the same products within a block and exclude building reusable tables.

## Ordinary pairs

The two primes were drawn independently at half the product width, rejecting equal primes, products of the wrong width and repeated products. Here are selected rows from [all 25 widths](summary.csv). Each percentage compares with the original solver except the last column, which compares the whole updated solver with direct FLINT. Negative numbers mean higher CPU cost.

| Bits | Products | Fallback | Scan saved | Complete saved | Adjusted 95% interval | Saved vs direct FLINT |
|---:|---:|---:|---:|---:|---:|---:|
| 24 | 8,192 | 0% | −0.19% | −0.07% | −0.82 to 0.67% | −48.75% |
| 32 | 8,192 | 0% | 1.77% | 0.82% | 0.19 to 1.44% | 33.36% |
| 40 | 8,192 | 0.96% | 17.28% | 9.52% | 8.20 to 10.73% | 75.36% |
| 46 | 8,192 | 11.67% | 32.41% | **15.84%** | 15.38 to 16.34% | 71.65% |
| 48 | 8,192 | 16.25% | 34.91% | **15.54%** | 15.05 to 16.03% | 69.85% |
| 52 | 8,192 | 49.71% | 38.04% | 7.40% | 7.15 to 7.64% | 41.89% |
| 56 | 8,192 | 73.52% | 39.26% | 3.49% | 3.19 to 3.75% | 22.00% |
| 60 | 8,192 | 86.58% | 39.23% | 1.83% | 1.41 to 2.22% | 11.29% |
| 62 | 1,536 | 89.32% | 38.30% | 1.22% | 0.996 to 1.475% | 8.82% |
| 64 | 4,096 | 93.65% | 38.60% | 0.82% | 0.45 to 1.23% | 5.33% |
| 72 | 1,536 | 98.18% | 38.00% | 0.30% | −0.25 to 0.91% | 1.93% |
| 80 | 1,536 | 99.61% | 32.10% | 0.10% | −0.27 to 0.48% | 0.25% |
| 96 | 1,024 | 100% | 31.83% | 0.70% | −0.56 to 2.79% | −0.28% |
| 128 | 256 | 100% | 22.56% | 0.73% | −0.52 to 1.93% | 0.06% |

* **Shifting the masks** cleared the preselected 1% complete saving throughout the tested widths from 36 through 60 bits, using the entire adjusted interval. At 62 bits the lower end narrowly missed 1%. The two highest estimates overlap, so we would treat 46–48 as a region of interest.
* **Running the whole solver** beat direct FLINT at every tested width from 32 through 72 bits using a separate family of adjusted intervals. Direct FLINT won at 24 and 28 bits. From 76 bits upwards the comparisons were inconclusive. This comparison includes the value of finding a divisor before fallback, as well as the shift update.

## Why the gain recedes

Suppose the two scan times are S and T and both pay the same finishing cost F. The complete saving as a fraction of the original time is

    (S − T) / (S + F) = S / (S + F) × (1 − T / S).

The right side separates the share of time spent scanning from the fraction of scan time saved. For this diagnostic we estimated F by averaging the two measured times after the scan. The main table above uses the actual complete times, with neither finish replaced.

At 46 bits we saved 0.84 µs of scanning against 5.27 µs of complete work. At 128 bits we saved a larger **2.57 µs** against roughly **19,500 µs**. That predicts just **0.013%** complete savings if finishing costs stay equal. The directly timed 0.73% at 128 bits is much larger than the entire cost of the original scan. It illustrates the timing variability of finishing the work. Its interval includes zero.

## Can we predict a mixed workload?

At six widths we also generated close pairs whose midpoint falls inside the first window. We mixed the mean times for the two sources in proportion to their shares, then calculated the saving. Averaging percentage savings would give the expensive ordinary inputs too little weight.

We first held out blocks containing seven close pairs for each ordinary draw. [All six forecasts and errors](mixtures.csv) include two calculations, one from the raw complete times and one holding finishing cost equal. The model is approximate. For example, at 56 bits it predicted a 5.21% saving with equal finishing cost and we observed 5.72% on that basis. The diagnostic 95% interval for the difference was 0.21 to 0.83 percentage points. At 128 bits the prediction and observation on that basis were both 0.022% to three decimal places.

For a 1% saving the model suggested a fallback rate around **1.04% at 80 bits** and **0.105% at 128 bits** for these specific mixtures. We chose these widths for a second trial, fixed the forecasts, and drew new products. We replaced a few close pairs with ordinary ones in blocks of 192 or 2,048 products. At each width 192 blocks were reused across the four mixes. We never forced an ordinary pair to miss.

| Bits | Ordinary pairs | Actual fallback | Forecast | Measured complete saving | Adjusted 95% interval |
|---:|---:|---:|---:|---:|---:|
| 80 | None | 0% | 8.99% | 8.73% | 8.28 to 9.10% |
| 80 | 1 in 192 | 0.515% | 1.75% | 1.94% | 1.32 to 2.56% |
| 80 | 1 in 96 | 1.036% | 1.00% | 1.13% | 0.71 to 1.57% |
| 80 | 1 in 48 | 2.078% | 0.57% | 0.59% | 0.14 to 1.04% |
| 128 | None | 0% | 5.29% | **6.02%** | 5.85 to 6.18% |
| 128 | 1 in 2,048 | 0.049% | 1.76% | **1.91%** | 1.73 to 2.09% |
| 128 | 1 in 1,024 | 0.098% | 1.06% | **1.20%** | 1.02 to 1.37% |
| 128 | 1 in 512 | 0.195% | 0.59% | **0.62%** | 0.46 to 0.77% |

The 128-bit measurements put the change across 1% between the last two tested mixes. At 80 bits even the four-replacement interval reaches 1.04%, so the direct timings leave the precise crossing open. The 128-bit all-close prediction was low. That first estimate had only 256 close inputs. We kept it unchanged in the forecast.

## Scope and next question

There were 137,216 ordinary products and 25,088 controls in the first trial. The second used another 431,616 distinct products. An independent calculation reconstructed all **593,920** scan records from the factor labels, including misses. Some small draws also occur in earlier studies. [Reproduction and overlap checks](reproduce.md) explain the sampling, checks and timing limits.

All times are from one Ryzen AI Max+ 395, using synthetic inputs and this solver's fixed window budget. The update saves work per search. It leaves the set of recoverable inputs unchanged. The close workload was deliberately constructed. Bit width alone cannot tell us the share of those inputs in a new source.

We would keep the shift update for this scanner. For ordinary inputs at higher widths, the next useful question is whether information available before the search can identify a group with enough early hits to justify running the windows. Charge for acquiring that information, include misses and compare against both always scanning and going straight to FLINT.
