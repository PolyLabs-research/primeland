# How the prime ratio affects an exact window search

**12 December 2026 · Exploratory study.** Closer primes tended to leave fewer starts for individual checking. In all **12 matched sets**, the closest pair beat the widest on both workload and speed. Yet only one set put all five ratios in order by workload. We found a better way to predict those departures by using the pattern at the larger prime.

With the smaller prime and its pattern held fixed in a second experiment, the average prediction error fell from **525 to 10 checks per million starts** when we retained the actual longer cycle. We locked these predictions before counting all 120 new grids.

![Eight sets of five prime pairs show a rising average with many reversals. Keeping the longer cycle puts predicted individual check counts close to the observed values.](ratio.png)

## What we measured

For primes p < q, let H = pq. A position x survives when x²−N is a square, including zero, modulo both primes. The window count is the number of survivors in p consecutive positions, wrapping round H. We use the same [integer cutoffs](../tails/README.md) for unusually sparse or dense windows as the preceding studies.

The [exact search](../scale/README.md) bounds every count in a block using the number of rises and falls. It checks 512 starts together, subdividing uncertain blocks into pieces of 64. If a piece lies entirely outside or entirely within a tail, the search can count it in one go. We measure how often the remaining pieces need their starts checked individually, and how long the whole search takes.

Across both experiments the refined method and a vectorised full scan agreed on both tail counts on **all 300 grids**, covering 40,608,699,272,844 starts. This concerns known midpoint maps. The primes defining the cycles and the product remainder are inputs. The measurements do not establish any saving in recovering unknown factors.

## 1. Match grid size and vary the ratio

The [main plan](plan.md) used 60 fresh prime pairs in 12 sets. Within each set we held H approximately constant and varied q/p from 1.11 to 6.25. The three products per pair are square at both primes (SS), only p (SN) or only q (NS). We pooled the three products for each pair. The target was to win both endpoint comparisons in at least nine sets.

| H near | Sets | Checks per million at 1.11 | At 6.25 | Speedup at 1.11 | At 6.25 |
|---|---:|---:|---:|---:|---:|
| 10 billion | 6 | 93 | 1,587 | 5.50× | 2.32× |
| 100 billion | 4 | 49 | 1,441 | 9.27× | 4.72× |
| 1 trillion | 2 | 26 | 462 | 6.97× | 3.93× |

Speedup divides total scan seconds by total refined seconds on the same grids, including setup. The endpoint result held in **12 of 12** sets. All five ratios lined up in the expected order for speed in eight sets and for individual checks in only one. For example, at a trillion positions the observed pooled workloads at ratios 2.52, 4 and 6.25 went **528, 510, 462** per million. The simple shuffle model expected them to rise.

### Where the speed advantage comes from

Initialising the full scan costs more for large p because it builds a starting count for every phase at p. At roughly fixed H, p is largest when the primes are closest. We timed setup separately to check whether that explained the result.

| Comparison over 180 grids | Relative speed | Closest pair has larger advantage | All five ratios in order |
|---|---:|---:|---:|
| Include all costs | 5.38× | 12/12 | 8/12 |
| Remove setup from the full scan only | 3.99× | 12/12 | 1/12 |
| Remove setup from both | 4.31× | 11/12 | 0/12 |

The endpoint advantage largely survived. Setup contributed to the smoother progression in the original timings. After setup, the full scan still visits every position and the refined method still processes every 512-step block. Timing also depends on memory traffic and the processor. A rule for the number of individual checks predicts only one part of that cost.

[Cases](inputs.txt) · [Counts and split timings](ratio-times.csv) · [Pairs](pairs.csv) · [Matched comparisons](matched.csv) · [Summary](summary.csv)

## 2. Predict which pieces need individual checks

A window covers the entire smaller cycle, so its number A of permitted p positions is fixed. Under a uniform reshuffle of both cycles, those A positions form a sample without replacement from q. As q approaches p the sample draws a larger share of that population, reducing the spread of window counts. That makes crossing a cutoff less likely.

We derived a [finite calculation and a leading approximation](mathematics.md). At a fixed ratio the model predicts that the **fraction** checked individually scales roughly like the inverse fourth root of H. Increasing H tenfold would leave about 56% of that fraction. The approximation differed from the finite shuffle by 0.74% on average and at most 2.43% on the main panel. The actual equal-grid means went from 1,072 to 735 to 329 checks per million, or 69% then 45% of the preceding value. Treat the scaling estimate as a guide to the shuffle model.

For a particular grid we can keep the real q cycle and average only over possible p masks of size A. Each 64-step piece gives two nested sets of permitted offsets at q. Their sizes let us calculate the probability of straddling a cutoff without evaluating every starting phase at p. We need the order of the longer mask and only the total number of ones in the smaller one. No parameters were fitted.

| Mean absolute error in checks per million | Shuffle both | Keep q | Reduction |
|---|---:|---:|---:|
| 10 billion | 746.61 | 18.96 | 97.46% |
| 100 billion | 531.14 | 6.97 | 98.69% |
| 1 trillion | 259.83 | 2.17 | 99.16% |
| All 180 grids | 593.66 | 12.16 | **97.95%** |

These errors weight each grid equally. Keeping q improved 169 of 180 predictions. The [model comparison](predictions.csv) used the preselected rule, with the implementation developed during the run. The [normal approximation and 512-step diagnostic](follow.md) were follow-ups.

## 3. Hold the smaller cycle fixed

Changing the ratio at constant H also changes the window width. In the [second experiment](fixed.md) we fixed p near 100,000 within each of eight new sets. For each product class we kept the same remainder modulo p through all five choices of q. This fixes the whole smaller mask. H now varies. We recorded the [120 predictions](fixed-predictions.csv) and their [local checksums](fixed.sha256) before scoring.

* All eight sets had fewer individual checks per million at the closest pair than at the widest. Across the eight sets the equal-grid averages rose from 90 to 1,328 per million. No set had all five ratios in order.
* Keeping q reduced mean absolute error from 525.35 to 10.25 checks per million, a **98.05% reduction**. It helped on 115 of 120 grids. The largest absolute error was 45.46 per million.
* With setup removed from both methods, only one of these eight sets still had the larger relative speedup at the closest pair. Grid size varies in this control, so use it to assess workload rather than isolate the effect of ratio on elapsed time.

[Cases](fixed.txt) · [Measurements](fixed-times.csv) · [Pairs](fixed-pairs.csv) · [Matched comparisons](fixed-matched.csv) · [Summary](fixed-summary.csv)

### Can we rank the grids?

After scoring, we compared every pair of ratios within each matched set and product class. The model retaining q correctly ranked individual checks per million in [359 of 360 main comparisons](order.csv) and [238 of 240 fixed-p comparisons](fixed-order.csv). It caught 121 of the 123 reversals where the wider pair actually needed fewer checks per million. These 600 comparisons reuse 300 grids. This is a descriptive ranking check, with no claim that they are independent trials or that the ranking predicts wall time.

## Reproduce

The [runner](run.py) checks both input generators, the local plan checksums, the predictions and the saved tables. The model tests enumerate all mask pairs in four small cases. Python 3 with NumPy is needed for the predictions, Matplotlib for the chart. The data-only check uses the standard library.

    python3 -B ratio/run.py --data-only
    python3 -B ratio/run.py
    python3 -B ratio/plot.py

To repeat the full enumeration, use Linux with GCC, OpenMP and AVX-512 including BW and VPOPCNTDQ. The archive uses an AMD Ryzen AI Max+ 395, GCC 13.3, 16 workers on CPUs 0–15. Adjust OMP_NUM_THREADS and OMP_PLACES together if needed.

    python3 -B ratio/run.py --full

The [benchmark](bench.py) instruments temporary copies of the published [scan](../scale/vector.hpp) and [refinement](../scale/packed.hpp) to record setup and the number of positions sent to subdivision. The [driver](bench.cpp) asserts exact count agreement. Scan setup includes initialising every phase. Refined setup includes building the bit masks. The remaining times include the search, checks and cleanup. Each grid was timed once per method in shuffled case order with alternating method order. Other work on the machine can affect timings. The full command writes two new timing files, verifies all deterministic counts and prints updated comparisons. The plans and checksums are local records, without external preregistration.
