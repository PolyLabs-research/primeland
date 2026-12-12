# Where do larger chunks stop helping?

**12 December 2026 · Exploratory study.** On two trillion-position grids, letting the queue take the largest chunks it allows saved **2.02% with eight workers** and cost **0.03% with 16**. We would keep the previous request of 3,072 phases. It was within 2% of the best overall time ratio, and the improvement missed our 3% threshold in both pools.

![Time saved versus how many table builds were avoided on the two trillion-position grids](limits.png)

## What a position means

Given two odd primes p < q and a product remainder N coprime to them, mark a position x if x² − N is a square at both primes, including zero. Count the marks in a window of p consecutive positions, starting at x and wrapping round the pq positions. The complete histogram gives the frequency of every possible window count. Both primes are supplied. The timings describe that calculation and say nothing directly about finding unknown factors.

## Why a larger request stops changing anything

The [previous study](../adaptive/README.md) found that larger chunks reduced the number of times workers had to build the same tables. Each chunk contains several paths called phases. Once a worker has a chunk, it follows every phase in that chunk through the same groups of columns. The queue shortens chunks when little work remains, so more workers can help finish.

The first chunk is always the largest. The upper limit for n workers is roughly p/(2n), with rounding. Beyond it, **every larger request gives exactly the same sequence of chunks**. See the [proof, cost and memory bounds](queue.md). All tables below give the requested width unless marked as an actual limit.

## What the sweep found

On three grids near 100 billion starts, we tested up to twelve widths in two worker pools, stopping each sweep at its first saturated request. These [126 timings](screen.csv) gave a broad range of competitive choices. Across all six settings 2,048 was already within 2% of the best geometric mean time ratio. That best score first occurred at 24,576, which saturated all six queues.

| Grid | Workers | Actual limit | Fastest request | First within 2% | Time penalty at limit vs fastest |
|---:|---:|---:|---:|---:|---:|
| 0 | 8 | 18,048 | 24,576 | 12,288 | 0.00% |
| 0 | 16 | 8,960 | 12,288 | 12,288 | 0.00% |
| 1 | 8 | 13,440 | 3,072 | 3,072 | 2.10% |
| 1 | 16 | 6,656 | 4,096 | 4,096 | 0.88% |
| 2 | 8 | 8,704 | 3,072 | 2,048 | 0.07% |
| 2 | 16 | 4,352 | 2,048 | 1,024 | 1.84% |

On two grids near a trillion starts we used the closest and most widely separated prime pairs from the earlier three-grid comparison. Across these [72 timings](large.csv), the absolute best request varied by grid and pool again.

| Grid | Workers | Actual limit | Fastest request | First within 2% | Time penalty at limit vs fastest |
|---:|---:|---:|---:|---:|---:|
| 20 | 8 | 57,600 | 65,536 | 3,072 | 0.00% |
| 20 | 16 | 28,800 | 16,384 | 3,072 | 0.39% |
| 25 | 8 | 26,880 | 16,384 | 4,096 | 0.29% |
| 25 | 16 | 13,440 | 8,192 | 3,072 | 3.52% |

For the combined comparison we divided each median time by the 3,072 median in the same setting and took the geometric mean over the four settings. This ranks the widths without allowing the slowest grid to dominate. The first two numeric columns sum medians over the two grids within a pool. Where a larger request would have given identical chunks, we reused the first saturated timing.

| Request | 8 workers | 16 workers | Relative time |
|---:|---:|---:|---:|
| 3,072 | 12.276 s | 9.648 s | 1.0000 |
| 4,096 | 12.215 s | 9.661 s | 0.9981 |
| 6,144 | 12.437 s | 9.704 s | 1.0080 |
| 8,192 | 12.320 s | 9.668 s | 1.0003 |
| 16,384 | 12.185 s | 9.630 s | 0.9955 |
| 32,768 | 12.208 s | 9.651 s | 0.9975 |
| 65,536 | 12.028 s | 9.651 s | 0.9911 |

The largest request ranked first overall. The saving by that measure was only **0.89%**. On grid 20 with eight workers it avoided 8,141,774 of 11,684,638 table builds (69.7%), yet reduced median time by just 1.95%. Every phase still needs the same lookups and count updates. These measurements give little reason to chase a more precise chunk size on this machine.

## A complete count at ten trillion positions

We set p = 2,500,009, q = 4,000,037 and N = 6,023,256,240,359 using the [recorded recipe](plan.md). The grid has **10,000,128,500,333 starts**. With 16 workers, the largest possible chunk is 78,080 phases. Even the biggest chunks require the same 312,698,625,711 group lookups and 97,657,851,567 initial packed intersections.

The [full histogram](ten-bins.csv) has 5,441 occupied bins from 622,067 to 627,507. The mean window contains 625,001.84 survivors and the standard deviation is 472.49. The most common count is 624,966, occurring 8,374,149,684 times. As predicted by reflection, one frequency is odd, at the count of 624,708 in the window centred on zero.

| Requested phases | Largest actual chunk | Chunks | Time | Peak resident memory |
|---:|---:|---:|---:|---:|
| 3,072 | 3,072 | 900 | 53.82 s | 129.4 MiB |
| 65,536 | 65,536 | 222 | 58.20 s | 130.9 MiB |
| 131,072 | 78,080 | 221 | 59.12 s | 130.9 MiB |

All three [runs](stress.csv) produced identical frequency lists. They share the same scan code. A separate calculation using modular inverses, integer polynomial products and a direct central window verified the total, the first two moments and the odd bin. There was no independent full sliding scan of this new grid. Each size ran just once in shuffled order, so the times demonstrate feasibility and cannot establish a reliable winner.

## Beyond the histogram

If the question is how far counts spread around their mean, there is a much shorter route. For each distance from 1 to p−1, count pairs of live positions on each prime cycle. Multiply the two pair counts and weight by the number of ways that distance fits in a window. Adding these contributions gives the exact sum of squared window counts. We can compute all the pair counts together by squaring two polynomials using integer arithmetic. See the [derivation, implementation bounds and checks](mathematics.md).

The complete histogram still takes order pq work. The moments take order p log p + q log q work and order p + q space. These [recorded results](moments.csv) include both cycle construction and the exact sums. Each row below uses one process and a single thread. Only the first row of this table also has a full histogram.

| Starting positions | p | q | Mean count | Standard deviation | Time | Peak memory |
|---:|---:|---:|---:|---:|---:|---:|
| 10,000,128,500,333 | 2,500,009 | 4,000,037 | 625,001.84 | 472.49 | 0.754 s | 124.1 MiB |
| 100,000,136,500,027 | 8,000,009 | 12,500,003 | 2,000,002.66 | 759.94 | 2.415 s | 401.3 MiB |
| 1,000,001,227,774,303 | 31,000,003 | 32,258,101 | 7,750,000.76 | 1,412.03 | 6.635 s | 1012.4 MiB |

## The stronger lead for Primeland

How much of the spread can we predict without even doing those polynomial products? We compared two models. Both keep the number of marks at each prime. One shuffles both prime cycles independently. The other keeps the longer cycle exactly as observed and shuffles only the short one. We calculated the expected variances of these models directly, without sampling. The second model needs only one pass over the longer cycle once we know the two totals.

![Relative error for the two variance predictions. Each panel uses a different horizontal scale](spread.png)

On the first nine grids the mean absolute percentage error in variance dropped from **11.05% to 0.089%**. On the quadrillion-position example it fell from 0.965% to 0.0274%. The [identity for the remaining error](mathematics.md#how-much-can-we-predict-from-the-longer-cycle-alone) says exactly what the short cycle adds. It measures whether the two cycles favour the same distances between pairs of marks, giving more weight to distances that fit into a window in more ways.

We then [froze a follow-up comparison](repeat.md) on the other 70 archived inputs from the stretches study and kept the formulae unchanged. The longer-cycle prediction was closer on **all 70**. These [additional measurements](repeat.csv) used the exact two-cycle variances as the reference. The table gives the absolute difference between predicted and exact variance, divided by exact variance, as a percentage.

| Approximate starts per grid | Inputs | Mean error, shuffle both | Mean error, keep longer | Worst error, keep longer |
|---|---:|---:|---:|---:|
| 10 billion | 27 | 13.798% | 0.163% | 0.678% |
| 100 billion | 27 | 15.441% | 0.113% | 0.367% |
| 1 trillion | 16 | 16.192% | 0.048% | 0.155% |
| **All** | **70** | **14.979%** | **0.118%** | **0.678%** |

Some inputs reuse a prime pair with different N values. This is descriptive evidence on those grids. The decline across size bands deserves a test with prime ratios and square classes held fixed. Neither the exact moments nor this prediction identify where the most unusual windows occur.

## What was checked

* The [screen](screen.csv) used ids 0–2 from the [gap grids](../gaps/larger.txt). We checked every frequency against the [full sliding scans](../gaps/large-bins.csv). The [large sweep](large.csv) used ids 20 and 25 from the [repeat set](../stretches/repeat.txt). Their [reference histograms](../batches/bins.csv) used the earlier full-table code. The extra moment check also used gap grid 3.
* Each sweep used three runs in shuffled, reversed and reshuffled order. We chose the best width after seeing the sweeps. Some timing differences are smaller than the variation between repeats. The 3% criterion was a practical choice made in the plan. It is not a test of statistical significance.
* Timings are for one Ryzen AI Max+ 395 with GCC 13.3, OpenMP and Linux, one worker per CPU on CPUs 0–7 or 0–15. Each timed case used a fresh process. Timing covers setup, scheduling, measurement, computation and final merge. It excludes compilation, process launch and text input and output. Peak memory is the process high-water mark before printing. Peak resident memory stayed below 57 MiB across the 198 sweep trials.
* The [direct checks](check.py) compare full histograms on 68 smaller grids with a sliding scan, at nine requested widths and one and five workers. They check all cyclic correlations, the variance identity and the symmetry prediction on 64 grids. Queue coverage is checked through the largest supported request. Address and undefined-behaviour sanitiser tests passed. We did not run a race detector.

## Reproduce

Use Linux, Python 3.10+, GNU sha256sum and a C++17 compiler. The full counter requires OpenMP and an x86 processor with AVX2, BMI2 and population count. It accepts two odd primes p < q ≤ 4,194,304, a value N coprime to both and a chunk request from 1 to 131,072. The moment calculator accepts q ≤ 33,554,432. From the repository root try

    python3 -B limits/count.py 46261 218549 3503805369 --workers 8 --width 8192 > counts.csv
    python3 -B limits/moment.py 46261 218549 3503805369

The first command writes the full histogram and reports run details on standard error. The second prints the exact mean and variance as fractions. The worker pool starts at CPU 0.

    python3 -B limits/check.py
    python3 -B limits/check.py --sanitize
    python3 -B limits/plot.py
    python3 -B limits/spread.py
    python3 -B limits/repeat.py

These check the archived trial orders, checksums, partition summaries and reference histograms and run direct comparisons on small grids. The second command needs address and undefined-behaviour sanitiser runtimes. Plotting uses Matplotlib.

    python3 -B limits/sweep.py --full
    python3 -B limits/stress.py --full
    python3 -B limits/moment.py --full
    python3 -B limits/repeat.py --full

These are separate, longer experiments in temporary directories. They leave the original data intact. The first two expect CPUs 0–15. For comparability the stress script selects the second width from the archived large sweep. The moment script compares its ten-trillion result with the archived histogram. The [original plan](plan.md) and the [added scale check](scale-plan.md) have local checksums. The checksums identify the inputs and code without providing independent timestamps.
