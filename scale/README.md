# How far does exact window exclusion scale?

**12 December 2026 · Exploratory study.** We counted unusually sparse and dense windows at every start on 18 new midpoint grids. A test using the number of upward and downward steps in each block matched both exhaustive scans on all **9,900,082,636,698 starts**. Compared with the faster full scan on each grid, the refined test achieved a **7.13× speedup at 100 billion positions and a 5.01× speedup at a trillion**.

![The refined method checks fewer individual positions and has the biggest timing advantage for the closest prime pair at each scale.](scale.png)

The earlier bound using group means still cleared over 99% of starts in each size band. It also beat the earlier scalar rolling scan on the two cases timed both ways. A stronger, vectorised scan beat the mean method on every grid. This changed which calculation we would use.

## What the experiment measures

The input supplies distinct odd primes p < q and a product remainder N coprime to H = pq. A position x survives when x²−N is a square, including zero, at both primes. X(x) counts surviving positions in the p places from x through x+p−1, wrapping around H. The binary lists a and b record the local tests at p and q respectively.

To set the cutoffs we imagine uniformly shuffling the H positions. We take the largest lower and smallest upper count thresholds with at most 1% probability in their respective tails. A count exactly at either threshold qualifies. The [previous study](../tails/README.md) describes this integer calculation. Extremes on the actual grids can be much rarer.

We fixed the [plan](plan.md) and [inputs](inputs.txt) locally before scoring. There are three new prime pairs per size band. For each pair we tested one product square at both primes (SS), one square at p only (SN) and one square at q only (NS). Each result covers every cyclic start. Neighbouring windows share most positions and the three products for each pair share both primes. The study has six distinct prime pairs. It measures counting on known grids and gives no basis for discarding possible factors of an unknown product.

## What happened to the earlier rule?

Our primary prediction was that groups of at most floor(√p) starts would certify at least 99% of positions clear of both extremes **when pooled within each scale**. The [mean bound](../alignment/bound.md) met that target. Its weakest grid cleared 97.73%, so the pooled result would overstate its reliability on an arbitrary input.

Each time below is the total for nine grids, in seconds, on 16 physical cores. The first vectorised reference advances 64 starting phases together. The second works through a tile of 1,024 phases in batches of 64 to improve cache reuse.

| H near | Mean rule cleared | Mean rule | First full scan | Tiled full scan | 512 steps | 512 then 64 |
|---|---:|---:|---:|---:|---:|---:|
| 100 billion | 99.59% | 16.52 | 4.72 | 3.95 | 1.03 | **0.55** |
| 1 trillion | 99.29% | 115.72 | 46.85 | 42.27 | 13.31 | **8.43** |

The parallel [mean code](mean.cpp) uses the same sums and inequalities as before. It recovers the first count of an unresolved group from its sum S. Let sᵢ be the change after start i, for i from 0 through w−2 in a group of w starts. Then

    w X(first) = S − Σᵢ (w−1−i) sᵢ.

Each change contributes to all remaining counts in the group. This identity avoids recounting a full window at the start of every unresolved group. The code checks divisibility and the sum across all groups. The full scans still cost less than computing the mean scores by exact correlations.

## A cheaper proof for a block

A window advances by losing x and gaining x+p. Both have the same residue modulo p. Therefore

    X(x+1) − X(x) = a(x) [b(x+p) − b(x)].

Each change is +1, −1 or zero. For a block beginning with count C, let U be the number of upward changes and D the number of downward changes over the whole block. Every prefix uses at most U rises and D falls. Consequently

    C − D ≤ every count in the block ≤ C + U
    count at the next block = C + U − D.

This argument applies to any two binary masks with periods p and q at window width p. The implementation counts a block's starts before taking each step. Including the last step in the enclosure also covers the next block's first count. That can loosen the bound, while each start is counted exactly once.

We pack the two signs of the change in b into separate bit lists. A bitwise AND with the aligned a mask followed by a count of the set bits gives U and D. That lets us advance 512 steps at a time without generating individual counts. When C−D is strictly above the sparse cutoff and C+U strictly below the dense cutoff, the entire block is clear.

The [follow-up](follow.md) applied the same rule to 64-step pieces of unresolved blocks. If even the upper bound is at or below the sparse threshold, the whole piece is sparse. If even the lower bound is at or above the dense threshold, the whole piece is dense. Only pieces that still straddle a cutoff need individual checks. The [code](packed.hpp) verifies the endpoint after every such check and at the end of every worker's range.

| What happened to a start | Count | Share |
|---|---:|---:|
| Certified clear of both extremes | 9,876,862,308,785 | 99.7655% |
| Counted in a piece entirely in one tail | 18,336,892,931 | 0.1852% |
| Checked individually | 4,883,434,982 | 0.0493% |

The scans found 8,234,393,730 sparse starts and 12,409,535,714 dense starts. We counted 88.82% of those extreme starts in whole pieces. The weakest individual grid for the refined rule, case 17, still cleared 99.07% of starts. Every position contributes to a block computation, including those that never need individual checks. The proof guarantees correct counts. The fraction cleared depends on the input.

## Which grids benefit most?

For each grid we used the smaller of the two vectorised full-scan times as the comparison. Each speed ratio divides the sum of those times by the sum of the refined times on the same grids.

| q/p near | Starts checked individually per million at 100 billion | At 1 trillion | Speed at 100 billion | At 1 trillion |
|---|---:|---:|---:|---:|
| 1.11 | 96 | 29 | 12.76× | 7.06× |
| 2.52 | 450 | 395 | 6.64× | 4.92× |
| 6.25 | 820 | 1,067 | 4.85× | 3.56× |

The advantage fell at every ratio as the size increased. For the closest pair, the share checked individually also fell. The skip rate alone cannot explain runtime. Even when a whole block is clear the implementation still reads masks and counts changes. The exhaustive scan also changes cost with p because it initialises a separate count for every starting phase. With only one pair per ratio and size, the data cannot separate input effects from machine effects. Testing multiple pairs per ratio with the same timing protocol would address this.

## Timing and cross-checks

The runs used an AMD Ryzen AI Max+ 395, GCC 13.3, 16 OpenMP workers pinned to CPUs 0–15 and native instructions including AVX-512. Wall times include constructing masks, allocation and exact counting of both tails. Prime generation, cutoff calculation, compilation and writing the files are outside the timer. The table uses a single timed run per case and method. CPU load, frequency and memory traffic can affect the measurements.

* The [scalar scan](scalar.cpp) split the earlier rolling recurrence over 16 workers. On cases 3 and 12 it took 6.23 and 81.33 seconds, respectively, against 1.80 and 14.88 seconds for the mean rule. These two comparisons use the middle ratio and the SS class only. Earlier single-core results used different inputs and hardware parallelism.
* Both [vectorised scans](vector.hpp) construct masks independently by enumerating ordered products. The exclusion methods use square tests. The scans check the end of each row against the next phase's independently initialised count. The vector lanes store deviations from a central value. Range assertions guard every segment of at most 8,192 unit changes.
* The 512-step rule was part of the initial plan. We chose the 64-step refinement and tiled reference after seeing some results. The [repeat check](repeat.csv) then alternated the order of the tiled scan and the refinement for three additional runs on each of four selected cases. Ratios of median times were 9.31×, 3.90×, 5.55× and 3.46× on cases 3, 6, 12 and 17. These checks use the same grids as the main study.
* [Direct checks](small.py) on seven tiny grids compare every implementation with explicit window sums. They also check the certified counts, incomplete blocks and the mean inequality.

[Inputs](inputs.txt) · [All measurements](measurements.csv) · [Summary by prime pair](summary.csv) · [Repeated timings](repeat.csv)

## Reproduce

From the repository root, check the saved counts and rebuild the summary in memory with Python 3.

    python3 -B scale/run.py --data-only

On a compatible Linux machine with GCC, OpenMP and AVX-512 including VPOPCNTDQ and BW, run the direct tests, repeat the large panel or repeat the four timing checks. The benchmark scripts default to 16 workers on CPUs 0–15. Adjust OMP_NUM_THREADS and OMP_PLACES together if necessary.

    python3 -B scale/run.py
    python3 -B scale/run.py --full
    bash scale/repeat.sh

The full run compares freshly computed counts with the archive and writes scale-retime.csv in the current directory. The repeat script prints new timings. To redraw the chart with NumPy and Matplotlib, run `python3 -B scale/plot.py`.
