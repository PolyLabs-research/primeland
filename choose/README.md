# Can the longer cycle choose a faster window map?

**12 December 2026 · Exploratory study.** Yes, for choosing how to group a known grid. The selector picked the fastest measured width on **68 of 75 fresh grids**. On 74 its choice was within 5% of the best fixed-width measurement for that grid. The practical gain over a well-chosen default was small. When we charged identical widths the same measured cost, the selector saved **1.58%** against always using 1,024 steps and **0.94%** against a simple rule based on grid size.

![The selector chose almost the same distribution of widths as the fastest observed choices. Total cost fell from 8.890 seconds at 1024 to 8.749 seconds for the selector when shared choices used shared timings.](choices.png)

**What I would use on this machine.** Start with 512 steps near 10 billion positions and 1,024 near 100 billion and a trillion. The selector is available when a small extra saving matters. The study does not establish a repeatable 5% advantage over the best fixed width.

## What can change without changing the answer?

For two supplied primes p < q, a position x survives if x²−N is a square, including zero, at both primes. The task is to count windows of p consecutive positions with unusually low or high survivor counts. We use all pq cyclic starts and the [same integer thresholds](../tails/README.md) as before. Changing the primes or product generally changes the answer. We varied the outer grouping of starts on the **same** grid.

Each candidate divides a row of q starts into blocks of 256, 512, 1,024 or 2,048. We count possible rises and falls to [bound the count](../scale/README.md) throughout each block. A block certified clear of both thresholds needs no further work. Otherwise we check pieces of 64 starts, counting whole pieces when possible. The final piece of each row can be shorter.

All four widths align to the same 64-step boundaries. Each piece's count interval is contained in its parent's interval. So every piece that straddles a cutoff will be reached with every width. **The number of individual checks cannot distinguish these maps.** The selector instead predicts how much work reaches the intermediate pass over pieces of 64. Wider blocks use fewer outer tests, but their wider bounds can send more work to that pass.

The tiled exhaustive scan and every timed method agreed on **29,325,111,539 extreme starts** across **18,195,143,528,865 positions**. They counted both tails separately. All block widths checked the same 7,709,545,088 starts individually. This is an optimisation for a supplied midpoint grid. It gives no rule for discarding possible factors of an unknown product.

## Making the choice

The [predictor](predict.hpp) keeps the order of the longer q mask. It uses the [nested sets from the ratio study](../ratio/mathematics.md) to estimate how likely each outer block is to need subdivision. The lower set removes possible falls and the upper set adds possible rises. We estimate their overlap with the smaller mask under a uniform draw of its permitted positions. For speed, the selector uses a normal approximation with a continuity correction and adds the two tail probabilities, capped at one. Overlapping tail events can make this an overestimate for wide blocks. The approximation only affects which exact implementation runs.

We [calibrated](calibration.csv) on 65 earlier grids, with 30 near each smaller scale and five near a trillion. For each width and scale we fitted seconds per trillion starts as a constant plus a price times the predicted fraction needing subdivision. The [fit](fit.py) uses two runs in reverse orders at the lower scales and one run per candidate on the five largest calibration cases. It also selects a fixed width per scale using the lowest average cost. We froze the [coefficients](fit.hpp), [test plan](plan.md) and [inputs](inputs.txt) locally before the new run.

We compared with a cheaper estimate using just p, q and the numbers of ones in their masks, applying the same timing coefficients. This model approximates a count from two shuffled cycles and shifts the thresholds by the expected numbers of rises and falls. It knows nothing about the arrangement of the q mask.

## How much time was saved?

The [main benchmark](test.cpp) shuffled the 75 new grids. Each of 25 prime pairs supplied three products, square at both primes, the smaller alone or the larger alone. Ratios ranged from about 1.11 to 6.25. We ran each method three times per grid in mixed order, reversing the first order for the second round. Times include building both masks, choosing the width when applicable, allocation, exact counting and cleanup. The reference scan, input generation, compilation and writing results are outside the timer. We sum each method's median time per grid.

| H near | Grids | Fastest fixed width for the band | Picked fastest | Within 5% | Selector time |
|---|---:|---:|---:|---:|---:|
| 10 billion | 30 | 512 | 30 | 30 | 0.237 s |
| 100 billion | 30 | 1,024 | 26 | 29 | 1.382 s |
| 1 trillion | 15 | 1,024 | 12 | 15 | 6.803 s |

The selector chose 512 on 28 grids, 1,024 on 39 and 2,048 on eight. It never chose 256. Decisions took 0.0196 seconds in total, about 0.23% of its measured time. The closest comparison is with the best single width across the whole panel, 1,024.

| Method | Direct timing | Same cost for the same width |
|---|---:|---:|
| Earlier 512 implementation | 10.418 s | — |
| Fixed 256 | 14.590 s | 14.590 s |
| Fixed 512 | 10.068 s | 10.068 s |
| Fixed 1,024 | 8.890 s | 8.890 s |
| Fixed 2,048 | 10.878 s | 10.878 s |
| Fixed per scale | — | 8.832 s |
| Size and counts model | 9.011 s | 8.902 s |
| Longer cycle model | 8.422 s | 8.749 s |
| Fastest observed width on each grid | — | 8.692 s |

### Why the direct timing needs a check

The raw 5.26% saving over 1,024 narrowly met our 5% target. The selector was faster on 50 grids. But it also appeared faster overall than taking the best measured fixed width on each grid. Separate timings for the same work can differ.

Case 67 illustrates the problem. Both methods used 1,024 steps. The fixed run took 0.965 s and the selector took 0.701 s. That gap alone accounts for over half the apparent saving. Leaving that grid out reduces the direct saving to 2.56%.

As a sensitivity check, we used each grid's measured fixed-width median for every method that chose that width and added the median selection cost. That gives the right-hand column. The selector then saves 1.58% over 1,024, and costs 0.66% more than the retrospective minimum. The latter is an optimistic comparison because it uses the winning measurement after the fact. The small margin leaves little room for better width selection among these four options.

[All measurements](measurements.csv) · [Decisions and costs per grid](choices.csv) · [Totals and win counts](summary.csv)

## Two follow-up checks

**Does the longer pattern earn its cost?** The size model chose the fastest width on 65 grids. It agreed with the longer cycle on 66 of 75. We repeated just the nine disagreements eight times each, alternating which method went first. The longer cycle had the lower median on eight, with 5.36% less time in total on these nine. Without case 67 this fell to 3.34%. Some median differences were below 1% and the faster median sometimes lost a majority of individual rounds. This is a selected subset, so its saving cannot be applied across the panel. [Repeated runs](contrast.csv) · [Nine comparisons](contrast_summary.csv).

**Should a map change width along a row?** In a [separate test](follow.md), we applied the same predictor and prices to each stretch of 8,192 starts and merged adjacent equal widths. The [local method](local.hpp) mixed widths on 45 grids. It sent 17.07% fewer positions to subdivision than one choice per grid, yet took 3.15% longer. Processing shorter runs and changing implementation also cost time. In the same three-round test the whole-grid selector saved 2.94% over the directly timed size-band rule. [Raw times](follow.csv) · [Per grid](local.csv) · [Summary](local_summary.csv).

## Use or reproduce

The [selector](pick.py) takes the two primes and the product remainder. From the repository root, run either command.

    python3 -B choose/pick.py 94687 104879 4025529864
    python3 -B choose/pick.py 94687 104879 4025529864 --count

The first command recommends a width and estimates the proportion sent to subdivision. The second also runs the exact count. For this example it selects 1,024 and counts 321,606 sparse and 287,180 dense starts. The wrapper compiles a temporary executable on each call. The benchmark uses a compiled process and does not charge per-call compilation.

The timing model is specific to an AMD Ryzen AI Max+ 395 with 16 physical cores, GCC 13.3 and native vector instructions. The executable requires Linux, Bash, GCC with OpenMP and AVX-512 including BW, VL and VPOPCNTDQ. Default worker placement is CPUs 0–15. Set OMP_NUM_THREADS and OMP_PLACES together for other layouts. The model only has calibration data around the three tested scales and assigns intermediate sizes to the nearest on a logarithmic scale. Recheck the timing coefficients on other hardware.

The first three commands below verify all saved tables and input files with Python 3.10 or newer. The small checks compile the implementations and compare them against direct NumPy array sums. Redrawing the plot also needs Matplotlib.

    python3 -B choose/run.py
    python3 -B choose/follow.py
    python3 -B choose/contrast.py
    python3 -B choose/checks.py
    python3 -B choose/plot.py

Append `--full` to the first three commands to run the large computations again, creating new timing files in the current directory. The runner verifies counts and selections against the archive. To repeat calibration separately use `bash choose/bench.sh calibrate calibration.txt`. The frozen fit uses the archived calibration, so new timings do not silently change the test. Timing results vary with system load.
