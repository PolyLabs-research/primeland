# Can the workers finish independently?

**12 December 2026 · Exploratory study.** On three grids near a trillion starts each, allowing workers to take the next available chunk reduced the sum of median times from **24.43 to 14.11 seconds** against the [bounded counter](../batches/README.md). Peak memory stayed between 46 and 56 MiB. Every frequency agreed. The speed gain depended on how evenly the machine could divide the work.

![Elapsed times and the allocation of starting phases across 16 workers](workers.png)

## The measurement

Take two given odd primes p < q and a product remainder N coprime to both. A position x survives when x² − N is a square, including zero, at both primes. X(x) counts survivors in p positions starting at x, wrapping round pq. We want the full histogram, the frequency of every value of X over all pq starts.

The [previous study](../batches/README.md) saved about 90% of peak memory but lost 5–8% in elapsed time against the [original full table](../gaps/README.md). To compare on the same machine under similar conditions, we timed both controls again alongside the independent workers. Each row below shows the medians of three complete runs per method with 16 workers. The prime ratio is q/p.

| Ratio | Full table | Shared batches | Independent | Time saved vs shared | Full peak | Shared peak | Independent peak |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1.18 | 8.630 s | 9.021 s | 5.374 s | 40.4% | 516.9 MiB | 51.1 MiB | 47.4 MiB |
| 2.23 | 7.831 s | 7.889 s | 4.655 s | 41.0% | 473.0 MiB | 46.3 MiB | 46.1 MiB |
| 5.41 | 7.008 s | 7.517 s | 4.084 s | 45.7% | 561.2 MiB | 56.7 MiB | 55.3 MiB |

Against the full table, the new method saved 39.9% of combined time and 90.2–90.8% of peak resident memory. It met both original targets on each grid. These measurements cover one processor and three known grids. [Individual trials](comparison.csv) include the complete histogram digests.

## What changed

A **phase** is a starting remainder modulo p at the first column of the reflected scan. Following one phase through the columns advances its address one step at a time. A worker can complete that path independently of any other phase. We divide the p phases into chunks of 1,024, with a shorter final chunk if needed. When a worker finishes one chunk, OpenMP gives it another until the queue empties.

* **Keep counts local.** The previous [bound on reachable counts](../batches/README.md#second-test--count-only-within-reach) still applies. For s groups of at most eight unit changes each, counts starting in [L,U] stay within [L − 8s, U + 8s], intersected with [0,p]. We still flush the 32-bit counters into 64-bit totals regularly to avoid overflow. These totals now belong to each worker and grow only as needed. Each worker adds them to the global result once.
* **Give each worker its own table.** A group describes at most eight possible changes. There are at most 256 ways they can be active, each described by a 16-byte entry. Each worker reuses a single 4 KiB table, or 64 KiB of lookup storage across 16 workers. This costs repeated construction but removes the two waits at each shared batch boundary. Masks, group descriptions and packed words remain shared and read-only.
* **Distribute more work to the workers that finish sooner.** With a fixed partition, removing the barriers can move waiting to the end of the run. A queue lets available workers cover more phases instead. Smaller chunks require rebuilding the same tables more often.

### Building a private table exactly

The [group construction](../gaps/README.md#an-exact-jump) records the histogram of relative counts just before each step and the final net change. We can fill the table by adding one possible change at a time. The all-off pattern puts every visit in the starting bin and ends with zero displacement.

Suppose a pattern already handles the first j sites, with later sites inactive. Turn on site j+1 with sign σ. All visits up to and including its step are unchanged. Every visit after that step previously had the old final displacement d. Move exactly that many visits from bin d to bin d+σ and increase the net change by σ. At the last step there are no remaining visits, so only the net change moves. This doubles the number of entries after each site and gives the exact answer for every activation pattern by induction. [Implementation](independent.hpp)

## Which changes mattered?

We [planned](plan.md) a screen on three grids near 100 billion starts. Each figure is the sum of per-grid median times. The first two rows are the unchanged controls. The third keeps the shared tables and their barriers but delays the global merge. The fourth also changes the table builder. The remaining rows use private tables.

| Method | Combined time |
|---|---:|
| Original full table | 1.296 s |
| Shared batches with bounded buffers | 1.161 s |
| Merge once per worker | 1.363 s |
| Merge once and build by adding sites | 1.380 s |
| One private table per worker, fixed partition | 1.146 s |
| Next available 1,024 phases | **1.079 s** |
| Next available 2,048 phases | 1.106 s |
| Next available 4,096 phases | 1.122 s |
| Next available 8,192 phases | 1.245 s |

The 1,024-phase version was fastest on all three [screen grids](screen.csv) and passed the memory limit. We carried that setting into the trillion-grid comparison. It was the smallest chunk tested, so the screen does not locate an optimum below 1,024.

### Where the waiting went

We ran a [separate comparison](diagnostics.md) on the 2.23× grid holding the private builder, chunk size and counter code fixed. Assigning the same chunks round-robin in advance took a median 7.764 seconds. Giving each worker the next chunk as it finished took 4.629 seconds, saving **40.4%** over [four alternating rounds](schedule.csv).

In [instrumented runs](probe.csv) we added timers around the shared batch barriers, the merge and the final join. The following percentages divide summed worker time in each section by summed elapsed time inside the parallel region. They describe where workers spent their time. They cannot be subtracted directly from wall-clock time to predict speed.

| One diagnostic run per method | Wait for tables | Shared merge including queue | Wait after counting | Final join |
|---|---:|---:|---:|---:|
| Shared batches | 2.40% | 0.009% | 31.14% | <0.01% |
| Private, round-robin | — | <0.01% | — | 31.32% |
| Private, next available | — | <0.01% | — | 1.84% |

The merge measurement in the shared version covers the recurring batch merges. The one-off mirror correction is outside it. The final join is measured with an explicit barrier in the diagnostic builds only. With round-robin allocation, workers processed 41,984 to 43,008 phases each. With dynamic allocation they processed 20,480 to 64,512 each. The first eight workers covered 508,155 of 673,019 phases, or 75.5%. The short merge times and the fixed-size scheduling comparison point to uneven progress as the main reason for the gain.

## Does the worker pool matter?

For a [further check](balance.md) we took another grid, p = 628,753 and q = 1,584,101, with 996,008,256,053 starts. It had not been used in the worker comparison. We kept the chunks fixed at 1,024 and repeated the three methods in rotating order within each pool.

| CPU placement | Full table | Private, round-robin | Private, next available | Dynamic time vs round-robin |
|---|---:|---:|---:|---:|
| CPUs 0–7 | 5.840 s | 5.475 s | 5.759 s | 5.2% longer |
| CPUs 0–15 | 7.396 s | 7.173 s | 4.386 s | 38.8% shorter |

The [timings](balance.csv) show why a fixed assignment can disappoint when adding cores. Workers with more capacity cannot take work from a slower neighbour. During the 16-worker dynamic trials, the two groups of eight CPUs reported median frequencies of 3.73 and 1.29 GHz, respectively. During the eight-worker dynamic trials the first group reported 3.73 GHz. The [Linux frequency readings](clock.csv) are samples taken roughly every quarter second. They describe this run. They do not explain why the rates differed. Changing the pool also changes the cache layout and total number of cores.

For this 16-worker machine we would use the dynamic counter. For workers that progress equally, round-robin deserves a direct comparison. The fastest measurement in this check was the 16-worker dynamic run. It took 19.9% less time than the best eight-worker method.

## Checks and limitations

* We used a Ryzen AI Max+ 395, GCC 13.3 and OpenMP. Each timed case ran in a fresh Linux process. Time includes setup, table construction, histogram computation, merging and workspace disposal. It excludes compilation, process startup and text I/O. The peak is the process high-water mark of resident memory before writing the result. We compare methods within the same experiment because absolute timings vary between sessions.
* On the three screen grids and the 2.23× grid we compared every bin with the [previous full sliding scans](../gaps/large-bins.csv). On the other two large grids the [reference histograms](../batches/bins.csv) came from the full-table implementation with independent checks on the total, first moment and both extreme counts. Across the three trillion grids the entire histogram agreed, including all 7,486 occupied bins.
* The [fourth histogram](case41.csv) had to agree in all 18 runs. Its first reference was the full-table implementation. The frequency sum, first moment and both [previously counted tails](../stretches/grids.csv) were checked independently. The saved SHA-256 values identify the complete frequency lists in the benchmark output format.
* The [small checks](validate.cpp) compare 262,655 activation patterns with direct accumulation, including 64-step groups. They compare the counters with the full sliding scan on 68 grids, using one and five workers for the independent versions. The address and undefined-behaviour checks passed. These checks do not prove freedom from data races. The private workers share read-only input data, take disjoint phase chunks and use a critical section for the final histogram merge.

This is a full-histogram result on supplied prime grids. It does not establish a speedup for recovering unknown factors or for a query that only needs extreme counts.

## Use the counter

From the repository root use Python 3.10+, Linux and g++ with C++17 and OpenMP. The code uses x86 AVX2, BMI2 and population count. The benchmark defaults to 16 workers on CPUs 0–15. Adjust both OMP_NUM_THREADS and OMP_PLACES if necessary.

    python3 -B workers/count.py 46261 218549 3503805369 > histogram.csv
    python3 -B workers/count.py 46261 218549 3503805369 --schedule static > fixed.csv

The first command uses dynamic assignment. The second uses round-robin. Supply odd primes 3 ≤ p < q < 3,000,000 and N coprime to both. The CSV gives each observed count and its frequency. Compute time and peak resident memory go to standard error.

## Reproduce

    python3 -B workers/check.py
    python3 -B workers/check.py --sanitize
    python3 -B workers/run.py --full
    python3 -B workers/diagnostics.py --full
    python3 -B workers/balance.py --full
    python3 -B workers/plot.py

The first two commands audit the recorded experiments and rerun the direct checks. The second needs address and undefined-behaviour sanitiser runtimes. The three full runs work in temporary directories. The main experiment repeats selection on the local timings. The diagnostics and worker-pool check use the recorded 1,024-phase choice. The latter requires CPUs 0–15 and reads frequency data where available. The checksum checks use GNU sha256sum. Plotting needs Matplotlib.
