# What the scheduler does

## The work being divided

The input is two distinct odd primes p < q and a product remainder N coprime to both. A position x survives if x² − N is a square at each prime, counting zero as a square. A window covers p consecutive positions. The complete answer gives the frequency of each survivor count over all pq starting positions, wrapping at the end.

A *phase* is a starting remainder at the smaller prime on the first retained column of the [reflected scan](../batches/README.md). A worker takes a range of phases and follows them all the way round the retained columns. It builds its own [4 KiB table](../workers/README.md#what-changed) for each group of up to eight possible changes. A larger chunk spreads that setup cost over more phases. It also makes the worker's active arrays larger and can leave other workers waiting for it at the end.

All methods run the same [private scan](../workers/independent.hpp). The measurements are for the entire calculation, including preparation, scheduling, frequency updates and the final merge. We did not use a model trained on earlier grids. Every timing estimate starts empty on every run.

## The six rules

| Command option | How work is assigned |
|---|---|
| `static` | The previous round-robin OpenMP schedule, chunks of 1,024 phases. |
| `dynamic` | The previous OpenMP queue, the next 1,024 phases for each available worker. |
| `fixed` | A shared counter for the next unclaimed phase, with chunks of 1,024. |
| `taper` | Same counter, with smaller chunks when little work remains. |
| `rate` | Ask for a chunk proportional to the worker's measured speed relative to its peers, with the same end rule. |
| `learn` | Try three sizes on each worker and reuse the one with the highest recent throughput on that worker, with the same end rule. |

The last four use our [queue implementation](queue.hpp). All four record a timer around every useful chunk, including building its table and updating local counts. The two controls ignore those readings for scheduling. This keeps the measurement overhead in the comparison. The original OpenMP baselines retain their own scheduling code.

**End rule.** Let R be the number of unclaimed phases and n the number of workers. Limit the requested size to R/(2n) rounded down to a multiple of 128, with a minimum limit of 256. Always clip the actual claim at the last phase. This gives more workers a chance to help with the end of the scan. The change happens in the final part of the run and requires no speed estimate.

**Relative speed.** Start at 1,024. After each chunk divide its actual phase count by its elapsed time. Use the first value as the initial estimate and then weight each new observation 35% and the previous estimate 65%. Request 1,024 times the ratio of this worker's estimated speed to the mean across workers with measurements. Round to the nearest 128 and restrict to 512 through 3,072 before applying the end rule. Workers read the latest available rates without stopping for a simultaneous snapshot.

**Learning a size.** Each worker tries 1,024, 2,048 and 3,072 in that order as long as enough work remains. It keeps a separate throughput estimate for each size, with the same 35% weighting. Once it has a complete observation for each size, it requests the fastest one and updates that estimate after a full chunk. Ties favour the smaller size. A shortened chunk does not update the estimate for the requested size. This is a greedy rule. It can stick with an early winner or leave a poor early estimate uncorrected. The fixed order of the first three measurements can matter.

The separate width check uses the same end rule and fixed requests of 1,024, 2,048 or 3,072. The first is `taper`. The other two are available as `--policy 2048` and `--policy 3072`.

## Why a bad speed estimate cannot lose a phase

Each successful claim advances one shared integer from L to U in a single atomic operation and gives its owner exactly the half-open interval [L,U). The worker retries if another claim has moved L. Every successful claim is positive and bounded by the remaining work. Thus the sequence of successful claims partitions [0,p) with no gaps or overlaps. Only the ownership can change with timing.

The histograms contain integers. Each worker merges its own contribution once. A chunk holds at most 3,072 phases. At most 256 groups of 64 steps can contribute between flushes to the worker's 64-bit totals, so even a single 32-bit lane receiving every contribution would hold at most 50,331,648. Queue offsets, table construction and histogram updates do not use a floating-point prediction of a count.

The [direct tests](check.cpp) check complete histograms against a sliding scan, verify that every index is claimed once on uneven synthetic ranges and check both feedback rules on synthetic timings. Address and undefined-behaviour checks do not constitute a race detector.
