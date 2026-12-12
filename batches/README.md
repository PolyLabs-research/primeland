# How much of the jump table needs to stay in memory?

**12 December 2026 · Exploratory study.** The [gap method](../gaps/README.md) can build a complete histogram with just **1 MiB of shared lookup entries**. The other large saving comes from bounding the range of counts each worker can reach before the next batch. On the original trillion-position grid these changes took peak resident memory from **473.3 to 46.4 MiB**. The median time rose from 7.47 to 7.87 seconds.

![Peak resident memory and all timed trials on three large grids](memory.png)

## What a batch contains

Take two given odd primes p < q and N coprime to both. At each position x, a(x) and b(x) indicate whether x² − N is a square, including zero, at p and q respectively. We count the positions passing both tests in each window of p consecutive positions. The answer is a histogram over all pq cyclic starts.

Moving the start one step changes the count by a(x) times the difference b(x+p) − b(x). Each [group](../gaps/README.md#an-exact-jump) spans up to eight possible changes on the longer cycle and at most 64 steps. At each possible change the shorter cycle provides a single on/off bit. A group can therefore use a table with up to 256 entries. Each entry records the net change and how often each relative count occurred.

We keep the groups in their original order. Workers construct the tables for the current batch together. Each worker then uses those tables on its own share of the p starting phases. Only the running counts and accumulated frequencies must survive the boundary. All workers finish reading the old tables before any slot is reused. The group descriptions and local masks remain available throughout.

Each shared entry occupies 16 bytes on the measured platform. With B groups, the shared table has at most 4,096 × B bytes. The earlier trillion-position example used 11,979,521 live entries, about 183 MiB, plus any spare capacity. With B = 256 the new table reserves exactly 1 MiB when the grid contains at least 256 groups. The process also uses memory for masks, packed words, counts, histograms and the runtime.

## First test — table size

The [initial plan](plan.md) chose the smallest finite batch within 3% of the fastest on nine grids near ten billion starts. The [first measurements](sweep.csv) include a control using the new parallel builder with all groups resident.

| Method | Sum of nine median times | Largest median peak RSS |
|---|---:|---:|
| Published implementation | 0.568 s | 53.9 MiB |
| All tables, parallel builder | 0.538 s | 52.4 MiB |
| 16 groups, 64 KiB | 0.525 s | 40.1 MiB |
| 64 groups, 256 KiB | 0.530 s | 40.1 MiB |
| 256 groups, 1 MiB | 0.517 s | 40.1 MiB |
| 1,024 groups, 4 MiB | 0.513 s | 44.1 MiB |

The rule selected 16. On three [hundred-billion grids](scaled.csv) that cut the sum of median times from 2.392 to 2.128 seconds. On the trillion grid it cut peak memory by 38.6% but cost 5.7% in time. The first target required at least 30% less memory and no more than 5% extra time. The timing condition failed. The parallel builder keeping all groups ran in 7.17 seconds on that grid, against 7.91 for the published method and 8.36 for 16 groups.

## Second test — count only within reach

The [follow-up](follow.md) used 256 groups to reduce how often workers have to stop and combine results. The original per-worker arrays cost roughly 24 bytes per possible count on every worker. With 16 workers at p = 673,019 that is about 246 MiB, even though only 2,478 histogram bins occur in the answer.

Let L and U be the smallest and largest current counts among one worker's phases. With s groups remaining in this batch, at most 8s changes of one unit are possible. Every count until the boundary lies in

    [max(0, L − 8s), min(p, U + 8s)].

This bound is deterministic even if all changes go the same way. It uses no estimate of the distribution. The [bounded implementation](narrow.hpp) gives each worker four arrays for that interval, with eight padding bins on each side for vector writes. At the boundary it adds the exact totals to one shared 64-bit histogram and reuses the buffers. The batch size is also capped so that even 64 contributions per phase per group cannot overflow a local 32-bit counter. The reachable interval can in principle expand to almost the full count range.

| Same trillion grid in the follow-up | Median peak RSS | Median time |
|---|---:|---:|
| Published jump table | 473.3 MiB | 7.470 s |
| 256 groups, original worker buffers | 290.6 MiB | 7.976 s |
| 256 groups, bounded worker buffers | 46.4 MiB | 7.869 s |

The table alone saved 182.7 MiB. Bounding the worker buffers saved another 244.2 MiB. Across the three hundred-billion grids, the bounded version reduced peak memory by 85.5–87.7%. The total time across those grids was 2.243 seconds against 2.338 seconds for the published method. See [individual trials](follow.csv).

### Two more prime ratios

The [additional comparisons](extra.csv) used two grids with different prime ratios from the earlier stretches study. This table puts them alongside the original case. Each grid contains about a trillion starts.

| q/p | Published peak | Bounded peak | Memory saved | Published time | Bounded time | Time added |
|---:|---:|---:|---:|---:|---:|---:|
| 1.18 | 516.9 MiB | 51.1 MiB | 90.1% | 8.831 s | 9.366 s | 6.1% |
| 2.23 | 473.3 MiB | 46.4 MiB | 90.2% | 7.470 s | 7.869 s | 5.3% |
| 5.41 | 561.2 MiB | 56.7 MiB | 89.9% | 6.991 s | 7.542 s | 7.9% |

Both extra grids passed the memory target and missed the time target. The published implementation remains a sensible choice when a single query's latency matters most. The bounded version is useful when memory limits the workload. Running more grids concurrently might improve throughput, but that has not been measured. A next test could let each worker accumulate several batches before merging its counts and measure how much time the shared reduction costs.

This work computes a histogram on known prime grids. It does not establish a gain for finding unknown factors or for counting only the two tails.

## Measuring and verifying the result

A fresh Linux process handles each trial. We read its peak resident set size (RSS) from VmHWM in /proc/self/status after counting. This is the high-water mark for resident memory over the process so far, including runtime overhead. It is different from the size of the lookup entries alone. Timings cover the in-process calculation, including setup, table construction, reductions and disposal of the workspace. They exclude compilation, process startup and text I/O. The machine was a Ryzen AI Max+ 395 with GCC 13 and 16 OpenMP workers. The measurements are specific to this machine and session. Compare methods within the same experiment, since timings differ between sessions.

We used three rounds per grid in the size sweep, reversing the first shuffled order and then reshuffling. The three-method comparisons rotated the order through all slots. The two extra cases used four alternating rounds each. Results use the median peak RSS and median elapsed time separately. Where a row covers multiple grids, we sum their median times and give the largest of their median peak memory values.

Each trial on the original 13 grids had to reproduce every occupied bin of the [saved full scans](../gaps/README.md#timings-and-checks). We store the SHA-256 digest of the complete nonzero histogram in the timing tables. The two extra grids have a different check. We saved the [published method's histograms](bins.csv), required all runs of both implementations to reproduce them, then independently checked their total frequency, first moment and both extreme counts from the [earlier exhaustive census](../stretches/repeat-grids.csv). That census checked the two tails. It did not provide an independent full histogram for these extra cases.

## Try it

From the repository root, with Python 3.10+, Linux, GCC with C++17 and OpenMP, and an x86 CPU with AVX2, BMI2 and population count, run

    python3 -B batches/count.py 46261 218549 3503805369 > histogram.csv

Supply p, q and N, with 3 ≤ p < q < 3,000,000, both primes and N coprime to both. The CSV lists each observed survivor count and its frequency. Timing and memory go to standard error. The default is 16 workers on CPUs 0–15. Adjust OMP_NUM_THREADS and OMP_PLACES together if needed.

## Reproduce

    python3 -B batches/check.py
    python3 -B batches/check.py --sanitize
    python3 -B batches/measure.py --full
    python3 -B batches/follow.py --full
    python3 -B batches/plot.py

The first two commands audit the saved trials and check the two batch implementations against the sliding scan at six batch sizes, including uneven final batches and workers with no phases. The second needs the address and undefined-behaviour sanitiser runtimes. The checks cover 175,018 synthetic activations and 66 grids against direct sliding counts. The two full runs repeat the experiments in temporary directories. The first selects its batch size again using new timings. The plot uses Matplotlib. The checksum checks use GNU sha256sum.
