# Should each worker learn how much work to take?

**12 December 2026 · Exploratory study.** Giving workers a choice of chunk sizes cut time by **7.36% with 16 workers** and **3.75% with eight** against the faster of our two [published schedules](../workers/README.md). Our target was 5% in both pools. Only the larger pool passed. A separate check found that asking for a large chunk and shortening it near the end came very close to learning.

![Timing comparison on two main grids and four size rules on a third grid](adaptive.png)

## What we measured

Given two odd primes p < q and a product remainder N coprime to both, mark every position x where x² − N is a square at both primes, including zero. Starting at each of the pq positions in turn, count the marks in a window of width p, wrapping round at the end. The **histogram** tells us how often each count occurs. These timings cover that complete calculation with both primes supplied. Recovering unknown factors is a separate question.

The calculation splits into p paths called *phases*. Each worker takes several paths together in a chunk. Larger chunks spread the cost of rebuilding a small table over more paths. Smaller chunks make it easier to share out the last few paths when workers finish at different times. We tried both measuring how fast each worker was going relative to the team and letting each worker try three sizes on useful work. [How the queue works and why it counts each phase once](method.md).

## Choosing the rules

The [plan](plan.md) specified three grids of about 100 billion starts each, three rounds per grid in two worker pools and six methods. We ranked methods by the geometric mean of their time divided by the previous next-available time across the six grid and pool combinations. A smaller ratio is better. The times below sum the three grid medians per pool.

| Rule | 8 workers | 16 workers | Relative time |
|---|---:|---:|---:|
| Previous round-robin | 1.734 s | 1.191 s | 1.045 |
| Previous next available | 1.761 s | 1.073 s | 1.000 |
| New queue, fixed 1,024 | 1.689 s | 1.041 s | 0.963 |
| New queue, shorten the last chunks | 1.690 s | 1.012 s | 0.952 |
| Scale with relative worker speed | 1.690 s | 1.020 s | 0.955 |
| Learn a size per worker | 1.654 s | 0.993 s | 0.930 |

Learning won five of the six comparisons. We took it and the strongest new control, which starts at 1,024 and shortens the last chunks, into the large comparison. All four new rules recorded times for the [worker logs](screen-log.csv). The controls ignored those readings when requesting work. [All 108 timings](screen.csv).

## Two grids near a trillion starts each

The [first grid](../gaps/larger.txt) has 1,009,002,872,161 starts and the [second](../stretches/inputs.txt) has 996,008,256,053. We rotated the four rules through every timing slot over four rounds. All **4,830 occupied bins** across the two grids matched the stored references on every run.

| Workers | Grid | Round-robin | Next available | Shorten last chunks | Learn a size |
|---:|---|---:|---:|---:|---:|
| 8 | 3 | 5.688 s | 5.987 s | 5.676 s | 5.517 s |
| 8 | 41 | 5.593 s | 5.806 s | 5.494 s | 5.341 s |
| 8 | **Sum of medians** | **11.281 s** | 11.793 s | 11.170 s | **10.858 s** |
| 16 | 3 | 4.058 s | 3.605 s | 3.394 s | 3.346 s |
| 16 | 41 | 3.925 s | 3.518 s | 3.312 s | 3.252 s |
| 16 | **Sum of medians** | 7.984 s | **7.122 s** | 6.706 s | **6.598 s** |

With 16 workers the simpler queue alone saved 0.416 of the 0.525 seconds gained against the faster published schedule. Learning saved another **1.62%** against this control. With eight workers it saved **2.79%** against the control. Peak resident memory stayed below 47 MiB across [all 64 runs](test.csv).

The [worker logs](test-log.csv) suggest why larger requests might be enough. Over four rounds on both grids, each rule covered 5,207,088 phases per pool. Learning reduced the number of chunks from 5,492 to 2,993 with 16 workers and from 5,284 to 2,253 with eight. That saves repeated table construction. It leaves the work of processing each phase in place.

The simpler queue already gave more work to the faster half of the team. Across the 16-worker trials, the first eight workers took 58.94% of all phases with the simpler queue and 59.32% with learning. Workers that finish sooner can come back for more chunks even if the scheduler never checks a clock.

## How much of the gain needs feedback?

Once we saw the larger chunks we added a [separate comparison](widths.md) on grid 25, with 1,007,000,743,963 starts. All four methods use the very same executable, clocks, queue and rule for shortening the final chunks. Only the requested size changes. Each method ran in each slot once per pool. These are the medians of the [32 runs](widths.csv).

| Workers | Request 1,024 | Request 2,048 | Request 3,072 | Learn a size |
|---:|---:|---:|---:|---:|
| 8 | 5.292 s | 5.109 s | 5.069 s | 5.098 s |
| 16 | 3.219 s | 3.125 s | 3.099 s | 3.097 s |

We picked the best fixed size here with hindsight. Learning was **0.58% slower** with eight workers and **0.07% faster** with 16. Those are small differences on four runs. The requests give a clue to the similarity.

| Workers | Asked for 1,024 | Asked for 2,048 | Asked for 3,072 |
|---:|---:|---:|---:|
| 8 | 32 (3.9%) | 264 (32.1%) | 526 (64.0%) |
| 16 | 64 (6.5%) | 102 (10.4%) | 817 (83.1%) |

These are the learning rule's requests before shortening, summed over four runs. Every worker asked for 1,024 exactly once per run, in its first trial. The largest size was the most frequent choice in both pools.

## Taking 3,072 back to the original grids

We [fixed the choice of 3,072](paired.md) before rerunning both methods together on grids 3 and 41. We used the same executable as the width check and balanced which rule came first. Each pair contains two adjacent runs on the same grid and worker pool. Times sum the two grid medians, each from four runs.

| Workers | Request 3,072 | Learn a size | Change in time with learning | Pairs won by learning |
|---:|---:|---:|---:|---:|
| 8 | 11.622 s | 11.528 s | 0.81% shorter | 6 of 8 |
| 16 | 8.892 s | 8.997 s | 1.17% longer | 3 of 8 |

The direction changed with the pool. Even on a given grid, [individual pairs](paired.csv) went both ways. Absolute times shifted between sessions. For example, the 16-worker learning total went from 6.598 s to 8.997 s. Comparing a new fixed run to the earlier learning time would give a misleading impression. These trials provide little evidence of a consistent benefit from feedback. They are too few to establish equivalence.

**Practical choice.** For these large grids on this processor we would start with a request of 3,072 phases and shorten the last chunks. It was the largest size offered. The next question is where the time saved by reusing tables stops compensating for larger working arrays. A wider sweep with the same queue could locate that point.

## Scope and checks

* We ran on one Ryzen AI Max+ 395 with GCC 13.3 and OpenMP on Linux. Each timing used a fresh process with one worker per CPU on CPUs 0–7 or 0–15. Timings include preparation, table construction, feedback, scheduling, counting, merging and workspace disposal. They exclude compilation, process launch and text input and output. Peak resident memory is the process high-water mark before printing the histogram.
* Every run compared its full result with an archived frequency list. The [screen grids and grid 3](../gaps/large-bins.csv) had complete sliding scans. The references for [grid 41](../workers/case41.csv) and [grid 25](../batches/bins.csv) used the earlier full-table calculation with independent checks on the total, first moment and both extremes. Those two grids lack an independent sliding scan of every bin.
* The [direct tests](check.cpp) compare the four new scheduling rules with a sliding scan on 69 small grids at one and five workers. They also test synthetic speed measurements and check each index is claimed exactly once on uneven ranges. Address and undefined-behaviour sanitiser checks passed. We did not run a race detector.
* Grid numbers refer to [gaps](../gaps/larger.txt) for 0–3, [stretches](../stretches/inputs.txt) for 41 and [repeat cases](../stretches/repeat.txt) for 25. All were known from previous work. The two later checks are exploratory. Plans and code have local SHA-256 checksums. These are integrity checks, without independent timestamps.

## Use the counter

From the repository root on Linux, use Python 3.10+, g++ with C++17 and OpenMP, and an x86 processor with AVX2, BMI2 and population count. Set OMP_NUM_THREADS and OMP_PLACES to suit the machine. The default is 16 workers on CPUs 0–15.

    python3 -B adaptive/count.py 46261 218549 3503805369 --policy 3072 > fixed.csv
    python3 -B adaptive/count.py 46261 218549 3503805369 --policy learn > learned.csv
    cmp fixed.csv learned.csv

Supply odd primes 3 ≤ p < q < 3,000,000 and a value N coprime to both. The CSV lists the counts and their frequencies. Timing and peak memory go to standard error. The default in this experiment is `learn`. See [the rules](method.md) for all eight options. The example has 10,110,295,289 starts and 599 occupied bins.

## Reproduce

    python3 -B adaptive/check.py
    python3 -B adaptive/check.py --sanitize
    python3 -B adaptive/plot.py

The first two commands verify the archived measurements against the reference digests, check the trial order and log totals, and run the direct tests. The second needs address and undefined-behaviour sanitiser runtimes. The checksum audit needs GNU sha256sum. The plot needs Matplotlib.

    python3 -B adaptive/study.py --full
    python3 -B adaptive/widths.py --full
    python3 -B adaptive/paired.py --full

The full runs need CPUs 0–15. They use temporary directories and print results without replacing the recorded trials. The first command repeats selection on the new timings. The two extra checks retain the choices made in this study.
