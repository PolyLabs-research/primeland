# The limit on chunk size

The [earlier worker study](../workers/README.md) gives each worker its own 4 KiB lookup table. It takes a chunk of starting phases and follows them round the retained half of a reflected midpoint grid. Each phase is one of p possible starting remainders at the small prime. The same table covers all the phases in the chunk for one group of up to eight possible changes. The worker builds a fresh table for the next group. At the end of the chunk it starts again with a new set of phases.

A larger chunk therefore shares each table among more phases. It also makes the worker's active arrays larger. The [end rule](../adaptive/method.md) shortens chunks when the queue starts to run out, so that several workers can help with the last part.

## A hard ceiling for this queue

Let W be the requested size, n the number of workers and R the remaining number of phases. The next worker to claim work takes

    min(W, R, max(256, 128 floor(R / (256 n)))).

It subtracts that number from R in a single atomic update. That is a deterministic recurrence from R = p to R = 0 for each fixed W and n. Timing changes which worker gets which part. The intervals remain identical because a concurrent worker that loses an update must retry with the latest R.

The limit on each request can only decrease as R decreases. Define

    M = min(p, max(256, 128 floor(p / (256 n)))).

The largest chunk is exactly min(W,M), taken first. **Every W ≥ M yields the same partition.** In particular a larger request cannot reduce table construction any further. We keep the first saturated request in the sweep and skip higher duplicates. A comparison across grids uses that same timing if a listed width would produce the identical partition. The number of repetitions stays at three. This limit belongs to this scheduling rule. Different ways to divide the work have different limits.

For example, p = 923,227 gives M = 57,600 with eight workers and 28,800 with 16. A request of 65,536 with eight workers therefore has zero chunks filled to its nominal size, even at the start. In the new ten-trillion grid p = 2,500,009 and M = 78,080 at 16 workers.

## How much work can this remove?

If the reflected half has G groups and the recurrence creates C chunks, workers build GC tables in total. For one fixed grid the percentage reduction in C is exactly the percentage reduction in the number of table builds. The amount of work in an individual build varies by group, but every chunk visits the same set of groups.

All partitions still make pG lookups, one for each phase and group. Initialising each phase also takes ⌈p/64⌉ intersections of packed words and population counts. Changing W removes neither of these terms. Since a group spans from 1 to 64 retained columns, G lies between ⌈(q+1)/128⌉ and (q+1)/2. With the group size and machine word fixed, this complete histogram calculation still takes order pq work.

A chunk of w phases touches 4w bytes of current counts and a contiguous 8w bytes of input words in one group, plus the 4 KiB table and the reachable histogram bins. That describes the range of addresses accessed. At w = 3,072 the two arrays together cover 36 KiB. At 16,384 they cover 192 KiB. A core on the test machine has 48 KiB of first-level data cache and 1 MiB of second-level cache. The input words are shared and successive groups' ranges can overlap. Hardware event counters were unavailable to this account. The timings alone cannot attribute changes to cache misses.

## Correctness and timing

The [new wrapper](wide.hpp) calls the [same queue](../adaptive/queue.hpp) with a constant request and the [same scan](../workers/independent.hpp). It counts actual chunks, their maximum size, how many reached the requested width and the phases in those full chunks. The [audit](sweep.py) independently reconstructs the partition and checks these totals. Worker time sums include the scan of each chunk. Elapsed time also covers team creation, mask preparation, scheduling, merge and release of workspaces.

Each worker flushes at most 256 groups at a time, with at most 64 contributions per phase and group. Even the maximum supported request of 131,072 has an upper bound of 2,147,483,648 contributions between flushes, within the unsigned 32-bit lanes. The final accumulation uses signed 64-bit counts. With q ≤ 2²² the product fits below 2⁴⁴. The separate [moment calculation](mathematics.md) uses wider sums.
