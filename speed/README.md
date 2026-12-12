# How quickly can we find an individual period?

**12 December 2026 · Computational study.** At moduli near ten billion made from two comparable primes, the [rank test](../individual/README.md) averaged **1.88 ms** against **120.42 ms** for a packed scan with early stopping. The ratio was 64.1× over 12 cases. On another series with one prime fixed at 11, the scan was about twice as quick near a million. The shape of the modulus and the square status of the product both mattered.

![Ratio of early-stopping scan time to rank time. The ratio rises with size for comparable primes, while it falls below one when a prime is held fixed at 11.](comparison.png)

The task is to find the shortest period of the surviving [midpoint weights](../proof.md) at one known modulus H and one invertible product remainder N. Each timed call includes splitting H into two small primes by trial division. **The speed ratios measure period calculation only.** They say nothing about finding unknown factors faster.

## Results

Each cell below is the mean across inputs of each input's median time over five rounds. Times are in milliseconds per answer, including preparation. Ratios use unrounded times. The scan column includes the mirror shortcut described below.

| Prime sizes | Approximate H | Inputs | Scan | Rank | Mirror then rank | Paired streams | Scan / rank |
|---|---:|---:|---:|---:|---:|---:|---:|
| Comparable | 1 million | 52 | 0.0163 | 0.0077 | 0.0071 | 0.0065 | 2.12× |
| Comparable | 10 million | 52 | 0.110 | 0.024 | 0.022 | 0.021 | 4.49× |
| Comparable | 100 million | 52 | 0.881 | 0.158 | 0.135 | 0.116 | 5.58× |
| Comparable | 1 billion | 28 | 7.985 | 0.559 | 0.453 | 0.434 | 14.30× |
| Comparable, follow-up | 1 billion | 24 | 9.198 | 0.576 | 0.510 | 0.496 | 15.98× |
| Comparable, follow-up | 10 billion | 12 | 120.418 | 1.878 | 1.775 | 1.767 | 64.11× |
| Fixed 11 | 1 million | 52 | 0.316 | 0.651 | 0.555 | 0.443 | 0.49× |
| Fixed 11, follow-up | 1 million | 24 | 0.335 | 0.666 | 0.591 | 0.482 | 0.50× |

On the ten-billion follow-up, each of four prime pairs supplied three products. When N was a square at both primes the mirror scan averaged 0.549 ms against 1.166 ms for ranks. When N was square only at the smaller prime the corresponding times were 175.196 and 2.627 ms. When square only at the larger prime they were 185.510 and 1.842 ms. The large aggregate gain depends on the mix of these cases. A [second run](repeat.csv) on the same machine gave 63.71× overall. At this scale paired streams and mirror then rank finished within 1% of each other.

At H near a trillion the 16 initial examples took 18.84 ms for ranks, 15.82 ms for mirror then rank and 14.20 ms for paired streams on average. We ran no direct scan there. The biggest shared comparison was the ten-billion follow-up.

All 656 generated timing inputs turned out to have full period. We therefore kept 59 known early repeats separate. There the plain packed or scalar scan averaged 0.291 microseconds, ranks 0.307 and paired streams 0.568. These exceptions all occur at small H. The experiment cannot estimate how expensive genuine long repeats would be.

## What the five methods do

Here H = pq with 5 ≤ p < q distinct primes. At each prime the local table counts square roots of x²−N. Surviving weights can be 1, 2 or 4. All methods use the same local counts, handle constant lists directly and apply the [count and reflection limits](../individual/README.md#1-reflection-restricts-the-number-of-copies). For candidate block count k, the desired shift in the list is L/k, where L counts all survivors. Testing prime powers in the count bound determines the exact period.

1. **Scan.** Read the first half in raw order and use reflection to recover the other half. Below H = 4,096 read individual positions. Above that, combine masks 64 positions at a time and use population counts to record ranks of weights 1 and 2. Weight 4 occupies the complement. The comparison uses the same exact shift criterion as the rank method.
2. **Mirror then scan.** If two copies are possible, compare the first half with its reverse, starting at the two ends. On the first disagreement discard all even copy counts. Keep testing any odd candidates. A surviving half-turn still needs checking for shorter periods.
3. **Rank.** Construct positions of weights 1 and 2 from the two local tables only as each class becomes necessary. Two roots at a prime produce two increasing progressions. Merge these to avoid sorting the whole cycle. To get the rank of z, write x = a+pj with 0 ≤ a < p. For a survivor b modulo q, j ≡ (b−a)/p modulo q. A prefix count of b/p modulo q gives the number below z for each a, including wrap. This costs O(p) per rank after O(p+q) setup. In a class of c entries, compare each occurrence with the one c/k places ahead.
4. **Mirror then rank.** Use the same mirror test as in step 2 and rank any unresolved candidates.
5. **Paired streams.** After the mirror test, choose weight 1 if present, otherwise weight 2. Start two cyclic scans at its first occurrence and the occurrence c/k places ahead. Compare surviving weights until the first mismatch or one full cycle. The test is exact. If k blocks exist, the two starts are L/k ranks apart. Conversely if the streams agree, the displacement d between them preserves the word. Each displacement moves c/k occurrences ahead. After k displacements we have gone through c occurrences, exactly one circuit, so kd = L.

For comparable primes the local tables grow roughly with √H. With one fixed prime the larger table instead grows proportionally to H. Enough rank queries or a long stream comparison can also erase the gain. In the mixed cases the count bound can admit odd factors after the mirror test fails. This is where skipping the full scan was particularly useful.

## Where does the half-turn fail?

For an even list zero cannot survive. Reflection gives weight j equal to weight L−1−j, with ranks starting at zero. The second half is therefore the reverse of the first. Comparing a half-turn from rank zero is equivalent to reading the first half from both ends. We can also locate the first mismatch by looking up ranks alone.

Combine all positions with weights 1 and 2. Reflection puts half in each half of the list. Compare their ordered ranks in the two halves after subtracting L/2 from the second set. At the first unequal pair of ranks the smaller one is the first mismatch, since the other list still has weight 4 there. For equal ranks compare the weights too. If both agree, advance. This proves the first difference without examining the intervening runs of 4.

Of 715 timed inputs, 178 needed no half-turn check under the count rules. Of 537 tested half-turns, 53 matched and 484 failed. Two rank queries located the first difference in 448 failures, four in 29, six in six and eight in one. Counts exclude preparing the position lists. For example, at H = 700,027 × 1,428,571 and N = 813,820,800,937 the first **101,832** pairs agree. The very next pair differs. Two rank queries find the break. This output is checked separately from the timed period calls.

## Design, checks and scope

The [original timing plan](plan.md), [generator](cases.py) and [inputs](inputs.txt) were hashed locally before timing. The initial panel uses four prime pairs per size, N = 1 separately and equal numbers of other products in the three nonconstant square-status classes. SS means square at both primes, SN at the smaller only and NS at the larger only. The [follow-up](follow.py) used 20 distinct additional pairs after the initial findings, one product per class per pair, excluding N = 1. It extended the scan to ten billion. There was no external preregistration. These are designed comparisons on one machine, with few pairs at the largest sizes.

A preliminary check caught a reflection error in the direct scan for odd lengths. For those lists zero survives, so the reflected rank is L−j modulo L. The corrected code passed before timing. All five methods agreed on the shared inputs. The three shortcuts agreed on the 48 initial inputs above a billion in the three higher size bands. Independent ordered-pair enumeration with prefix-function periods agreed on **60,336** unit products over every pq ≤ 1,001 in scope, including all 59 early repeats. The [rank-based first difference](first.cpp) agreed with the mirror scan and, where run, the packed scan. No measurement here establishes an optimal algorithm or general speed ratio.

Measured with g++ 13.3.0, C++17, -O3 -march=native on Ubuntu 24.04, AMD Ryzen AI Max+ 395, one thread pinned to logical CPU 7. [The harness](bench.cpp) warms up once and rotates order across five rounds. Smaller inputs use batches of identical calls to reduce timer noise. Each call rebuilds all data, including allocation and cleanup. CPU caches and the allocator can stay warm. Input generation, I/O, compilation and independent checks are outside the timer. All methods use [the same implementation of local counting](period.hpp).

[Class summaries in microseconds](summary.csv) · [Per-input results](paired.csv) · [First-run batch times](times.txt.gz) · [Repeat batch times](repeat.txt.gz). The two archives have columns for zero-based input ID, method number from 0 to 4 in the order above, round, calls, elapsed nanoseconds for the batch and period. In paired.csv a first offset of −2 means skipped and −1 means the halves matched. Probes count rank lookups for locating that first disagreement, separately from finding the period.

## Reproduce

Use Linux with g++, Python 3.10 or later and assertions enabled. From the repository root the first command checks the inputs, regenerates the exact answers and rebuilds the tables from both timing archives. The second collects new timings in a new directory. Omit the CPU option to use the first available logical CPU.

    python3 -B speed/run.py
    python3 -B speed/run.py --cpu 7 --time /tmp/primeland-new-measurements

Use `python3 -B speed/plot.py` with Matplotlib to redraw the optional figure.
