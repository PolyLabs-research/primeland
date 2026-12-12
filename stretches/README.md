# Can we certify a whole stretch of windows at once?

**12 December 2026 · Exploratory study.** Yes. The biggest saving comes from a mirror symmetry. For every row except one we can count its partner without reading it. This reduced measured time from 8.50 to 4.27 seconds across the first 45 grids compared with the [automatic selector](../choose/README.md).

A second test can dismiss two blocks together. Near a trillion starts per grid it saved another **4.88%** on the first panel and **6.08%** on 9 fresh grids. At a hundred billion it cost time on both panels. For this processor I would use reflection throughout and add the direct two-block check at the largest tested scale.

![Comparison of total seconds and extra savings at three scales](stretches.png)

All methods matched both counts from an independent full scan on every grid they ran on. Across 72 grids we checked **21,004,157,256,684** cyclic starts and found **22,671,994,078** extreme windows. The inputs include two known grid primes. The result accelerates counting and says nothing about recovering unknown factors.

## What we timed

For distinct odd primes p < q, take H = pq and N coprime to H. The binary masks a(x) and b(x) say whether x² − N is a square, including zero, modulo p and q respectively. A position survives when both say yes. X(x) counts survivors in p consecutive positions starting at x, wrapping round H. We count how often X ≤ L or X ≥ U, separately. The [cutoffs](../tails/README.md) put at most 1% in each tail under a uniform shuffle of the same number of survivors. Actual frequencies can be much lower.

The [first plan](plan.md) predicted that the signed two-block map would bypass at least 75% of ordinary block checks by start count **and** save at least 5% against reflection alone. It passed the first test and failed the second. It was 6.24% slower. We then [repeated the comparison](repeat.md) with new primes and a cheaper-looking endpoint formula. That version lost on all 27 grids. Both plans were recorded locally before their respective runs.

| Method | First 45 grids | Bypass | Next 27 grids | Bypass |
|---|---:|---:|---:|---:|
| Previous fixed widths | 8.908 s | — | — | — |
| Previous automatic selector | 8.505 s | — | — | — |
| Reflection alone | 4.270 s | — | 4.406 s | — |
| Reflection + direct pairs | 4.138 s | 94.27% | 4.168 s | 94.76% |
| Reflection + direct groups of four | 4.859 s | 61.52% | — | — |
| Reflection + signed pairs | 4.537 s | 94.27% | 4.446 s | 94.76% |
| Reflection + signed groups of four | 5.000 s | 61.51% | — | — |
| Reflection + endpoint pairs | — | — | 8.171 s | 94.22% |

Bypass is the share of starts **on retained rows** whose ordinary block checks were avoided. Every group still reads the packed masks. Uncertain groups pay for another pass through the smaller blocks. This explains why a 94% bypass rate cannot be read as a 94% time saving. Reflection really does omit rows. Moving the origin also changes the block boundaries, so elapsed time need not fall by exactly half.

| Starts per grid | Direct pairs vs reflection, first panel | Wins | Second panel | Wins |
|---|---:|---:|---:|---:|
| 10 billion | 1.48% faster | 10/18 | 0.86% slower | 4/9 |
| 100 billion | 5.43% slower | 10/18 | 2.24% slower | 4/9 |
| 1 trillion | 4.88% faster | 7/9 | 6.08% faster | 9/9 |

These are savings in the sum of per-grid median times. A small win and a large loss count equally in the win column. The panels have different mixes of sizes. The largest grids dominate total time.

## Proof of reflection

Both masks are unchanged by negating their argument. Reverse the order of the p terms in a window and negate every position. Its new start is the negative of its old last position. Hence

    X(x) = X(1 − p − x).

Choose the origin o = 1 − (p + q)/2. Write x = o + tq + y modulo H, with 0 ≤ t < p and 0 ≤ y < q. Then

    1 − p − x = o − tq + (q − 1 − y).

Row t reads backwards as row −t modulo p. Count row zero once in full, including its fixed point. Count rows 1 through (p − 1)/2 twice each. This visits q(p + 1)/2 starts and omits a fraction (p − 1)/(2p). It works for any thresholds and even for a histogram of all counts.

## Certifying groups of blocks

Sliding by one position drops the first term and adds the next. Periodicity of a gives

    X(x + 1) − X(x) = a(x) [b(x + p) − b(x)].

The bracket depends only on the column y. In the direct test, count actual rises r and falls d across two or four blocks. If C is the starting count, every count lies in [C − d, C + r]. When this interval lies strictly between L and U, advance straight to C + r − d. Otherwise check the ordinary blocks, then pieces of 64, then individual starts as needed. Including the final endpoint in the bound is conservative. Padding the last group with zero changes preserves it.

### A sharp bound from a single signed total

Ignore zero brackets. Of the remaining m signs let F(j) count the negatives among the first j and P(j) = j − F(j) count positives. Write F = F(m) and R = m − F. At a positive sign encode the bit a(x). At a negative sign encode 1 − a(x). If h bits are set, the net change is h − F. The displacement after j signs is the number of set bits in the prefix minus F(j).

For fixed h the prefix contains at least max(0, h − (m − j)) and at most min(j, h) set bits. Subtract F(j) from each bound. The lower bound decreases or stays level until j = m − h and then increases or stays level. The upper bound peaks at j = h. Thus throughout the group

    C − F(m − h) ≤ X ≤ C + P(h).

Placing all the ones last or first attains the respective limits when arbitrary binary activations are allowed. An actual prime mask can restrict these choices. The signed map stores both limits for each h once per column group and reuses them for every row. A single population count per packed vector gives the contribution to h.

For a smaller table let E = C + h − F be the ending count. At h = F the two offsets are F(R) and P(F). Since each prefix function grows by at most one per step, decreasing h below F can increase the downward offset by at most F − h, and increasing h above F can increase the upward offset by at most h − F. Therefore

    min(C, E) − F(R) ≤ X ≤ max(C, E) + P(F).

The endpoint version stores only the total falls available and two adjusted thresholds per group. Smaller storage did not improve the measured runtime.

## Design and reproduction

The [first 45 grids](inputs.txt) use 15 new prime pairs, with p approximately 0.95, 0.63 or 0.40 times √H. The [next 27 grids](repeat.txt) use nine more pairs with ratios 0.92, 0.66 or 0.43. Each pair has three N values. SS means a square at both primes, SN at the smaller only, NS at the larger only. The ordinary width is 512 at ten billion starts and 1,024 in the other two bands. The earlier selector chooses its own width.

We used a Ryzen AI Max+ 395, 16 OpenMP workers and GCC 13.3 with native optimisation. The first panel shuffled the method order, reversed it, then reshuffled it. The follow-up rotated the order across four runs. Each time includes mask construction, width selection where used, table setup, fallback work and cleanup. Compilation, input and cutoff generation and the independent census are outside the timer. Timings are specific to this workload and machine.

From the repository root, verify the recorded inputs, checksums, counts, run orders and summaries with Python 3 and GNU sha256sum.

    python3 -B stretches/run.py

For the compiled checks use Linux, Bash, GCC with OpenMP and an x86 processor supporting the AVX-512 instructions used here, including BW, VL and VPOPCNTDQ. Adjust OMP_NUM_THREADS and OMP_PLACES together if CPUs 0–15 are unavailable. The small checks use NumPy and the chart also uses Matplotlib.

    python3 -B stretches/small.py
    python3 -B stretches/count.py 62873 158419 1841254053 --method two
    python3 -B stretches/run.py --full
    python3 -B stretches/plot.py

The counter takes p, q and N. It requires primes 2,048 < p < q < 3,000,000, N coprime to both and cutoffs more than 64 apart. Choose `fold` (default), `two` (direct pairs) or `map2` (signed pairs). The example gives 5,685,170 sparse and 21,506,606 dense starts.

The [small checks](small.py) compare every window to its reflection on five grids whose rows end partway through blocks. They use the observed minimum and maximum as inclusive cutoffs. A [separate check](proof_check.cpp) exhausts 1,398,101 orders and activations of up to ten signs with intervening zeros. It tests both sharp limits and the endpoint bounds.

The full run regenerates both independent scans and benchmarks, checks the deterministic counters and creates fresh timing files in the current directory. The saved scans use the [tiled exhaustive method](../scale/vector.hpp), which builds masks by enumerating product pairs and visits every start. The [first results](summary.csv) and [repeat results](repeat-summary.csv) are derived from the raw [first timings](measurements.csv) and [repeat timings](repeat-times.csv).
