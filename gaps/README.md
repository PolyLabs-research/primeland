# Can the gaps between changes help us jump ahead?

**12 December 2026 · Exploratory study.** The most useful information is where the count **could** change. We can read those positions from the longer prime cycle alone, then use a small group of bits from the shorter cycle to decide which changes actually happen. This built complete window histograms **3.03× faster** than the [previous run walk](../affine/README.md) on nine new grids near ten billion starts. On one grid near a trillion, the gain was **3.73×**.

History gave very little help guessing the next change. Even a rule chosen with all the answers in hand gained only 7,381 correct decisions over 21 trillion starts when restricted to the previous 15 change flags.

![Gap frequencies and measured speed relative to the run walk](gaps.png)

## What changes?

The two distinct odd grid primes p < q are given, H = pq, and N is a product remainder coprime to H. Let a(x) and b(x) indicate whether x² − N is a square, including zero, at p and q respectively. A position survives when both indicators equal one. X(x) counts the survivors in p consecutive positions starting at x, wrapping round H. The histogram records how many starts have each value of X.

Sliding the window removes one term and adds one. Since a repeats after p positions,

    X(x+1) − X(x) = a(x) [b(x+p) − b(x)].

Call the bracket δ(x) and put d(x) = |δ(x)|. The change flag is a(x)d(x). A gap is the distance from one flagged edge to the next. Over all H starts each pair of prime remainders occurs exactly once. Hence there are AD changes, where A and D are the numbers of ones in a and d respectively.

### The gap list has no shorter exact period

The set of changes in remainder coordinates is the Cartesian product of the two supports. Both are nonempty proper subsets. For a this follows from the [local counts](../affine/proof.md#1-local-masks-have-independent-translates). For d it follows because b is nonconstant, p generates the q-cycle and the number of changes along a binary cycle is even while q is odd.

Any translation preserving the change set must preserve its projection onto each coordinate. A nonzero shift at a prime runs through every residue, so it cannot preserve a nonempty proper subset. Therefore such a translation is zero modulo both primes. If the cyclic gap list repeated early, the sum over one repeat would give a preserving translation strictly between 0 and H. This proves that all AD gaps are needed for one full period. Short local matches remain possible.

## Exact short-pattern counts without visiting all starts

At each local start record the next 16 bits of a or d, earliest bit first. The full flag word is their bitwise AND. Any start in one cycle occurs once with each start in the other. For a set S of required one-bits, count local words containing S. Multiply these two counts to get the number of full words containing S. Recover the count of each exact word by subtracting contributions from strict supersets.

The [implementation](patterns.cpp) adds counts from the companion with one extra bit, one bit at a time, then undoes the additions by subtraction after multiplication. For length k this costs O(p + q + k·2^k) operations for machine-word keys. Testing [44 small grids](small.py) gave identical counts for every word to those obtained by summing the windows directly.

We used the [first 45 grids](patterns.csv) and [next 27 grids](repeat.csv) from the earlier study. There were 5,251,163,339,354 changes among 21,004,157,256,684 starts. The mean gap was almost exactly four.

| Gap observation | Observed share of changes | Independent flags at each grid's measured rate |
|---|---:|---:|
| Two successive gaps equal, both at most 7 | 14.03178% | 14.03160% |
| Gap exceeds 15 | 1.33460% | 1.33620% |

For change rate r the independent gap probability at length j is r(1−r)^(j−1). The first comparison sums its square for j = 1,…,7, since a 16-bit word can see both gaps in full through length 7. We weighted grid predictions by their numbers of changes. The observed closeness is a descriptive comparison. It does not prove independence. See [additional checks](details.csv).

### How much do the previous 15 flags tell us?

For every grid and each possible history, choose the more frequent next flag using the **whole** grid. This gives an exact upper bound on correct guesses by any fixed lookup rule using that history on that grid. Always guessing no change already gets nearly 75% right. The gain in ordinary accuracy is tiny.

| Starts per grid | Grids | Starts assessed | Additional correct guesses | Starts with only one possible next flag in the grid |
|---|---:|---:|---:|---:|
| 10 billion | 27 | 270,650,066,331 | 7,212 | 60,049 |
| 100 billion | 27 | 2,706,343,262,001 | 169 | 13,146 |
| 1 trillion | 18 | 18,027,163,928,352 | 0 | 936 |

A better probability estimate can leave the most likely answer unchanged. The average information about the next bit across grids fell from 0.000449 bits in the smallest band to 0.000044 in the largest. The [tables](patterns.csv) report this as the mutual information between the 15-bit history and the next bit, using empirical word frequencies. The test covers unsigned flags over 15 positions. Longer histories, signed changes and direct access to the cycle coordinates are separate questions.

## An exact jump

1. Reflect the q columns around j = (1−p)/2 modulo q. Process this column and the next (q−1)/2 columns, over all p starting phases. A reflected column has the same histogram because reversal permutes its p phases. Double the result and deduct the first column once.
2. Mark the sites where δ is nonzero. A group ends immediately after its eighth marked site, at 64 positions, or at the end of the retained columns, whichever comes first.
3. A group with k marked sites has only 2^k possible activation patterns. For each, store its net change and the number of visits to each relative count **before** making each step. The interval between consecutive activated sites contributes its entire length in one go.
4. For each starting phase, extract just the k relevant bits from a rolling 64-bit word of a using the processor's bit-extract instruction. Use those bits to select the entry. Add its relative frequencies at the current count and advance by the stored net change.

Why are eight histogram bins enough? The eighth possible change, if present, happens on the last edge and only affects the next group. At most seven earlier edges affect counts inside. Even allowing any activation pattern, the range from all possible falls to all possible rises spans at most eight integers. A frequency fits in a byte since the group length is at most 64. The code widens the bytes for addition, periodically flushing partial sums into 64-bit counters.

Across the 13 timed grids, the [groups](layout.csv) averaged 16.004 positions, with a maximum of 50. The 64-position cap is a computational bound. Nothing here assumes that all natural gaps are short. Each group still reads a packed word for each phase. The implementation also builds the table for all groups in advance. At the largest size its 11,979,521 entries took about 183 MiB at 16 bytes per entry, excluding spare capacity and other buffers.

## Timings and checks

The [original plan](plan.md) used nine grids near ten billion positions. We then added [four larger cases](larger.md) with the same code. The fixed-eight method uses the same column ordering, bit extraction and histogram updates as the jumps, but stops after eight positions. Comparing these two methods isolates the effect of the grouping rule more closely than comparing with the earlier run walk.

| Scale | Grids | Previous run walk | Fixed eight positions | Jump groups | Speed vs run walk |
|---|---:|---:|---:|---:|---:|
| 10 billion | 9 | 1.309 s | 0.615 s | 0.432 s | 3.03× |
| 100 billion | 3 | 4.297 s | 2.146 s | 1.274 s | 3.37× |
| 1 trillion | 1 | 15.075 s | 7.339 s | 4.038 s | 3.73× |

Jump groups won on all 13 grids. Against fixed eight alone they saved 29.8% of the primary panel time. The larger panels are too small to establish a scaling law. All 13,176 occupied bins over 1,402,705,830,153 starts matched the untimed full sliding reference in every trial. We checked total frequency and the first moment pAB, where B is the number of ones in b. Every surviving position occurs in p windows.

The first attempt [stopped on a mismatch](correction.md) caused by a short initialisation buffer. We corrected it and reran all nine grids. The corrected version passed address and undefined-behaviour checks on 64 small grids covering all four local square classes. The [benchmark](bench.cpp) reuses the published scan and run walk. Each of three rounds rotates the timed order, and each cell in the table sums the per-grid medians. Measurements include building masks and tables, initial counts, counting, reduction and cleanup. Compilation, file output and the reference scan are outside the timer. Hardware was a Ryzen AI Max+ 395 with 16 OpenMP workers.

[Primary times](times.csv) · [Primary bins](bins.csv) · [Larger times](large-times.csv) · [Larger bins](large-bins.csv)

This is a full-histogram comparison on known grids. It gives no measured improvement for extreme-only queries or recovery of unknown factors. A useful next test is to build a bounded number of groups at a time, discard their tables after using them across all phases and measure both peak memory and runtime.

## Reproduce

From the repository root on Linux with Python 3.10+, g++ with C++17 and OpenMP, Bash, GNU sha256sum and an x86 processor supporting AVX2, BMI2 and population count, run

    python3 -B gaps/run.py
    python3 -B gaps/small.py --sanitize
    python3 -B gaps/run.py --full
    python3 -B gaps/plot.py

The first command rebuilds the pattern and layout tables, checks the saved measurements and runs the small cases. The second needs the address and undefined-behaviour sanitiser runtimes. The third also repeats all 13 full scans and timed comparisons, checking the resulting histograms byte for byte in a temporary directory. It defaults to CPUs 0–15. Adjust OMP_PLACES and OMP_NUM_THREADS together if necessary. The plot uses Matplotlib. The [inputs](inputs.txt) and [larger inputs](larger.txt) use the earlier eight-field format. The last two fields are unused for complete histograms.
