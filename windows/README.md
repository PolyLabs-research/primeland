# Jumping to a window of midpoint weights

**12 December 2026 · Research draft.** We can count the exact distribution of weights in an arbitrary interval without constructing the preceding pattern. The method is particularly useful when the starting address counts **survivors**, the positions left after deleting zeros. A short interval specified by its original coordinate is cheaper to scan directly.

There is also a limit to what this reveals. Across every starting position in each of our 12 examples near a trillion, survivor count explained over **99.9997%** of the variation in the total weight of 64 raw positions. In each example at least **99.945%** of all windows of 64 consecutive survivors contain only weight 4. Both results concern the [midpoint model](../proof.md). Neither measures recovery on unknown products.

![Setup-inclusive gain for survivor addresses rises to 42 times near a billion. Raw-window mass varies by around 22 percent while the residual after counting survivors falls with size.](windows.png)

## Two ways to ask

Let H = pq, with distinct primes 5 ≤ p < q, and take a product remainder N coprime to H. At midpoint x the weight is the number of ordered pairs with that product, equivalently the number of solutions of d² = x²−N modulo H. Positive weights are 1, 2 or 4. Their sum over a cycle is (p−1)(q−1). We call that sum **mass** and the number of survivors L.

* **Raw** starts at a zero-based midpoint and includes the requested number of raw positions.
* **Rank** starts at a zero-based survivor and includes the requested number of survivors. Its physical span runs from the first through the last survivor inclusive. Empty positions between them count towards the span.

Both requests wrap around and can cover several cycles. The [query tool](query.cpp) returns the endpoints, counts at each weight including zero, density, mass and mean positive weight. From the repository root, for example,

    g++ -std=c++17 -O3 windows/query.cpp -o /tmp/primeland-window
    /tmp/primeland-window 77 1 rank 22 7
    /tmp/primeland-window 1000038271417 352058951251 rank 76705779134 15625631250

The second query skips 76,705,779,134 survivors. The requested 15,625,631,250 entries run from raw midpoint 306,821,810,153 to 369,324,237,506. They include **2** weights of one, **132,929** of two and **15,625,498,319** of four, with 46,876,796,104 empty positions in between. The total mass is 62,502,259,136. The tool accepts either mode, primes up to two million, 0 < N < H and nonnegative starts and widths up to 10¹⁵. It returns aggregate counts, not the full sequence.

## How the index works

Write R(z) for the number of survivors before z. The [rank method](../speed/README.md) writes x = a+pj and counts permitted j for each surviving a modulo p. Each surviving residue b modulo q gives j = (b−a)/p modulo q. A prefix table of b/p modulo q makes an interval count constant work per a. Therefore one R costs O(p) after O(p+q) local setup and storage.

Only two local residues at most have weight 1 at either prime. Count, before z, the survivors hitting such a root at p and the survivors hitting one at q. Call the counts A and B. The same interval calculation, with the primes interchanged as needed, now visits at most four rows. Let C count the simultaneous hits. Their at most four positions follow directly from the Chinese remainder theorem. The prefix counts are

    weight 1       C
    weight 2       A + B − 2C
    weight 4       R(z) − A − B + C
    weight 0       z − R(z).

Subtract two prefixes, adding whole cycles as needed. For a survivor address i we first estimate z = floor(iH/L) and compute R(z) exactly. If R(z) ≤ i we count forward starting at z. Otherwise count backwards starting before z. After at most p+q raw steps the [implementation](windows.hpp) falls back to binary search for the largest x with R(x) ≤ i, which is the required survivor since R(x+1) must then exceed i. The final rank is known, so no further full prefix count is needed. Only the first and last entries need locating. The estimate affects time only. Worst-case work per survivor endpoint is O(p+q+p log H).

## Timings

Each row averages the median of five rounds per input across 12 cases, including trial division of H, local tables, allocations, counting and cleanup. The scan is given the raw starting position directly for raw requests. For survivor requests it folds both ranks towards the closer end by reflection and finds them in one packed scan. The comparison uses local tables on both sides. It excludes building a full H-position directory for repeated requests.

| Prime sizes | Approx. H | Request | Scan, ms | Index, ms | Scan / index |
|---|---:|---|---:|---:|---:|
| Comparable | 1 million | 64 survivors | 0.0335 | 0.00768 | 4.36× |
| Comparable | 100 million | 64 survivors | 2.32 | 0.129 | 18.0× |
| Comparable | 1 billion | 64 survivors | 21.22 | 0.505 | 42.0× |
| Comparable | 1 billion | L/16 survivors | 21.09 | 0.533 | 39.6× |
| Comparable | 1 billion | H/16 raw | 3.90 | 0.478 | 8.17× |
| Comparable | 1 billion | 64 raw | 0.155 | 0.487 | 0.32× |
| Fixed 11 | 1 million | 64 survivors | 0.334 | 0.458 | 0.73× |
| Comparable | 1 trillion | 64 survivors | — | 18.74 | — |
| Comparable | 1 trillion | L/16 survivors | — | 19.51 | — |

The [repeat run](repeat_summary.csv) gave 42.3× for 64 survivors near a billion. With setup paid once, that same comparison averaged 20.96 ms per scan against 0.0495 ms per index query on the first run. For 64 raw positions the prepared scan wins easily. The index does unnecessary work in that case. At the two largest sizes we ran direct comparisons only for short raw requests. No speed ratio is inferred elsewhere.

We used [known moduli and product remainders](../speed/inputs.txt) and [new random starts](cases.py), with four prime pairs and three nonconstant square-status classes per size. SS denotes a square at both primes, SN at the smaller only, NS at the larger only. The [plan](plan.md) and [inputs](inputs.txt) were hashed locally before timing. The measurements cover these cases on one machine. The 12 requests per size and width do not sample every possible start.

[The harness](bench.cpp) rotates method order after a warm-up. Repeated queries vary the starting index within larger batches. Large requests use one call per round. The clock excludes generation and output. Both timing runs used a single thread pinned to logical CPU 7 on an AMD Ryzen AI Max+ 395 with g++ 13.3.0, C++17, -O3 -march=native. [Full summary](summary.csv) · [Window data](windows.csv) · [Per-input medians](paired.csv).

## What varies across all starting positions?

The following calculations were developed after examining the timings. They use every cyclic start for each chosen H,N, including windows that overlap.

### Raw positions

Let W(x) be the weight and U(x) its indicator of being positive. For each start add up the next 64 values of W and U to get mass and survivor count. We can compute their means, variances and covariance without visiting H starts. For functions F,G taken from W,U, consider

    C(F,G,d) = Σ over x modulo H of F(x) G(x+d).

Each function is a product of its local functions. By the Chinese remainder theorem this sum is the product of the two corresponding sums at p and q. Also C(F,G,−d) = C(F,G,d) by reflection. Expanding two width-k window sums and summing their product over all starts therefore gives

    k C(F,G,0) + 2 Σ from d=1 to k−1 of (k−d) C(F,G,d).

At k = 64 this costs O(64(p+q)). [Integer sums](moments.cpp) precede [normalisation](moments.py). In the 12 comparable-prime cases near a trillion, the standard deviation of window mass ranged from 21.59% to 21.70% of its mean. The squared correlation with survivor count was at least 0.9999971. Simply multiplying count by the cycle's mean positive weight gave root mean square error below 0.037% of mean window mass in every one of these cases.

As a control, randomly permute the raw weights, preserving all counts. The expected window variance is k(H−k)/(H−1) times the population variance of a single weight, by sampling without replacement. The actual window variance divided by this reference lay between 0.9939 and 1.0045 in those 12 cases. This tests variance at one width. Other dependencies or unusual tails could remain. With 11 fixed near a million, squared correlation ranged from 0.9235 to nearly one. [All moment results](moments.csv).

### Surviving positions

Let E be the number of survivors of weight below four. A square at p contributes two roots, a nonsquare none. If the root counts are u and v, the number of weight-four entries is

    L − E = ((p−1−u)/2) ((q−1−v)/2).

Each exceptional entry belongs to at most k distinct cyclic windows of k survivors. Hence **at least max(0,L−kE) starts give only fours**, regardless of clustering. For comparable growing primes, E/L is O(1/p+1/q). At fixed k the fraction of windows containing any exceptional entry tends to zero. This argument does not require scanning or estimating correlations.

For completeness, let μ be the mean positive weight and f = (L−E)/L. In our panel μ > 2, so only weight four lies above the mean. Average the absolute deviations of all k-entry sums from kμ and divide by kμ. The result lies between

    2 max(0,1−kE/L) (4−μ)/μ    and    2 f (4−μ)/μ.

Positive and negative deviations have equal total magnitude. Counting the windows of all fours gives the lower bound. The triangle inequality applied to individual weights gives the upper bound. The [bounds table](bounds.csv) uses k = 64. Its smallest guaranteed fraction of all-four windows near a trillion is 0.9994551, rounded down. In short, much of the raw variation disappears once every window is required to contain the same number of survivors.

## Checks and reproduction

The [separate audit](audit.cpp) constructs local weights by enumerating ordered pairs and counts sorted sums of two projected sets. It verifies each histogram and the ranks and positivity of both returned endpoints for all 540 timed windows, including the largest. [Small tests](small.py) check 19,266 requests against full ordered-pair lists, covering empty and constant cases, edge positions, wraparound and widths up to 10¹⁵. The all-start calculation agrees with brute force for all 204 unit products across moduli 35, 77 and 143.

On Linux with Python 3.10 or later and g++, the first command checks the saved results. The second collects new timings in a fresh directory. Omit the CPU option to use the first available logical CPU.

    python3 -B windows/run.py
    python3 -B windows/run.py --cpu 7 --time /tmp/primeland-window-run

The [first](times.txt.gz) and [second](repeat.txt.gz) archives contain zero-based input ID, method, round, calls and elapsed nanoseconds for the batch. Methods 0 and 1 are one-off scan and index, 2 and 3 are prepared scan and index. The optional figure uses Matplotlib via `python3 -B windows/plot.py`. The implementation reuses the [local and rank routines](../speed/period.hpp) from the period study.
