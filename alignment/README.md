# Where two prime cycles line up

**12 December 2026 · Exploratory study.** A window and its neighbour share all but one position. That gives us two ways to find unusually sparse or dense windows in a known map.

* **To find most extremes quickly**, rank short runs of neighbouring starts by their exact mean survivor count. With about 1% of starts per side, we found **99.86% of sparse windows and 99.89% of dense ones**. Using just the longer cycle found 10.66% and 9.40% on the same grids.
* **To find every extreme**, use the [bound on changes in the count](bound.md). On these 72 grids it ruled out both extremes for **99.62% of starts**. Calculating the bounds takes work. The full timing comparison below includes it.

![A row of actual counts and group means follows the same broad peaks. Means of 32 groups per row locate nearly all extremes across 72 grids.](alignment.png)

## What we counted

For two distinct odd primes p < q and a product remainder N coprime to H = pq, a midpoint x survives if x²−N is a square, including zero, modulo both primes. Let a and b be the two repeating lists of zeros and ones recording the respective tests. X(x) counts survivors from x through x+p−1, wrapping round H.

For each map, imagine shuffling its H positions uniformly and counting the survivors in p of them. We use the largest lower and smallest upper integer cutoffs whose respective tail probabilities are at most 1% under this shuffle. We include the cutoffs themselves. See the [previous study](../tails/README.md) for the calculation. An unusually sparse window can still contain thousands of survivors.

The [plan](plan.md) and [inputs](inputs.txt) were fixed locally before scoring. We used 24 fresh prime pairs, eight per scale, with three products per pair. SS means the product is square at both primes, SN at p alone and NS at q alone. The census covers all **266,415,197,046 cyclic starts**. These windows overlap heavily. Counts describe this panel without treating the starts as independent samples.

## Ranking short runs

Write a start as x = tq + y with 0 ≤ y < q. The previous rule ranks y by the number of permitted q positions in a window and takes every t for each chosen y. The new rule divides each row t into B groups using boundaries floor(jq/B). It ranks all pB groups together. Each selection takes exactly p floor(q/100) starts, separately at the sparse and dense ends. Ties favour earlier starts, or smaller y for the previous rule. We take the first part of the final group if needed.

**Capture** measures the fraction of all events we found. **Precision** measures the fraction of selected starts that qualified. The table pools counts across grids.

| Score | Sparse capture | Dense capture | Sparse precision | Dense precision |
|---|---:|---:|---:|---:|
| Longer cycle alone | 10.66% | 9.40% | 0.44% | 0.39% |
| Mean, 8 groups per row | 98.19% | 96.77% | 4.05% | 4.06% |
| Mean, 32 groups per row | **99.86%** | **99.89%** | 4.12% | 4.19% |
| Shift p by floor(p/2) in the 32 scores | 4.22% | 3.56% | 0.17% | 0.15% |
| One central window per group, 32 groups | 99.70% | 99.58% | 4.11% | 4.17% |

The 32-group mean more than doubled capture and beat the longer cycle on all 72 grids on each side. Giving every grid equal weight gave 99.983% sparse and 99.966% dense capture against 10.483% and 9.928%. The shift control preserves the distribution of group scores but assigns them to different rows. Its collapse shows how much the correct alignment matters. Even the central window works well. We used the earlier centre for even group lengths.

The 32-group ranking missed **152,024 of 109,772,063** sparse starts and **124,273 of 111,630,860** dense starts. Grid 50 accounted for 97.44% of sparse misses and grid 53 for 88.78% of dense misses. The worst individual capture was 99.37% sparse and 98.76% dense. The exact bound addresses this limitation.

[Per-grid counts](counts.csv) · [Results by scale and rule](summary.csv)

## Does the arithmetic order matter?

When a window advances, the entering and leaving positions have the same p residue. If y is the starting residue at q, then

    X(x+1) − X(x) = a(x) [b(y+p) − b(y)].

Counts therefore change by at most one per step. To check whether a special arithmetic arrangement was necessary, we [added a control](control.md) after seeing the main results. We independently shuffled both local masks three times on each of the 24 smallest grids, retaining the two periods and the same cutoffs. With 32 groups the [shuffled cycles](shuffled.csv) gave **99.38% sparse and 99.37% dense capture**, compared with 99.87% and 99.54% on the original grids in that band.

High capture survives the loss of the arithmetic ordering. This supports an explanation based on the shared positions in neighbouring windows and the repeated cycles. The control leaves both features in place. It does not isolate their individual effects.

## Computing the means

For a group of starts l ≤ y < r in row t, let d = tq modulo p. Position j contributes once for each window covering it. For l ≤ j ≤ r+p−2 its multiplicity is

    m(j) = min(r,j+1) − max(l,j−p+1).

Collect the permitted contributions by their residue s modulo p. The sum over the group is then

    f(s) = Σ over j ≡ s (mod p) of m(j)b(j)
    S(d) = Σ over s of a(d+s)f(s).

As t runs through the rows, d visits every residue. A cyclic correlation computes all p sums for one group index together. [The implementation](score.hpp) reverses f and uses an integer number theoretic transform, which multiplies polynomials modulo 998244353. It checks that even the largest possible sum, (r−l)(p+1)/2, fits below this modulus. Ranking compares integer scores on a common denominator. No fitted parameters or observed tail labels enter the calculation.

This computes summaries of **all starts** from the known masks. The selection budget counts starts checked individually. It is neither a limit on information read nor a claim about recovering an unknown factor.

## What it costs

![The share safely skipped stays above 99% with shorter groups. Exact counting is faster on the largest timed pair.](bound.png)

Here are elapsed seconds on one pinned core of an AMD Ryzen AI Max+ 395. Each band uses its first prime pair and all three product classes. We took the median of three runs per case, rotating order, then the median of the three cases. Inputs include p, q, N and both cutoffs. The times include constructing both masks, allocation, scoring, selection and checking both tails. They exclude generating the inputs and the independent audit.

| H near | Longer cycle | 8 groups | 32 groups | Full scan in ranking test | Exact bound | Full scan in bound test |
|---|---:|---:|---:|---:|---:|---:|
| 100 million | 0.0090 | 0.0049 | 0.0157 | 0.0552 | 0.0818 | 0.0552 |
| 1 billion | 0.0978 | 0.0258 | 0.0768 | 0.5512 | 0.6374 | 0.5512 |
| 10 billion | 0.7112 | 0.1296 | 0.2865 | 5.5637 | 3.0046 | 5.5538 |

The first three columns allow misses. The longer cycle is cheap to score but selecting dispersed runs costs time to check. With 32 groups the ranking and checks together took about one nineteenth of the scan time on the largest timed pair.

The last two columns compare **exact** counts in a separate follow-up. We used groups of at most floor(√p) starts to keep the uncertainty in the bound small. More groups require more correlations. The bound was slower at the two smaller sizes and **1.85 times as fast** at the largest timed pair. Both versions of the bound, including the earlier fixed 32 groups, matched the full census on every grid. The totals were 109,772,063 sparse starts and 111,630,860 dense starts. Each skip is justified by the inequality in the [proof](bound.md).

The timing sample covers only one prime pair per band and one implementation of a rolling scan. The choice of shorter groups followed the failure of the fixed bound. A fresh panel covering different prime ratios would test where the time saving persists. These measurements concern counting extremes on a supplied grid. They give no speed estimate for finding factors or predicting ordinary primes.

## Reproduce

From the repository root, use Python 3 and a C++17 compiler with OpenMP. NumPy and Matplotlib are needed only for the plot.

    OMP_NUM_THREADS=12 python3 -B alignment/run.py
    python3 -B alignment/plot.py

The [runner](run.py) checks the saved inputs, scores, counts and summaries. It validates selection against direct window sums on [four small grids](small.py). On the [full panel](experiment.cpp) it generates scores from square tests and checks every group against an enumeration using ordered product pairs. It compares ranks by cross multiplication, checks the exact budget and counts selected events a second way during the census. The bound check also compares each inequality against every window of the small examples. It verifies both saved experiments against the full counts.

For fresh timings on Linux, append `--time 7` to the first command, replacing 7 with an available CPU. This writes two new CSV files in the current directory. The archived [ranking times](times.csv) use method numbers 0 through 5 for the longer cycle, 8 means, 32 means, shifted means, centre and full scan. The [bound times](bound_times.csv) use 1 for the shorter groups and 0 for the full scan. Timings depend on the machine and system load.
