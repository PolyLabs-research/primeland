# Where are unusually sparse or dense windows?

**12 December 2026 · Exploratory study.** A short window of midpoint positions often looks much like a shuffle. A window spanning a whole prime cycle has far fewer extreme counts. We can also predict where the remaining extremes concentrate.

For a window of width p on a grid of size H = pq, with p < q, rank starting positions using only the cycle at q. Across **72 new patterns** the lowest-scoring 1% of starts contained **12.17% of sparse windows**. A separate selection of the highest-scoring 1% contained **11.87% of dense windows**. The events are rare even in the selected sets. Of the starts selected on each side, only 0.372% and 0.468% respectively met the threshold.

![At width p extreme windows occur much less often than after a global shuffle. Selecting one percent of starts using the longer cycle finds around one in ten extremes on fresh grids.](tails.png)

These are statements about where a **known midpoint map** is thin or crowded. They do not show that a hidden factor is more likely to be recovered, that one can skip the other positions safely, or that ordinary primes cluster this way.

## What counts as extreme?

Use two distinct odd primes p < q and a product remainder N coprime to H. A raw midpoint x survives when x²−N is a square, including zero, modulo both primes. The [previous window study](../windows/README.md) found that the number of survivors accounted for nearly all the variation in total weight at large comparable primes. Here we count survivors in k consecutive raw positions, wrapping at H.

Let A and B be the numbers of locally permitted positions modulo p and q. There are L = AB survivors. Under a uniform global shuffle, a window is a sample of k distinct positions out of H, of which L are occupied. For each pattern and width choose the largest sparse cutoff and the smallest dense cutoff with respective tail probabilities at most 1%. Count observations at or beyond each cutoff. Integer counts mean the two probabilities can be different and smaller than 1%. An extreme sparse window may still contain many survivors.

We fixed the [main design](plan.md), [frequency follow-up](follow.md) and [location follow-up](locate.md) locally before each respective run. Each follow-up was motivated by the preceding results. These are separate exploratory panels without external preregistration.

## 1. Width matters

The first panel uses 108 previously studied patterns, with 780 combinations of pattern and width. Of the 108 patterns, 84 use comparable primes and 24 have p = 11. SS means N is square at both primes, SN at the smaller only, NS at the larger only.

Here are mean frequencies in the twelve comparable-prime examples near H = 10¹². Each column is a percentage of all starts. The width-20 row is exact. Other observed entries in this table are estimates.

| Width | Sparse | Global shuffle | Dense | Global shuffle |
|---|---:|---:|---:|---:|
| 20 | 0.3165% | 0.3171% | 0.3928% | 0.3942% |
| 64 | 0.4336% | 0.4318% | 0.9014% | 0.9105% |
| 1,024 | 0.8958% | 0.8783% | 0.7896% | 0.8413% |
| Half p, rounded down | 0.3495% | 0.9956% | 0.4354% | 0.9945% |
| p | 0.0661% | 0.9968% | 0.0596% | 0.9962% |
| q | 0.0079% | 0.9974% | 0.0069% | 0.9975% |

At width 20 the sparse event here means no survivors at all. We saw little excess of completely empty windows. At width p both observed tails fell below the global shuffle in **all 84 comparable-prime cases**, across seven size bands. The fixed-11 cases illustrate why absolute width alone can mislead. At H near a million and width 64 the dense frequency averaged 0.074% against 0.656% globally shuffled.

[All thresholds and rates](tails.csv) · [Group means](summary.csv) · [Empty counts and observed ranges](empty.csv). Minima and maxima are sample extrema where method is S. Empty-window shuffle probabilities are tabulated only for widths up to 1,024.

### Why the whole-cycle effect is expected

A second control shuffles the p and q cycles independently and then repeats each exactly. In a window k = tp + r, the p cycle admits m = tA plus the number in a simple sample of r out of p positions. Conditional on m, the overlap is a sample of m out of q with B successes, because all q coordinates are distinct for the tested widths k ≤ q. At k = p the p side always contributes exactly A. A source of fluctuation has disappeared.

We compute this mixture, the global shuffle and a control preserving the actual p cycle in [laws.py](laws.py). To evaluate many conditional tails efficiently, use the waiting time to a given success. The probability that exactly i positions precede success number t+1 is proportional to

    choose(i,t) × choose(q−1−i,B−t−1).

Summing this distribution on either side of m gives the required tails. The code builds probabilities from adjacent ratios at a mode, omitting terms below 10⁻³⁰ of the peak on either decreasing side. These are numerical evaluations of finite distributions. The cutoffs are checked for separation from 1% and the laws are checked against small exact enumerations.

## 2. The longer cycle predicts how often extremes occur

At width p, keeping the p cycle fixed cannot change the shuffled prediction because every window uses all p residues. The reverse control preserves how the survivors sit in the **q cycle**. For each starting residue y modulo q let v(y) count q survivors in the next p positions. Randomise only the p cycle. Given v, the overlap is a sample of v positions from p, with A successes. Average these probabilities over y.

We predicted this change would at least halve the mean absolute error of the tail frequencies relative to shuffling both cycles. The [fresh panel](fresh.csv) has 32 new prime pairs and 192 patterns. For each pair and square status we used two products with the same remainder at q and different remainders at p. We sampled 262,144 starts independently per pattern.

| Frequency prediction | Mean absolute error, percentage points |
|---|---:|
| Global shuffle | 0.9370 |
| Shuffle both cycles | 0.04080 |
| Keep the q cycle | 0.00422 |

Keeping q reduced mean absolute error by **89.65%** relative to shuffling both cycles. It improved 352 of 384 pattern-and-tail estimates. The reduction was 88.85% on the sparse side and 90.42% on the dense side. These errors average the absolute difference on each pattern before aggregation, so opposite errors cannot cancel.

An independent [ordered-pair census](census.csv) then checked all **532,849,209,528 starts** on 144 of these patterns through the ten-billion band. The reduction against exact frequencies was **91.15%**. The trillion band remains sampled. [Sample summary](fresh_summary.csv) · [Census summary](census_summary.csv).

## 3. Which starting positions should we inspect?

There is a reason to use the q score even without shuffling. Hold y fixed. Exactly p raw starts have residue y modulo q. They cycle through **every** starting residue modulo p once by the Chinese remainder theorem. Each of the v(y) permitted q offsets is therefore occupied exactly A times over those starts. The actual conditional mean is exactly

    mean survivor count given y = A × v(y) / p.

This proves that sorting whole residue classes by v ranks their mean counts exactly. It does not prove that the most extreme individual windows lie in the same order. We tested that separate prediction.

We froze the rule on [24 additional prime pairs](locations.txt), with three products per pair. On each grid choose the floor of q/100 residues with the smallest scores for sparse windows and the same number with the largest scores for dense windows. Ties favour smaller residues. Select all p starts belonging to each chosen residue. We predicted at least 5% of the events on each side would be found. The full enumeration covered 266,421,960,444 starts across the 72 patterns.

| H near | Sparse events found | Dense events found |
|---|---:|---:|
| 100 million | 10.10% | 10.88% |
| 1 billion | 9.00% | 9.34% |
| 10 billion | 12.44% | 12.03% |
| All events pooled | **12.17%** | **11.87%** |

Each selection covered 0.9996% of starts overall. Of 81,435,278 sparse starts we caught 9,911,002. Of 105,011,105 dense starts we caught 12,466,102. The pooled rates give more influence to large grids and those with more events. Giving each pattern with events equal weight yields **9.52% sparse and 9.50% dense**. Every pattern with events beat uniform selection. One pattern had no sparse events. [Results by pattern](locations.csv) · [Pooled and equal-weight results](location_summary.csv).

The [first calculation](locate.cpp) constructs the two cycles by ordered pairs. The [replay](replay.cpp) constructs them by counting squares, rebuilds the raw occupancy in blocks and independently sorts the scores. It also checks the conditional mean identity at every q residue. Both implementations agree on every count.

## Sampling and checks

A census here counts overlapping windows and gives a fraction of starts on that grid. Its size is not a count of independent experiments. In the main panel [counts.cpp](counts.cpp) uses a full sweep through the 10⁷ band. At width 20 it handles all sizes exactly. For each subset T of the 20 offsets count how many local starts contain every offset in T. Multiply the two counts, then sum over subsets of size j. The result is the sum of choose(X,j) over all starts, where X is the survivor count. Triangular inversion gives the histogram. Direct sweeps and this calculation agree wherever both ran.

For other widths above that band the sampler draws 262,144 uniform starts with replacement per pattern. A raw start maps to one pair of local phases. Packed bit intersections count all requested widths at once. Reusing starts makes the width estimates dependent. For scale, an event with probability 0.01 has sampling standard error about 0.019 percentage points per pattern, and one with probability 0.0001 about 0.002 percentage points. These estimates say nothing about generalising to other prime pairs. The preserved-cycle controls are expectations over shuffles, not confidence limits.

## Reproduce

From the repository root with Python 3.10 or later and assertions enabled, verify the input hashes, small independent enumerations and all CSVs against the saved counts. Add the second command for full C++17 regeneration, including the large scans, with g++ and OpenMP.

    python3 -B tails/run.py
    OMP_NUM_THREADS=16 python3 -B tails/run.py --full

The raw counts are [primary](main.txt.gz), [fresh](fresh_counts.txt.gz), [census](census_counts.txt.gz) and [location](located.txt). Histogram rows record method, pattern ID, width and count-frequency pairs. E is exact, S sampled, P and Q are local counts and A the separate all-start audit. Location rows give ID and total and selected events for sparse, then dense. The [optional plot](plot.py) uses Matplotlib.
