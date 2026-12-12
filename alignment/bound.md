# When is a whole group safe to skip?

**Follow-up after the location study.** Ranking groups misses some extreme windows. A bound can rule them out with certainty. This test only needs the binary masks, their periods and two integer thresholds. Its guarantee applies to the count of surviving midpoints in a window of width p.

Write X(y) for that count at start tq+y, with t fixed. Write v(y) for the number permitted by q alone and a, b for the p and q masks. Extend the masks periodically. When the window moves one place, the entering position and the leaving position have the same p residue. Put

    δ(y) = b(y+p) − b(y)
    v(y+1) − v(y) = δ(y)
    X(y+1) − X(y) = a(tq+y) δ(y).

Every change in X is therefore either zero or the corresponding change in v. We can bound all possible paths through a group even without knowing which changes occurred.

## Proof

In a group G of w starts let u begin at zero and increase by |δ(y)| at each step. Define D(y) = 2X(y) − v(y). Because 2a−1 is always +1 or −1,

    |D(y+1) − D(y)| = |δ(y)|.

Summing between any two starts i and j in the group gives

    |D(i) − D(j)| ≤ |u(i) − u(j)|.

Let S be the exact sum of X in G, computed by the [correlation](README.md#computing-the-means) over the two masks. For each i in G put

    F(i) = w v(i) − Σⱼ v(j)
    R(i) = Σⱼ |u(i) − u(j)|.

Sum the two-sided inequality over j and rearrange to obtain

    2S + F(i) − R(i) ≤ 2w X(i) ≤ 2S + F(i) + R(i).

The smallest F−R and largest F+R depend only on the q mask and the group boundaries. We reuse them for all p rows. If 2S + min(F−R) exceeds 2w times the sparse cutoff, no start in the group is sparse. If 2S + max(F+R) is below 2w times the dense cutoff, no start there is dense. Both tests are strict because equality at a cutoff counts as an event. The proof is deterministic and assumes no independence.

Only differences of v occur, so we can subtract the first v in each group. Since u is nondecreasing, moving from index i−1 to i, with indices starting at zero, adds (2i−w)(u(i)−u(i−1)) to R. This computes all bounds for the q cycle in linear time once the sums are available.

## Choosing a group length

We tried the 32 groups from the ranking test first. Their length grows roughly like q. The distance allowance can then be much larger than the distance to the thresholds. After seeing this failure we chose a group length on the scale of the square root of p, the scale suggested by the spread of a shuffled count. This is a design choice, with no optimality claim. Set

    B = ceiling(q / floor(√p)).

Partition each row at floor(jq/B). Each group has at most floor(√p) starts. We counted how many starts belonged to groups certified clear of **both** extremes, then checked every unresolved group separately for each extreme.

| H near | Fixed 32 groups | New groups per row | New share certified clear | Starts still in play |
|---|---:|---:|---:|---:|
| 100 million | 71.951% | 123–217 | 99.584% | 9,982,935 |
| 1 billion | 8.232% | 217–385 | 99.729% | 65,119,496 |
| 10 billion | 0% | 384–683 | 99.614% | 926,558,725 |

Of 266,415,197,046 starts, **265,413,535,890** were certified clear of both extremes in the second test. The share was at least 98.58% on every individual grid. An unresolved group may contain no events. The fraction certified depends on the data and cutoffs. There is no universal 99% guarantee.

[Implementation](bound.cpp) · [Counts for both group choices](bound.csv) · [Measured times](bound_times.csv)
