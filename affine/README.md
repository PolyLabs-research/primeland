# Can we reuse more of the window map?

**12 December 2026 · Research draft.** A single shift, scaling or reversal cannot improve on [reflection](../stretches/README.md) for a whole map of consecutive window counts. Local repetition still helps. Walking between changes gave the complete histogram **1.91× faster than a reflected sliding scan** and **3.82× faster than a full sliding scan** on nine grids of about ten billion positions each.

![A reflected count sequence with thirteen runs, and the fractions of starts represented on the larger grids](runs.png)

## Where the global symmetry stops

Take two known odd primes p < q, grid size H = pq and a product remainder N coprime to H. A position x survives when x² − N is a square, zero included, at both primes. Let X(x) count survivors in w consecutive positions starting at x, wrapping around H. An affine change of address means multiplying the start by an invertible u and adding v, modulo H.

The [proof draft](proof.md) covers **every width from 2 through H − 2**. Exactly two affine changes preserve every count.

* Keep x.
* Reverse the window by sending x to 1 − w − x.

Even allowing the other map to use a different product remainder gives no further match at these widths. At width one, independent sign flips modulo the two primes do preserve the raw mask. They work again when the window omits just one position, after aligning that omitted position. The proof is open for review and has no external verification.

For example, take p = 7, q = 11 and N = 8. Multiplying by 34 flips the sign modulo 7 and leaves it alone modulo 11. It preserves every individual survivor. At width 7, start 4 has two survivors while its image 59 has zero. If we also change the distance between successive samples from 1 to 34, the match returns. In general two invertible strides t and s can share a map for products N and M if and only if N/t² = M/s² modulo H at interior widths. This follows by dividing the addresses and the square roots by the stride.

### Checks

The [first plan](plan.md) specified all 45 grids with H ≤ 250, all unit products and widths 1 through p. At width p, all **4,604 maps** had exactly two symmetries. The [first census](scan.csv) made 954,577,232 comparisons, including ordered pairs of products at width p for H ≤ 100. The [extended census](wider.csv) covered all widths 1 through H−1 and all ordered pairs of products for H ≤ 100. Its 14,016,330,240 comparisons overlap the first test. Neither found an exception. Both use ordered product pairs to generate survivors and compare counts directly.

## Where local repetition survives

For the rest of the study w = p. Write an address as the two remainders i modulo p and j modulo q. Each j gives a column of p counts, one for each i. The local binary masks a and b give

    X(i,j) = sum over 0 ≤ t < p of a(i+t)b(j+t).

We can recognise equivalent columns from the longer mask alone. Call the p successive bits beginning at j the word for j. The linear map from a word to the p counts is invertible by [independence of translates](proof.md#1-local-masks-have-independent-translates). Rotating the word rotates the counts in the opposite direction. Reversing it reflects them up to a shift since a is even. The converse follows by invertibility. So two entire columns agree up to a shift or reversal exactly when their words do.

Moving from j to j+1 rotates the word if b(j) = b(j+p). Otherwise mark a cut. Let D count these cuts on the cycle of q columns. D is positive and even because the two masks being compared are nonidentical shifts with the same number of ones. Cutting gives D stretches of columns, each stretch using just one rotation class.

### A short certificate for all remaining matches

Suppose all cyclic strings of L consecutive bits in b are distinct, with L ≤ (p+1)/2. If two p-bit words match after rotation, split the rotation into its two unwrapped pieces. At least one has length L or more. Its address in b is unique, so the matching pieces must coincide on the q-cycle. For instance, if the word at z is the word at j rotated left by r and the first piece of length p−r is long enough, then z = j+r modulo q. The remaining r bits force b(j+t+p) = b(j+t) for 0 ≤ t < r. There is no cut between the starts. If the other piece is longer, exchange the words and use p−r instead. A reversal reduces to this argument by replacing j with 1−p−j since b is even.

Consequently there are exactly D rotation classes under this certificate. Reflection pairs the stretches except for two. The reflection of the odd q-cycle has a fixed vertex and a fixed edge. The edge is uncut because its two compared b positions are negatives of one another. The cuts occur in pairs on opposite sides, leaving one stretch around each fixed location. These are distinct since D is positive. Hence there are D/2 + 1 column profiles after reflection. Each of the two fixed profiles needs only (p+1)/2 entries, since an odd p-cycle reflection fixes one position. No profile has a shorter rotation period, since p is prime and a constant word would repeat an L-bit string. This gives **pD/2 + 1** representative entries.

We sorted the actual 64-bit strings without hashing. All q strings were distinct **within each** of the [45 original grids](profiles.csv) and [27 follow-up grids](repeat.csv) from the previous study. The 49,233,726 columns reduce to 12,308,105 profiles. This certificate is sufficient. On smaller grids where it fails, extra matches can occur.

## From columns to runs of unchanged counts

In natural start order, sliding by one gives

    X(x+1) − X(x) = a(x) [b(x+p) − b(x)].

Write A for the number of ones in a. Every remainder pair occurs once, so exactly AD edges change value. Thus the full cycle has AD constant runs. Reflection fixes one start and the opposite edge. That edge cannot change value. Cutting at changes again leaves two fixed runs, so **AD/2 + 1** runs suffice. This formula holds even when the short-string certificate fails.

| Representation | Representatives across 72 grids | Share of all starts |
|---|---:|---:|
| Each start | 21,004,157,256,684 | 100% |
| One per reflected pair, plus fixed starts | 10,502,078,628,378 | 50.00% |
| Column shifts and reversals | 5,251,159,236,561 | 25.00% |
| Constant runs and reflection | 2,625,581,669,749 | 12.50% |

These are alternatives, with totals computed from the local cycles. The fractions measure representative counts. They exclude alignment data and run lengths, and do not measure bytes or elapsed time. No claim of optimal compression is made.

## Does the smaller representation save time?

The [histogram experiment](histogram.md) reused all nine grids near ten billion starts from the second panel. We wanted every frequency, including the middle of the distribution. The [run walk](histogram.cpp) starts at the reflection centre (1−p)/2. It combines packed bits for a and the cuts in b, jumps between set bits and credits the distance travelled to the current count. It doubles the half-cycle histogram then deducts the fixed start once. Worker and word boundaries may split the work. The implementation still reads the packed bits.

| Complete histogram method | Sum of median times | Speed relative to full scan |
|---|---:|---:|
| Sliding scan over every start | 4.774 s | 1.00× |
| Sliding scan with reflection | 2.386 s | 2.00× |
| Run walk with reflection | 1.249 s | 3.82× |

The run walk beat the reflected scan on **9 of 9** grids. All three methods agreed in every bin on all three rounds, across 90,631,267,359 starts. The [6,618 nonempty bins](bins.csv) also reproduce both extreme counts from the previous independent census, the total starts and the sum of all counts. The [raw timings](times.csv) rotate the order across three trials per grid. Times include mask construction, counting and reduction on a Ryzen AI Max+ 395 with 16 OpenMP workers. They exclude compilation and file handling.

These are implementation comparisons on a small panel. The [earlier block tests](../stretches/README.md) can dismiss entire stretches when only the extremes matter. They answer a cheaper question. We have not established a speed gain for that task or for recovering unknown factors.

## Reproduce

From the repository root with Python 3.10+, GNU sha256sum and g++ with C++17, run

    python3 -B affine/check.py
    python3 -B affine/hist.py

The first rebuilds the two affine censuses and both sets of large-grid certificates. It checks every histogram bin on 4,729 small examples against direct window sums and compares rotation classes of the actual columns with those of the words. Of these examples, 395 passed the short-string certificate and 3,022 had extra local matches. The second checks the saved timings and histograms. For a fresh timed run with Bash and OpenMP, and to draw the figure with Matplotlib, run

    python3 -B affine/hist.py --full
    python3 -B affine/plot.py

The benchmark defaults to CPUs 0–15. Adjust OMP_NUM_THREADS and OMP_PLACES together if necessary. The rerun compares the new histogram file byte for byte and leaves the recorded results unchanged.
