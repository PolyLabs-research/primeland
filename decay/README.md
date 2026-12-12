# Does the variance prediction improve as the grid grows?

**12 December 2026 · Controlled experiment and proof draft.** Across 20,992 new inputs the average error followed an inverse fourth root of grid size. **A sixteenfold increase in the number of starts roughly halved the mean percentage error.** Each of the 64 matched series improved at every step from one billion to ten trillion starts. Individual cases could still get worse.

![Average percentage error by scale, with reserved forecasts and separate curves for four prime ratios](decay.png)

## What the prediction knows

Take two given odd primes p < q and a value N coprime to both. At each prime, mark positions x where x² − N is a square, including zero. The marks repeat in cycles of length p and q. Count positions marked by both in a window p positions wide. Start the window at each of the H = pq possible places, wrapping round the grid.

We want the **variance** of those counts, a measure of how widely they spread around their mean. The prediction keeps the longer cycle exactly as observed. For the short one it uses only the number of marks, averaging over possible shuffles. This takes one pass over the longer cycle. The [exact reference](../limits/mathematics.md) combines pair counts at every distance in both cycles. All errors below are relative to the exact variance. An error of 0.1% means the predicted variance was off by one part in a thousand.

The [earlier archive check](../limits/README.md#the-stronger-lead-for-primeland) hinted that the error fell with size, but the prime ratios and square classes varied between bands. Here we matched both. The results concern the spread on known grids. They give no direct method of identifying individual extreme windows or recovering unknown factors.

## How much error remained?

| Approximate starts | Cases | Mean absolute error | Median | 95th percentile | Worst | Mean if both cycles shuffled |
|---|---:|---:|---:|---:|---:|---:|
| 1 billion | 4,096 | 0.31288% | 0.24402% | 0.86650% | 1.67815% | 16.44% |
| 10 billion | 4,096 | 0.17827% | 0.13617% | 0.48231% | 1.14951% | 16.31% |
| 100 billion | 4,096 | 0.09872% | 0.07520% | 0.26957% | 0.54554% | 16.33% |
| 1 trillion | 4,096 | 0.05608% | 0.04293% | 0.15332% | 0.38215% | 16.09% |
| 10 trillion | 4,096 | 0.03137% | 0.02436% | 0.08544% | 0.19273% | 16.14% |
| 100 trillion, smaller panel | 512 | 0.01776% | 0.01341% | 0.04843% | 0.09524% | 15.29% |

Keeping the longer cycle gave the closer prediction in 20,828 of 20,992 cases. Across consecutive scales roughly one draw in three got worse when aligned by design slot. The draws at successive scales use different primes and independent remainders. Even between the first and fifth scales, 283 of 4,096 draw slots got worse.

## Forecasts fixed before the last two bands

We fitted the first four scales and saved the [forecasts](forecasts.csv) before measuring the [reserved cases](reserve.csv). One model estimated the exponent from the data. One fixed it at −1/4 and estimated only the multiplier. The flat comparison repeats the previous training mean near one trillion.

| Reserved starts | Flat | Fitted exponent | Fixed −1/4 | Measured |
|---|---:|---:|---:|---:|
| 10 trillion | 0.05608% | 0.03150% | 0.03144% | **0.03137%** |
| 100 trillion | 0.05607% | 0.01721% | 0.01750% | **0.01776%** |

The fixed-exponent forecasts missed the observed mean errors by 0.22% and 1.43% of those means, both inside the planned 15% tolerance. The fitted forecasts missed by 0.43% and 3.06%. The second forecast used the matching 512 inputs per training band. It did not use the ten-trillion measurement.

## Separating size from shape

If the mean error is proportional to H raised to a power, that power is the slope when both axes are logarithmic. The fitted slope through one trillion was −0.24964. On the five fully balanced bands the estimate was **−0.25001**. The middle 95% of 5,000 resampled slopes ran from −0.25365 to −0.24650. A separate fit using actual H, allowing each series its own intercept, gave −0.25039.

| Target q/p | Error at 1 billion | Error at 10 trillion | Fitted slope |
|---:|---:|---:|---:|
| 1.18 | 0.41691% | 0.04308% | −0.24834 |
| 1.60 | 0.35728% | 0.03529% | −0.24997 |
| 2.30 | 0.28422% | 0.02813% | −0.25069 |
| 5.41 | 0.19313% | 0.01897% | −0.25269 |

The closer pairs gave larger errors at each scale. All 16 combinations of ratio and square class improved at each step. Their slopes ranged from −0.25959 to −0.23510. All three [criteria for a decline](plan.md) passed, and the fourth-root checks passed. These finite observations leave open whether the law persists indefinitely.

## Why the longer cycle works

The [proof draft](proof.md) gives two results with different strengths.

* **Exact conditional mean.** Fix the full long remainder and whether the short remainder is square. Average over every possible short remainder in that class. The prediction equals the average of the exact variances. The possible short masks are rescalings of one mask. Each nonzero distance between marks gets used equally often.
* **An upper bound on the mean absolute percentage error.** For p ≥ 1,024 the mean absolute relative error in that same average is at most 6/√q + 4,608/q, expressed as a fraction. This implies an inverse-fourth-root upper bound in H. The proof uses elliptic-curve point counts, multiplicative character sums and a lower bound on the variance of overlapping windows. It gives a conservative bound. It does not establish an exact exponent, the empirical multiplier, or a guarantee for a chosen N. It has not been externally peer reviewed or formally verified.

We also asked whether we could estimate the size of the remaining error without fitting any multiplier. Two cycles of independent fair bits give a root-mean-square error close to p/√(192q) in variance units. In a [separate test on 8,192 fresh inputs](binary.md), the measured root mean square after dividing each error by its predicted scale was **1.017**, compared with a target of 1. The next mathematical question is whether the arithmetic masks have that same leading mean square when averaged over both remainders.

## Design and data

* [Input generator](design.py) and [all inputs](inputs.csv). The 336 prime pairs use 672 different primes, excluding those in the previous 79 variance examples. The first five bands have four ratio targets and all 16 combinations of odd prime remainders modulo 8 per target. Exact ratios cannot repeat for distinct prime pairs. Maximum relative deviations were 0.095% in ratio and 1.94% in H, rounded up.
* For each pair we took 16 draws in each of SS, SN, NS and NN. S means a nonzero square and N a nonsquare at the corresponding prime, reading p first. The 100-trillion extension used four blocks per ratio preserving all combinations modulo 4, and eight draws per square class. [Fit data](fit.csv) and [reserved data](reserve.csv) store H through p and q, the product remainder, the two dilation factors, the totals A and B, the exact sum of squared joint counts and the sum of squared long-cycle window counts. The ratio column is the target multiplied by 100. The band is the target power of ten.
* Each [calculation](scaled.cpp) reuses the two correlation tables per prime. For representative n and multiplier u, the local remainder is n/u². The correlation at distance d then equals the representative's correlation at ud. All sums use integer arithmetic. We calculate each relative error as a rational number before numerical summaries.
* Resampling draws 16 entire series with replacement within each ratio, keeping all five scales and all their draws together. A series fixes the ratio target and the two prime classes modulo 8. The percentile range measures sensitivity to the chosen series. The deterministic prime selection and matched design limit inference about other sources.
* The [plan](plan.md), implementation and [forecast](forecast.py) have local SHA-256 fingerprints. These identify what was fixed at each stage without providing external timestamps. The proof and [binary comparison](reference.md) followed the main experiment.

## Reproduce

From the repository root use Python 3.10+, GNU sha256sum and g++ with C++17 and signed 128-bit integer support. Plotting also uses Matplotlib.

    python3 -B decay/check.py
    python3 -B decay/check.py --sanitize --large
    python3 -B decay/plot.py

The checks audit every input and forecast and test the arithmetic on 640 small sliding scans. The large option rebuilds masks directly at 24 inputs spanning all scales and square classes. The sanitiser option applies address and undefined-behaviour checks to the small scaled engine runs. The [identity tests](identities.py) include 9,428 unit products on small prime pairs, 66 local masks and 8,240 additional short remainders. The [fair-bit checks](check.py) enumerate 332,032 mask pairs.

    python3 -B decay/collect.py fit --full --jobs 4
    python3 -B decay/forecast.py
    python3 -B decay/collect.py reserve --full --jobs 4
    python3 -B decay/report.py
    python3 -B decay/reference.py --full

The full commands rebuild and compare the archived outputs byte for byte in temporary directories. Reduce the job count for the largest grids on machines with less memory.
