# Why the variance error has a 192 in it

**12 December 2026 · Proof draft and exact population checks.** The constant from the [earlier random-bit model](../decay/binary.md) carries over to our arithmetic masks when we average over both prime remainders. The draft also gives a finite guarantee for every larger grid, even when the two primes are very different in size. It has not been externally peer reviewed or formally verified.

![Absolute deviation in parts per million on 32 measured grids and bounds on three larger ones. On one trillion-scale grid the four classes miss by between 728 and 1,480 parts per million in opposite directions. Their average misses by 4.43.](constant.png)

## What is being predicted?

Take two known odd primes $p<q$. At each prime mark the positions $x$ where $x^2-N$ is a square, including zero. Count how many positions pass both tests in a window of width $p$. Move the window through all $pq$ starts. The variance $V$ measures the spread of these counts.

The predictor $V_0$ keeps the longer cycle and the number of marks in the shorter cycle. It averages the variance over all shuffles of the shorter cycle. We ask how large the resulting error usually is. For each input $N$ we square the difference between the true and predicted variances. We then average over **every** remainder $N$ coprime to $pq$. Call this mean square $M$.

The [derivation](proof.md) gives

$$
M=\frac{p^2}{192q}\left(1+O(1/p)\right).
$$

More concretely, the relative distance of $M$ from $p^2/(192q)$ is at most **48 divided by the smaller prime** for $p\ge10\,000$. For $p$ above 48 million this guarantees agreement within one part per million, whatever the larger prime. The guarantee applies to the formula for $M$. Errors on individual inputs can be much larger.

## Where the number comes from

Two positions a distance $d$ apart can appear together in $p-d$ places inside the window. Squaring these weights and summing gives about $p^3/3$. That is the **3**.

For the **64**, separate the count of square roots from the extra mark where the square is zero. After centring, the main part at each prime rescales lengths by a fixed amount. Its covariance has the same shape as the one for fair bits. The two covariance factors contribute $1/16$ each, and squaring the two directions of a distance contributes 4. Together that gives $4/16^2=1/64$. The two factors combine to give $1/192$.

The zero correction has structure of its own. For primes $r$ leaving 1 or 3 on division by 8, one term depends on the representation $r=a^2+2b^2$ through $a^2-2b^2$. At the other odd primes it vanishes. The leading constant follows without this evaluation. To sharpen the remainder, [section 6](proof.md#6-the-diagonal-correction) converts the remaining sum to one evaluated by [Evans and Greene](https://mathweb.ucsd.edu/~revans/EG_Hiroshima.pdf). A direct comparison using binary masks agreed at all **1,228 odd primes through 10,000**.

## All inputs on 32 grids

The [plan](plan.md) selected four prime ratios at each of eight sizes. The exact calculations cover **4,069,769,120,200** input remainders across the 32 grids. The [method](computation.md) combines whole classes of inputs using correlations. A separate walk through every start of every input on 45 small grids agreed for all four classes, covering 9,428 inputs.

These are the eight largest exact comparisons. Each signed entry is one million times the difference of a ratio from one. The first uses $M$ divided by $p^2/(192q)$. The second divides $M$ by the exact finite prediction for independent fair bits. The last column gives the largest absolute departure of any one class from the leading formula, in the same units.

| Approximate starts | p | q | Leading, ppm | Fair bits, ppm | Largest class difference, ppm |
|---|---:|---:|---:|---:|---:|
| 10 billion | 91,529 | 108,089 | −55.927 | −11.685 | 9,367.827 |
| 10 billion | 79,769 | 127,649 | +38.411 | +83.092 | 4,301.353 |
| 10 billion | 66,337 | 152,617 | +131.611 | +184.382 | 6,450.622 |
| 10 billion | 43,049 | 232,937 | +273.209 | +354.539 | 3,437.663 |
| 1 trillion | 915,601 | 1,080,433 | −4.431 | −0.006 | 1,480.199 |
| 1 trillion | 797,281 | 1,275,569 | +1.424 | +5.894 | 685.422 |
| 1 trillion | 662,513 | 1,523,801 | +10.046 | +15.329 | 1,634.409 |
| 1 trillion | 431,929 | 2,336,801 | −14.635 | −6.532 | 1,135.810 |

On the first trillion-scale grid, splitting inputs by whether they are squares at each prime gives **+1,480, +728, −759 and −1,467** parts per million. The four equally sized classes give **−4.43** together. The finite fair-bit formula happens to come closer on this grid. On the next two the leading formula comes closer.

## How far can we take it?

Beyond the exact panel we calculated just the local sums at each prime. The [sharper interval](proof.md#5-a-sharper-finite-interval) then bounds the missing interactions. These are deterministic bounds under the proof, rounded outwards, with no sampling assumption.

| Grid starts | p | q | Possible difference from leading formula, ppm |
|---:|---:|---:|---:|
| 10,000,128,500,333 | 2,500,009 | 4,000,037 | −1.376 to +10.973 |
| 100,000,136,500,027 | 8,000,009 | 12,500,003 | −2.180 to +1.742 |
| 1,000,001,227,774,303 | 31,000,003 | 32,258,101 | −0.360 to +1.029 |

The [comparison table](comparison.csv) leaves unmeasured values blank. The raw [whole-population sums](population.csv) and [larger local sums](large.csv) are integers. The eight largest exact grids reuse the first prime pair at each target ratio in the corresponding bands of the earlier reference study.

## What remains open?

The [earlier experiment](../decay/README.md) measured the **mean absolute percentage error** on individual variances. Here we use the **mean squared difference in variance units**. Taking the square root gives a scale of $p/\sqrt{192q}$, which can grow in absolute terms. This result alone does not establish the exact rate for percentage error, a distribution of errors or a way of recovering an unknown factor.

## How much can we explain within one square class?

A [separate test](classes.md) uses just the two local differences between square and nonsquare sums of squares. On 20 additional grids the discrepancy in predicting the four class averages fell from 4,093 to 129 parts per million on a root mean square basis. **All 20 grid scores improved, and 79 of 80 individual class estimates improved.** The question now is whether the remaining interaction admits a uniform bound of the same order as the mixed average.

## Reproduce the results

From the repository root with Python 3.10 or newer, g++ with OpenMP and, for the plot, Matplotlib, run

    python3 -B constant/check.py --sanitize --diagonal
    python3 -B constant/compare.py --check
    python3 -B constant/contrast.py
    python3 -B constant/plot.py

For a full recomputation of both integer tables in a temporary directory, run

    OMP_NUM_THREADS=16 python3 -B constant/study.py --full

The [plan hashes](plan.sha256) include the earlier data and code used here. The [method hashes](method.sha256) cover the grid generator, integer counter, local evaluation and source of the three larger grids. The proof of the sharper correction and the extra bounds were developed during the work. They were outside the initial leading-term test.
