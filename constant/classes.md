# Can two local counts predict the four class averages?

**Additional experiment · 12 December 2026.** The [derivation of 192](proof.md) averages equally over the four square classes. The class averages differ more from the leading formula than their combined average does on the large grids. We asked whether each prime alone can explain its share of the difference.

## The rule

Use $L=p^2/(192q)$. Let $M_{ij}$ be the mean squared variance error over all inputs whose status is $i$ at $p$ and $j$ at $q$. Each letter is S for square or N for nonsquare. We want to predict the four ratios $M_{ij}/L$.

At prime $r$, take the two sums of squares already available from the [local pair counts](computation.md#one-mask-per-square-class). Subtract the nonsquare sum from the square sum and divide by $r^2$. Call this $d_r$. Use $s_{\mathrm S}=1$ and $s_{\mathrm N}=-1$. The proposed estimate is

$$
\widehat{M_{ij}/L}=1+s_i d_p+s_j d_q .
$$

Why this choice? The diagonal entry of the normalised covariance $A_r$ for a **single** class is twice its local sum of squares divided by $r^2$. Its difference from the mixed diagonal is exactly $+d_r$ or $-d_r$. The estimate keeps the two individual shifts. It omits their product, the interactions between distinct distances and the common finite correction. Each shift cancels when all four classes are averaged.

The score for a class is the difference between its measured ratio and the estimate. We take the root mean square of those differences, giving each class on each grid equal weight. We report this score in parts per million of $L$. The comparison predicts 1 for every ratio. Both use the same denominator, including after the correction.

## Exploratory finding

We chose the rule after seeing the [original 32 grids](population.csv). It improved the four-class score on all 32. Over the 128 estimates the score fell from 65,173 to 35,182 parts per million. Thirteen individual estimates worsened. On the four trillion-scale grids it fell from 986.42 to 12.66 parts per million. Both findings are exploratory.

## A separate check

We fixed the [additional plan](class-plan.md) and [scoring code](contrast.py) with [local hashes](class-plan.sha256) before generating the [20 additional populations](additional.csv). These hashes record the files used. There was no independent timestamp. The two targets were at least a tenfold reduction in the pooled score and improvement on at least 18 grids.

| Target q/p | Grids | Predict 1, ppm | With two shifts, ppm | Reduction factor |
|---:|---:|---:|---:|---:|
| 1.01 | 4 | 4,440.64 | 183.82 | 24.16 |
| 1.39 | 4 | 2,477.22 | 166.37 | 14.89 |
| 1.99 | 4 | 4,208.58 | 83.70 | 50.28 |
| 2.01 | 4 | 4,316.59 | 108.21 | 39.89 |
| 8.00 | 4 | 4,643.70 | 51.91 | 89.46 |
| **All** | **20** | **4,093.04** | **128.75** | **31.79** |

Both targets held. All 20 grid scores improved. Of the 80 individual class predictions, 79 improved and one got worse. For $(98\,009,784\,081)$ the SS discrepancy rose from 53.32 to 77.07 parts per million. The largest corrected discrepancy on any class was 405.97 parts per million rounded up.

The extra grids have smaller primes between 60,000 and 99,000. These results concern estimates of class averages. They give no corresponding speedup or error reduction for a single input. The next mathematical question is whether the two local shifts leave only a term of order $1/p$ in each normalised class mean, particularly the interaction that changes sign when either class is switched.

## Reproduction

From the repository root, run the first command for the saved figures or the second to regenerate the integer table in a temporary directory and check it byte for byte.

    python3 -B constant/contrast.py
    OMP_NUM_THREADS=16 python3 -B constant/contrast.py --full

The additional table uses the same columns as the main one. Its band is zero because selection was by smaller prime. The target100 column gives the target prime ratio multiplied by 100.
