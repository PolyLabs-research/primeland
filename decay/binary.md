# Predicting the size of a miss

This is a separate follow-up to the controlled experiment. We asked whether the arithmetic masks give errors on the same scale as an elementary random model, without fitting a constant. We fixed the [comparison](reference.md) after seeing the main slopes and before scoring the additional 8,192 examples.

## A reference calculation for fair bits

Replace each prime mask by an independent cycle of fair bits. On each realisation compute $V$ and its prediction $V_0$ using the realised totals. Here we study $\Delta=V-V_0$ in variance units. The main experiment scored $|\Delta|/V$. The choice of units matters.

The distance identity in [section 2](proof.md#2-why-the-prediction-is-the-exact-conditional-mean) holds for arbitrary binary masks, using their actual totals. In a cycle of odd length $r$ write a fair bit as $(1+\epsilon_j)/2$, with independent signs $\epsilon_j$. Put $U_d=\sum_j\epsilon_j\epsilon_{j+d}$. Expanding $C_f(d)$ gives a term independent of $d$ and $U_d/4$. The average of $C_f$ over the nonzero shifts is exactly $c_f$ for each realisation. Thus $D_f(d)=(U_d-\overline U)/4$, where the bar averages over those shifts.

In the average of $U_d U_e$, every sign must appear an even number of times. For nonzero $d,e$ this requires either the same ordered edge twice or the reverse edge. Each contributes $r$ for the matching shift, so after centring,

$$
\mathbb E D_f(d)D_f(e)=\frac r{16}
\left(\mathbf 1_{d=e}+\mathbf 1_{d+e=r}-\frac{2}{r-1}\right).
$$

For $1\le d,e<p$ let $w_d=p-d$. Put $S=\sum w_d^2=p(p-1)(2p-1)/6$ and $L=\max(0,2p-q)$. Squaring the distance identity and using independence gives $1/(64pq)$ times the sum of $w_d w_e$ multiplied by the two bracketed expressions at $p$ and $q$.

The terms using the constant $-2/(q-1)$ drop out since the bracket at $p$ sums to zero against $w_e$ for every $d$. Indeed $w_d+w_{p-d}=p$. In the product of the two pairs of indicators only the common diagonal survives. The reverse diagonals are distinct and neither meets the main diagonal since both primes are odd. The sum of the weights on $d+e=q$ is $\sum_{j=1}^{L-1} j(L-j)=(L^3-L)/6$. The result is

$$
R^2=\mathbb E\Delta^2=\frac{1}{64pq}
\left[S-\frac{2}{p-1}\left(S+\frac{L^3-L}{6}\right)\right]
\ \sim\ \frac{p^2}{192q}.
$$

This formula is exact under the fair-bit model. The [test code](check.py) exhaustively checked all 332,032 pairs of binary masks at lengths (3,5), (5,7), (5,11) and (7,11).

## Testing the reference on arithmetic masks

We then used [128 further prime pairs](reference.csv) and divided each signed variance error by its own $R$. If this scale is well calibrated in aggregate, the root mean square of these ratios should be near one. We took the next unused primes allowed by the controlled design. Both size bands include the same four ratios, sixteen prime residue blocks and four square classes. Each class has sixteen draws per prime pair.

| Approximate starts | Cases | RMS of Δ/R | Mean Δ/R | Within R | Within 2R |
|---|---:|---:|---:|---:|---:|
| 10 billion | 4,096 | 1.0206 | 0.0065 | 66.89% | 94.95% |
| 1 trillion | 4,096 | 1.0134 | 0.0284 | 67.16% | 95.39% |
| Combined | 8,192 | **1.0170** | 0.0174 | 67.03% | 95.17% |

The overall result met the 5% tolerance. Grouping by target ratio, the RMS values were 1.010, 1.021, 1.022 and 1.015 in increasing ratio order. The fair-bit calculation gives a useful numerical scale on this panel. The experiment neither establishes a normal distribution nor proves that the constant 192 applies asymptotically to arithmetic masks.

The comparison is about the size of the error left **after** keeping the longer cycle. Shuffling both cycles to predict the full variance generally performed much worse. To reproduce this check use the [reference script](reference.py).
