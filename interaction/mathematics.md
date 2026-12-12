# A map made of reduced distance ratios

**Derivation and scope.** Sections 1–2 are exact identities. Section 3 gives a growth law for the squared weights. Section 4 states the statistical assumption needed to turn those weights into a prediction about prime pairs. No independence assumption is used to measure an interaction or its approximations.

## 1. Separate the joint effect

Take odd primes $p<q$. The [earlier study](../constant/proof.md) measures the variance of counts in windows of width $p$ on a grid of $pq$ starts. At each prime $r$ a position $x$ passes if $x^2-N$ is a square modulo $r$, including zero. The count uses positions passing at both primes. The predictor keeps the longer mask and averages over shuffles of the shorter mask with the same number of marks. Let $M_{ij}$ be the mean squared difference of the actual and predicted variances over inputs $N$ of square status $i$ at $p$ and $j$ at $q$. Write S for a nonzero square and N for a nonsquare in the subscripts. Put

$$
L=\frac{p^2}{192q},\qquad
I=\frac{M_{SS}-M_{SN}-M_{NS}+M_{NN}}{4L},\qquad J=\sqrt{pq}\,I.
$$

The alternating signs remove any term depending on just one status, as well as any common shift. In particular, the shared correction and both local shifts from the earlier study cancel. Positive $I$ means the two matching groups have a higher average squared error than the two mixed groups. Scaling to $J$ gives large and small grids a more comparable influence.

For each prime, calculate the two integer correlations $H_{r,i}(t)$ as in the [population counter](../constant/computation.md#every-remainder-without-visiting-every-window). Explicitly, for a representative input of status $i$, let $C(d)$ count ordered pairs of marked positions at shift $d$ and $A$ be the number of marks. Define

$$
v_i(d)=4\left(C(d)-\frac{A(A-1)}{r-1}\right),\quad
H_{r,i}(t)=\sum_{u=1}^{(r-1)/2}v_i(u)v_i(tu).
$$

Opposite shifts have equal counts. Every input in the same class occurs once by dilating the representative over these half shifts. Write $D_r(t)=H_{r,S}(t)-H_{r,N}(t)$. Then $D_r(t)=D_r(-t)=D_r(1/t)$ by permutation in the sum. Division inside $D_r$ means multiplication by the modular inverse at $r$.

Taking the signed combination of the four earlier population sums gives the integer

$$
W=\sum_{1\le d,e<p}(p-d)(p-e)D_p(e/d)D_q(e/d),\qquad
I=\frac{3W}{p^4q(p-1)(q-1)}.
$$

The normalisation follows by dividing each earlier raw sum by $64p^2q^2((p-1)/2)((q-1)/2)$ to get its class mean, then by $4L$. The target calculation sums the triangle of distances, giving the diagonal once and each other pair twice. It does not use a predicted value for the mean square.

## 2. Collect every multiple in one operation

For a pair of distances, order the smaller first and divide both by their greatest common divisor. Call the result $(a,b)$, where $1\le a\le b<p$ and $\gcd(a,b)=1$. Every pair $(ka,kb)$ has the same argument in both $D$ functions. Every such $k$ is invertible at both primes because $kb<p$. The other order gives the same contribution by reciprocal symmetry.

With $n=\lfloor(p-1)/b\rfloor$ and $m=1$ for $a=b=1$, otherwise $m=2$, the total weight is

$$
w_p(a,b)=m\left(np^2-p(a+b)\frac{n(n+1)}2
+ab\frac{n(n+1)(2n+1)}6\right).
$$

This sums $m(p-ka)(p-kb)$ over all $k$ from 1 to $n$. Write $Z_r(t)=D_r(t)/r^{3/2}$. Then

$$
J=\sum_{\substack{1\le a\le b<p\\(a,b)=1}}
c_{pq}(a,b) Z_p(a/b) Z_q(a/b),\qquad
c_{pq}(a,b)=\frac{3q\, w_p(a,b)}{p^2(p-1)(q-1)}.
$$

The approximation $J_B$ retains all terms with $b\le B$. The first term alone is the exact diagonal. At $B=p-1$ every term is present. At $B=64$ there are 1,260 terms irrespective of $p>64$. These terms involve long as well as short distances. For example, $400:600$ contributes to $2:3$.

## 3. The squared weights have a logarithmic law

Let $F_{pq}(B)=\sum_{b\le B}\sum_a c_{pq}(a,b)^2$ with the same coprimality convention. Uniformly for $1\le B<p<q$,

$$
F_{pq}(B)=\frac{19}{3\zeta(2)}\log B+O(1),\qquad
\zeta(2)=\sum_{j\ge1}j^{-2}.
$$

**Proof.** For $b>1$ put $u=a/b$. On $0\le t\le1$ the function $(1-ut)(1-t)$ decreases from 1 to 0. The right endpoint sum with spacing $b/p$ differs from the integral by at most $b/p$, extending the function by zero beyond 1. The integral is $(3-u)/6$. Thus

$$
c_{pq}(a,b)=\frac{3-u}{b}+O(1/p).
$$

The normalising factors $p/(p-1)$ and $q/(q-1)$ each differ from 1 by $O(1/p)$. Summing the errors in the squares costs $O(\sum_{b\le B} b(1/(bp)+1/p^2))=O(1)$. The diagonal is also bounded.

For $g(t)=(3-t)^2$, the integral on the unit interval is $19/3$. The sum of $g(j/m)$ over $1\le j\le m$ is $(19/3)m+O(1)$ by the same monotonicity argument. To keep just coprime pairs, use inclusion–exclusion on their common prime divisors. Its coefficients $\mu(d)$ are zero for repeated prime factors and $(-1)^k$ for products of $k$ distinct primes, including $\mu(1)=1$. Putting $b=dm$, $a=dj$ gives

$$
\sum_{b\le B}\frac{1}{b^2}\sum_{(a,b)=1}g(a/b)=
\sum_{d\le B}\frac{\mu(d)}{d^2}\sum_{m\le B/d}
\left(\frac{19}{3m}+O(1/m^2)\right).
$$

The inner sum equals $(19/3)\log(B/d)+O(1)$ by integral comparison. The sum of $(\log d)/d^2$ converges and the tail of $\sum d^{-2}$ past $B$ is $O(1/B)$. Finally $\sum\mu(d)/d^2=1/\zeta(2)$ by multiplying the absolutely convergent series and summing over divisors. This proves the formula.

Consequently a fixed cutoff retains a vanishing **fraction of the squared weight** as $p$ grows. For $0<\alpha<1$, the fraction for $B=\lfloor p^\alpha\rfloor$ tends to $\alpha$. The smallest $B$ reaching a fixed fraction $\alpha$ satisfies $\log B=\alpha\log p+O(1)$, by bracketing the target between consecutive cutoffs. There are $\sum_{b\le B}\varphi(b)$ terms, where $\varphi(b)$ counts integers from 1 to $b$ coprime to $b$. This count is $B^2/(2\zeta(2))+O(B\log(2B))$ by the same inclusion–exclusion applied to $\sum_{d\le B}\mu(d)\lfloor B/d\rfloor(\lfloor B/d\rfloor+1)/2$. In particular a half-weight calculation uses order $p$ terms after the local tables have been built.

## 4. What needs testing

If the products $Z_p(a/b)Z_q(a/b)$ at distinct reduced ratios behave as uncorrelated, mean-zero variables with unit second moment, squaring the sum makes all the cross terms vanish in expectation. This suggests two predictions,

$$
\operatorname{RMS}(J)\ \approx\ \sqrt{F_{pq}(p-1)},\qquad
1-\frac{\sum(J-J_B)^2}{\sum J^2}\ \approx\
\frac{\sum F_{pq}(B)}{\sum F_{pq}(p-1)}.
$$

For a collection of grids the first prediction uses the square root of the **average** of their full squared weights. In the second prediction each sum runs over the grids. The ratio on the right is a ratio of model second moments. It need not equal the expectation of a sample ratio.

There are reasons for caution. At one prime, different fractions may have the same remainder up to sign and inversion. All terms at one prime come from the same two masks. The arrays have exact sum constraints. Neither independence nor a uniform guarantee for any individual grid follows from section 3.

The empirical tests are of aggregate signs, squared errors and scales. A sharp test of the model would measure cross terms within and between denominator ranges at a fixed prime. A coherent contribution of many small cross terms could change the law for the actual interaction.

## 5. Choosing a cutoff without any masks

The budget uses only $p$. The factor $3q/(p^2(p-1)(q-1))$ cancels in a fraction of squared weights for one grid. For $b>1$ write $w_p(a,b)=A_b+C_b a$. From section 2, with $t=n(n+1)$,

$$
A_b=2np^2-pbt,\qquad C_b=bt(2n+1)/3-pt.
$$

The sum of coprime numerators is $b\varphi(b)/2$ by reflection. Their sum of squares is

$$
U_b=\frac{b^2\varphi(b)}3+\frac b6\prod_{\ell\mid b,\ \ell\ {\rm prime}}(1-\ell).
$$

For the last identity expand $\sum_{d\mid b}\mu(d)d^2\sum_{j=1}^{b/d}j^2$. The cubic, quadratic and linear terms respectively give the first term above, zero and the second term above. Therefore the increment in the raw squared weight at $b$ is exactly

$$
\varphi(b) A_b (A_b+bC_b) + U_b C_b^2 .
$$

At $b=1$ use the square of $p(p-1)(2p-1)/6$. A sieve computes the two multiplicative factors for all denominators. One linear pass per $p$ gives all cumulative weights. For the 80% rule take the first index whose cumulative weight times five is at least four times the full weight. The decision uses no observed interactions, prime masks or fitted coefficients.

## 6. Reproduction and integer bounds

[The first counter](pair.cpp) builds each local table once, using the previous two integer transforms. It takes the exact difference of the square and nonsquare correlations. Before accumulating in signed 128 bits it checks the product of the largest local magnitudes times the sum of all ordered weights, $(p(p-1)/2)^2$. This also bounds any partial sum in absolute value. The inner short weight times the short correlation is checked separately against signed 64 bits.

[The larger counter](bigger.cpp) keeps signed quotients and remainders in base $2^{40}$ and uses Python integers for recombination. The local tables satisfy $|D_r|\le8r^2$ by the checked seed energies. For the direct calculation $p<230000$, $q<1250000$, so the short weighted term is below $8p^3$ and a partial row is at most $64p^4q^2$, within signed 64 and 128 bits respectively. The sum of absolute high parts is below $64p^6q^2/2^{40}$ and the sum of absolute low parts below $2^{40}(p^2+p^3)$.

For the ratio calculation, including the archive, $p\le10^6$, $q\le2.4\cdot10^6$, and $B\le30000$. Each raw weight is at most $2p^3/b$, so all weights sum to at most $2Bp^3$. The expanded weight calculation keeps even its intermediate sums and products within signed 64 bits using $bn\le p$. The corresponding high and low accumulators are bounded by $128Bp^5 q^2/2^{40}$ and $2^{40}\cdot2Bp^3$, respectively, both within signed 128 bits.

[Independent checks](check.py) use complete sliding window walks for the smallest primes, binary rotations followed by explicit dot products for the distance ratios, and comparisons against earlier class sums. The 120 fresh larger pairs get a new direct calculation. On the last 24 examples the exact totals come from the earlier files and only the approximations are new. Every raw column from whole onwards is in the integer units of $W$. The selectable map uses $J$ rounded to six decimals for display. All reported scores use unrounded values.
