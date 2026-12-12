# How the full averages were calculated

The [proof](proof.md) supplies the formula to test. The [counter](population.cpp) uses the masks directly. Its input is two known odd primes $p<q$ and a flag requesting either the full calculation or just the two local diagonals.

## One mask per square class

For a prime $r$, write $m_r=(r-1)/2$. Choose a primitive root $g$, an element whose powers run through every nonzero remainder. To check it, factor $r-1$ by trial division and test $g^{(r-1)/l}\ne1$ for each of its distinct prime factors $l$. The seeds $n=1,g$ represent squares and nonsquares respectively.

For each seed build the binary mask by marking $(u+n/u)/2$ for every nonzero $u$ in the field. Compute pair counts at every shift with the earlier [integer convolution](../limits/moments.cpp). Form the array $v(d)=4D_n(d)$, subtracting $r+1$ from four times the pair counts for a square seed and $r-3$ for a nonsquare seed. Store one value per pair of opposite shifts. Each class has zero sum.

The columns pS, pN, qS, qN in both tables give $\sum_{d=1}^{m_r}v(d)^2$ for the respective seeds. The sum of the two columns for a prime equals $G_r$ of the proof, since $4n/d^2$ visits each nonzero remainder exactly once across the two seeds and half the shifts. For the [three large cases](large.csv) we stop here and apply (5). The [separate evaluation](diagonal.py) of (6) is checked against the measured sums.

## Every remainder without visiting every window

To obtain the full averages, order the shifts by powers of $g$, identifying $d$ with $-d$. This turns multiplication by a fixed nonzero remainder into a cyclic shift of an array of length $m_r$. Compute its unnormalised cyclic correlation for each class $i$,

$$
H_{r,i}(t)=\sum_{u=1}^{m_r} v_i(u)v_i(tu).
$$

Here $t$ is a nonzero remainder. The shift in array indices is the exponent of $t$ modulo $m_r$. For a uniform input from class $i$, the product $D_n(d)D_n(e)$ has expectation $H_{r,i}(e/d)/(16m_r)$, because dilating the seed runs over exactly the required class.

In [population.csv](population.csv) columns SS, SN, NS and NN contain the integers

$$
W_{ij}=\sum_{d,e=1}^{p-1}(p-d)(p-e) H_{p,i}(e/d)H_{q,j}(e/d).
$$

Use the inverse of $d$ at the appropriate prime in each factor. The first letter refers to $p$. Compute the upper triangle once and double its contribution off the diagonal. By equation (1), each class mean square is $W_{ij}/(64p^2q^2 m_p m_q)$. Their average is the full answer. The table size is independent of the number of admissible $N$ per grid. Work is $O(p^2+p\log p+q\log q)$ after choosing the generators, with linear working memory for fixed worker count.

## Integer arithmetic

The additive transform uses modulus 469762049, greater than the largest possible binary pair count. The multiplicative correlations use moduli 469762049 and 998244353, padding to a power of two and folding the linear result back onto the cycle. The code checks primality and root orders. Signed reconstruction uses the Chinese remainder theorem. Every correlation has magnitude at most the seed energy by Cauchy–Schwarz. The counter checks that energy is below $4r^2$, well below half the product of the moduli at the full calculation limits.

For the full sum $p\le10^6$, $q\le2.4\cdot10^6$. The product of one weight with a short correlation is at most $4p^3$, within signed 64 bits. A row before its outer weight is at most $16p^4q^2\le9.216\cdot10^{37}$ in absolute value, within signed 128 bits. The code splits it into quotient and remainder at $2^{40}$ before applying that weight. The sum of the doubled outer weights is below $p^2$. The diagonal products are at most $16p^2q^2$ and their weights sum to $S<p^3$. Hence even the sum of absolute high parts is bounded by $16(p^6+p^5)q^2/2^{40}<8.4\cdot10^{37}$, and the low parts by $2^{40}(p^2+p^3)<2^{101}$. Carries fit comfortably. Python combines the two parts into an arbitrary precision integer. For the larger local calculations $r\le 2^{25}$, the transform length is at most $2^{26}$. The norm bounds in section 3 of the proof, applied to a point mass, already give $G_r\le(r+2\sqrt r+1)^2$, well within signed 64 bits.

## Independent checks

* For each of the 45 pairs of odd primes through 31, [check.py](check.py) walks all $pq$ starts of each admissible input. It computes the shuffled prediction from sliding long-mask window totals. It compares all four class means as exact fractions with the counter.
* For those pairs and five more up to $(257,523)$ it computes the correlations with binary rotations, a direct product sum and both full shift loops. It also checks the closed expression for the fair-bit weight.
* For each odd prime through 257 it checks the local convolution, the covariance identity for the main term and the two double sums including their boundary corrections. The slower check for every odd prime through 10,000 uses binary rotations for the local energy.
* [study.py](study.py) checks input order and primality, equations (4) and (5) on all 32 measured pairs, and the diagonal formula on both tables. Square roots in upper bounds are rounded up using integer square roots on a grid of spacing $10^{-18}$. [compare.py](compare.py) rounds displayed interval endpoints outwards. Decimal ratios are for presentation. Exact quantities are recoverable from the integer tables.
