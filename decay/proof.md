# A conditional error bound for the longer-cycle prediction

**Proof draft, 12 December 2026.** The following argument was developed after the [controlled experiment](README.md). It has not been externally peer reviewed or formally verified. It gives a one-sided rate for the same mean absolute relative error measured there. The numerical constants are deliberately loose.

## 1. Statement and two kinds of averaging

Let $p<q$ be odd primes, $H=pq$, and $N$ a unit modulo $H$. At each prime mark the positions $x$ for which $x^2-N$ is a square, including zero. Name the two binary masks $a,b$ and their totals $A,B$. Let

$$
X(x)=\sum_{i=0}^{p-1}a(x+i)b(x+i), \qquad V=\operatorname{Var}_x X(x).
$$

The variance here is over all $H$ starting positions with equal weight. The prediction $V_0$ is the expected variance after uniformly shuffling the short mask while keeping $A$ and the entire long mask. It is the earlier [short-mask formula](../limits/mathematics.md#how-much-can-we-predict-from-the-longer-cycle-alone).

Now fix **every detail of the longer cycle**, by fixing $N\bmod q$. Fix also whether $N\bmod p$ is a nonzero square or a nonsquare. In this note $\mathbb E$ averages over the $(p-1)/2$ possible remainders in that one class at $p$. By the Chinese remainder theorem each determines a unique $N\bmod H$ under the fixed condition at $q$. Both $A$ and $V_0$ are constant in this average.

**Claim.** For every such pair of odd primes, $\mathbb E V=V_0$. When $p\ge1024$ we also have

$$
\mathbb E (V-V_0)^2 \le \frac{9p^2}{64q}, \qquad
\mathbb E\left|\frac{V_0}{V}-1\right|
\le \frac{6}{\sqrt q}+\frac{4608}{q}.
$$

These are fractions before multiplying by 100. Since $q^{-1/2}=(q/p)^{-1/4}H^{-1/4}$, the mean relative error is $O(H^{-1/4})$ uniformly for $q>p$ in this range. This permits a faster decline. No matching lower bound, universal constant for the observed errors, or pointwise rate for a selected remainder follows. The bound concerns the variance of the width-$p$ count, with both primes supplied.

## 2. Why the prediction is the exact conditional mean

For a mask $f$ at a prime $r$ write $L=\sum_x f(x)$ and set

$$
C_f(d)=\sum_x f(x)f(x+d),\quad c_f=\frac{L(L-1)}{r-1},\quad D_f(d)=C_f(d)-c_f.
$$

Arguments wrap modulo $r$. The sum of $D_f$ over nonzero shifts is zero, since each ordered pair of distinct marks occurs once. At zero put $Z_f=D_f(0)=L(r-L)/(r-1)$. For these masks $L=(r\pm1)/2$ and $Z_f=(r+1)/4$, as seen in section 3.

For a fixed representative $n$ of the chosen short class, the possible short remainders are $n/u^2$ as $u$ runs through the nonzero residues at $p$, each twice. The corresponding mask is $a_u(x)=a(ux)$ where $a$ now denotes the representative's mask. This follows by multiplying the square test by $u^2$. Consequently $C_{a_u}(d)=C_a(ud)$. For any nonzero $d$, averaging over $u$ gives exactly $c_a$, the pair count expected after a uniform shuffle. In particular this works even for classes where the dilations produce very few different masks.

Expanding $X^2$ and pairing offsets at distance $d$ gives

$$
V=\frac{pAB+2\sum_{d=1}^{p-1}(p-d)C_a(ud)C_b(d)}{pq}
-\left(\frac{AB}{q}\right)^2 .
$$

The two starting remainders range independently, which is why the pair counts multiply. Substitution of $c_a$ proves the mean identity. The symmetry $D_a(d)=D_a(-d)$ gives $\sum_{d=1}^{p-1}(p-d)D_a(ud)=0$. Thus the error satisfies

$$
\Delta(u)=V-V_0=\frac{2}{pq}\sum_{d=1}^{p-1}(p-d)D_a(ud)D_b(d). \tag{1}
$$

Only second moments are involved. Dilation need not have the same higher-order statistics as a shuffle.

## 3. A local bound from elliptic curves

Fix one prime $r\ge1024$ with nonzero local remainder $n$. Let $\lambda$ be its quadratic character, extended by zero at zero. Define

$$
w(x)=1+\lambda(x^2-n),\quad e(x)=\mathbf 1_{x^2=n},\quad f=(w+e)/2 .
$$

Here $f$ is the binary mask. The weight $w(x)$ counts nonzero $z$ with $F(z)=(z+n/z)/2=x$ by the quadratic formula. In particular $\sum w=r-1$ and $e$ is supported at zero or two roots, proving the asserted values of $L$ and $Z_f$.

We use the constant $K=9/16$. For every nonzero shift $d$ we claim

$$
|D_f(d)|\le K\sqrt r . \tag{2}
$$

Write $Q=\sum_x\lambda((x^2-n)((x+d)^2-n))$. With $t=(x+d/2)^2$ and $h(t)=(t+d^2/4-n)^2-d^2t$, each $t$ occurs $1+\lambda(t)$ times. The monic quadratic $h$ has nonzero discriminant $4nd^2$, so $\sum_t\lambda(h(t))=-1$ by completing the square and using the same count of $w$. Hence

$$
Q+1=\sum_t\lambda(t h(t)).
$$

If $h(0)\ne0$, the monic cubic $t h(t)$ has three distinct roots over the algebraic closure. The curve $y^2=t h(t)$ has one point at infinity. [Hasse's theorem, Sutherland, Theorem 8.3](https://math.mit.edu/classes/18.783/2019/LectureNotes8.pdf) gives $|Q+1|\le 2\sqrt r$. When $h(0)=0$, the cubic has the form $t^2(t-4n)$ and the sum has absolute value one.

Expanding $4C_f$ gives $r-2+Q$ plus the terms containing $e$. Those terms are zero in the nonsquare class, where $4c_f=r-3$. In the square class they lie between 0 and 10 (two cross terms of at most 4 each and a final term of at most 2), and $4c_f=r+1$. In both cases $|4D_f|\le2\sqrt r+6$. Since $\sqrt r\ge32$, (2) follows.

## 4. A bound for multiplicative frequencies

A multiplicative character $\chi$ is a homomorphism from nonzero residues to the complex unit circle. Extend every character, including the trivial one, by zero at zero. For every nontrivial $\chi$ we need

$$
\left|\sum_{d\ne0}D_f(d)\chi(d)\right|\le Kr . \tag{3}
$$

The constant $c_f$ drops out. Put $M_{g,h}=\sum_{x,y}g(x)h(y)\chi(y-x)$. The desired coefficient is $M_{f,f}$. It vanishes if $\chi(-1)=-1$. Otherwise there are exactly two characters $\eta$ with $\eta^2=\chi$ since the multiplicative group is cyclic.

Write $J(\alpha,\beta)=\sum_t\alpha(t)\beta(1-t)$. We use $|J(\alpha,\beta)|=\sqrt r$ if both characters and their product are nontrivial. See [Conrad, *Gauss and Jacobi sums on finite fields and Z/mZ*, pp. 3–4](https://kconrad.math.uconn.edu/blurbs/gradnumthy/Gauss-Jacobi-sums.pdf#page=3).

For $M_{w,w}$ sum over nonzero $u,v$ with $y=F(u)$ and $x=F(v)$. Put $s=u/v,\ t=uv$. Then

$$
F(u)-F(v)=v(s-1)(1-n/t)/2,\qquad
\sum_{v^2=t/s}\chi(v)=\sum_{\eta^2=\chi}\eta(t/s).
$$

The second identity follows because the two square roots of the character differ by the quadratic character. The sums separate. Using $\chi(s-1)=\chi(1-s)$ in the first and changing $t$ to $n/t$ in the second gives

$$
M_{w,w}=\chi(1/2)\sum_{\eta^2=\chi}\eta(n) J(\bar\eta,\chi)^2 .
$$

Each Jacobi sum has magnitude $\sqrt r$ because $\bar\eta\chi=\eta$ and $\chi$ is nontrivial. Thus $|M_{w,w}|\le2r$.

For a root $x^2=n$ we have $F(u)-x=(u-x)^2/(2u)$. Summing over $u$ with $u=xt$ gives $\chi(x/2)J(\bar\chi,\chi^2)$. This Jacobi sum has magnitude $\sqrt r$ when $\chi^2$ is nontrivial. Otherwise the sum is $-1$ since the term at $t=1$ is omitted. There are at most two roots, so $|M_{e,w}|=|M_{w,e}|\le2\sqrt r$. Also $|M_{e,e}|\le2$ since the diagonal terms vanish. Combining the four contributions gives

$$
|M_{f,f}|\le(2r+4\sqrt r+2)/4\le Kr.
$$

## 5. Averaging the square of the error

Identify $d=1,\ldots,p-1$ with the multiplicative group at $p$. Set $W(d)=(p-d)D_b(d)$ using those integer representatives, and $m_0=p-1$. Use unnormalised coefficients $\widehat g(\chi)=\sum_{d\ne0}g(d)\chi(d)$. Expanding $D_a(ud)$ in characters and averaging the square over $u$ removes all products of distinct frequencies by orthogonality. This gives

$$
\mathbb E_u\left|\sum_d W(d) D_a(ud)\right|^2
=\frac{1}{m_0^2}\sum_\chi |\widehat D_a(\chi)|^2 |\widehat W(\bar\chi)|^2
\le \frac{K^2p^2}{m_0}\sum_d |W(d)|^2 .
$$

We used (3), the zero mean of $D_a$ on the group, and $\sum_\chi|\widehat W(\chi)|^2=m_0\sum_d|W(d)|^2$. By (2) at $q$,

$$
\sum_d |W(d)|^2 \le K^2 q\sum_{d=1}^{p-1}(p-d)^2 \le K^2 q m_0 p^2/3.
$$

Including the factor from (1) gives $\mathbb E\Delta^2\le(4K^4/3)p^2/q\le 9p^2/(64q)$.

## 6. Why the exact variance cannot be too small

The experiment divides by the exact variance. We need a uniform lower bound to ensure that rare, unusually small denominators cannot dominate the result.

Take $m=\lceil p/32\rceil$ and $\delta(y)=b(y+p)-b(y)$. In $m$ steps the leaving and entering positions share their residue at $p$, so

$$
X(x+m)-X(x)=\sum_{i=0}^{m-1}a_u(x+i)\delta(x+i).
$$

Let $J$ be the mean square of this difference over $x$. As the two windows have the same mean and variance, $J\le4V$. Expanding and using independent starting phases gives

$$
J=\frac1{pq}\sum_{i,j=0}^{m-1} C_{a_u}(j-i) C_\delta(j-i),\quad
C_\delta(d)=2C_b(d)-C_b(d+p)-C_b(d-p).
$$

The part from replacing $C_{a_u}$ by the constant $c_a$ is nonnegative, since $\sum_{i,j}C_\delta(j-i)=\sum_y(\sum_i\delta(y+i))^2$. Discard that part for a lower bound. In what remains, $D_{a_u}(0)=Z_a$ and $C_\delta(0)=2(Z_b-D_b(p))$. The diagonal therefore contributes at least

$$
\frac{m Z_a}{pq}\,2(Z_b-K\sqrt q)
\ \ge\ \frac m4(1/2-2K/32).
$$

For $0<|d|<m$ all three shifts in $C_\delta(d)$ are nonzero modulo $q$ except possibly one at $|d|=q-p$. The constant $c_b$ cancels in $C_\delta$. For ordinary shifts we have $|C_\delta(d)|\le4K\sqrt q$ by (2). For exceptional shifts allow an additional $Z_b$ and at most $2m$ ordered pairs. Thus the total possible loss off the diagonal is at most

$$
\frac{4K^2m(m-1)}{\sqrt{pq}}+\frac{2mK\sqrt p\,Z_b}{pq}
\ \le\ m\left(\frac{4K^2}{32}+\frac{2K}{3\cdot32}\right).
$$

Here $m-1<p/32$, $Z_b\le q/3$ and $\sqrt p\ge32$. Subtracting gives $J\ge133m/2048>m/16$. Hence $V\ge m/64\ge p/2048$, for each allowed remainder.

## 7. From the mean square to the measured relative error

Let $Y(y)=\sum_{i=0}^{p-1} b(y+i)$ and $\beta=B/q$. Rearranging the conditional prediction in section 2 gives

$$
V_0=Z_a\beta(1-\beta)+\frac{c_a}{p}\operatorname{Var}_y Y
\ \ge\ \frac{(p+1)(q^2-1)}{16q^2}\ \ge\ p/16 .
$$

Use $1/V=1/V_0-\Delta/(V_0 V)$. By Cauchy–Schwarz, the mean-square bound and the two denominator bounds,

$$
\mathbb E\frac{|\Delta|}{V}
\le \frac{\sqrt{\mathbb E\Delta^2}}{V_0}
+\frac{\mathbb E\Delta^2}{V_0 (p/2048)}
\le \frac{6}{\sqrt q}+\frac{4608}{q}.
$$

This completes the argument. The conditional cancellation is for $V-V_0$ in variance units. Normalising by $V$ changes the signed average. In fact $\mathbb E(V_0/V-1)=\mathbb E(\Delta^2/(V_0 V))\ge0$.

## Checks and scope

[Integer diagnostics](identities.py) exercise all unit products for prime pairs through 31. They compare the two character identities coefficient by coefficient before evaluating the characters, check the cubic sums including singular shifts, and test the variance bounds for pairs on both sides of the wraparound case. These checks can find implementation and algebra mistakes. The argument for arbitrary primes rests on the derivation above.

The average fixes the exact long remainder and takes the entire specified short class uniformly. Arbitrary selections of products can have a different distribution. The bound controls the variance prediction only. It does not give the full distribution, the chance of an extreme window, or the location of any unknown factors.
