# Why the constant is 192

**Proof draft · 12 December 2026.** Let $p<q$ be odd primes. Average uniformly over **all** $(p-1)(q-1)$ choices of $N$ coprime to $pq$, taken modulo $pq$. For the variance $V$ and the predictor $V_0$ defined below, the claim is

$$
M(p,q)=\mathbb E_N (V-V_0)^2
=\frac{p^2}{192q}\left(1+O\left(\frac1p\right)\right)
\qquad(p\longrightarrow\infty).
$$

The constant in the error bound is uniform in $q>p$. The root mean square in variance units is therefore asymptotic to $p/\sqrt{192q}$. Sections 1–4 give the leading constant with relative remainder $O(p^{-1/2})$ by elementary means. Sections 5–6 improve it to $O(1/p)$, using a published double sum evaluation. Section 5 also gives finite bounds using only integer counts and elementary inequalities.

The average includes both square classes at each prime in equal proportions. It does not fix one class, divide the errors by $V$, or give a worst case estimate for one input. The [earlier conditional estimate](../decay/proof.md) applies to a different average.

## 1. Two averages and a distance identity

At each prime $r$ let $n=N\bmod r$ and mark position $x$ if $x^2-n$ is a square modulo $r$, including zero. Let $a,b$ be the resulting periodic indicators at $p,q$ and $A,B$ their numbers of marks per period. Define

$$
X(t)=\sum_{i=0}^{p-1}a(t+i)b(t+i),\qquad
V=\operatorname{Var}_t X(t),
$$

where $t$ is uniform over the $pq$ starts. The predictor $V_0$ is the expected variance after uniformly shuffling the short mask $a$, preserving $A$ and leaving $b$ alone. The outer expectation in $M$ varies $N$.

For a mask $f$ of period $r$ with $L$ marks write, for $d\ne0\bmod r$,

$$
C_f(d)=\sum_x f(x)f(x+d),\qquad c_f=\frac{L(L-1)}{r-1},\qquad D_f(d)=C_f(d)-c_f .
$$

Each ordered pair of distinct marks occurs once, so $\sum_{d\ne0}D_f(d)=0$. Also $D_f(-d)=D_f(d)$. A uniform shuffle replaces $C_f(d)$ by $c_f$ in expectation. The same holds for a uniform dilation of the positions because $ud$ runs over all nonzero shifts as $u$ does. Replacing $n$ by $n/u^2$ produces precisely this dilation. Thus the mean over a square class at $p$ with $b$ fixed also gives $V_0$.

The Chinese remainder theorem makes the two starting positions independent. Expanding the square gives, for $w_d=p-d$,

$$
V=\frac{pAB+2\sum_{d=1}^{p-1} w_d C_a(d) C_b(d)}{pq}
-\left(\frac{AB}{q}\right)^2 .
$$

Subtract the shuffled prediction. Since $w_d+w_{p-d}=p$, the weighted sum of $D_a$ vanishes and we can centre the long factor too. Hence

$$
V-V_0=\frac2{pq}\sum_{d=1}^{p-1}w_d D_a(d)D_b(d).
$$

Write $D_n$ for the centred counts of the mask at $r$ for remainder $n$, and $K_r(d,e)=\mathbb E_{n\ne0} D_n(d)D_n(e)$ over the full nonzero field. Now the two remainders of **N** are independent. Squaring gives

$$
M=\frac4{p^2q^2}\sum_{d,e=1}^{p-1}w_dw_e K_p(d,e)K_q(d,e). \tag{1}
$$

When both matrices occur in one expression, we restrict the $q$ matrix to the first $p-1$ shifts.

## 2. An exact expression for the arithmetic mask

Work over the field of $r$ elements. Let $G$ be its multiplicative group of order $m=r-1$. Write $\lambda$ for the quadratic character, equal to $1$ on nonzero squares, $-1$ on nonsquares and $0$ at zero. For functions on $G$ use multiplicative convolution

$$
(u*v)(z)=\sum_{s\in G}u(s)v(z/s).
$$

Put $h(z)=\lambda(1+z)$, $H=h*h$, $U(z)=\sum_{t^2=z}h(t)$, and let $I$ be the point mass at $1$. We claim

$$
4D_n(d)=F(4n/d^2),\qquad F=H+2U+I. \tag{2}
$$

To see the role of zero, write the mask as $(l+e)/2$, where

$$
l(x)=1+\lambda(x^2-n),\qquad e(x)=\mathbf1_{x^2=n}.
$$

Here $l(x)$ counts solutions $u\in G$ of $g(u)=(u+n/u)/2=x$, by the quadratic formula. Thus $\sum l=r-1$, $\sum e=1+\lambda(n)$, $L=(r+\lambda(n))/2$ and $4c_f=r-1+2\lambda(n)$.

The correlation of $l$ with itself counts ordered solutions of $g(u)-g(v)=d$. Write $s=u/v$, $k=uv/n$ and $\psi(s)=4s/(s-1)^2$. Then

$$
2d=v(s-1)(1-1/k),\qquad z=4n/d^2=\psi(s)\psi(k).
$$

Both $s,k$ belong to $G$ and neither equals $1$. Conversely the first equation gives a unique $v$ for each such pair satisfying the second. It has $v^2=nk/s$, so $u=sv$ works. For each $y\in G$, the quadratic $y(s-1)^2=4s$ has discriminant $16(1+y)$ and $1+h(y)$ solutions, all admissible. Thus $C_l(d)=((1+h)*(1+h))(z)=r-3+H(z)$, since $\sum_G h=-1$.

The mixed sum of $e(x)l(x+d)$ is $1+\lambda(z)+U(z)$ by setting $t=2x/d$ at the roots $x^2=n$. Evenness gives the other mixed sum. The two root indicators coincide across this shift only at $x=-d/2$ with $z=1$, giving $I(z)$. Subtracting $4c_f$ proves (2). As $d$ runs over $G$, the argument $4n/d^2$ covers its square class twice. Consequently $F$ sums to zero on **each** class.

## 3. The main term preserves lengths up to a fixed scale

For $a\in G$ we have

$$
\sum_{x\in G} h(x)h(ax)=r\mathbf1_{a=1}-1-\lambda(a).
$$

At $a=1$ count the nonzero terms. Otherwise the two roots of $(1+x)(1+ax)$ are distinct. The full field sum is $-\lambda(a)$ by completing the square and one must remove the term $1$ at zero. Indeed $\sum_x\lambda(x^2-c)=-1$ for $c\ne0$ by counting solutions to $(x-y)(x+y)=c$.

Use ordinary Euclidean norms without normalisation. Expanding the square of a convolution using this identity gives

$$
\|h*v\|^2=r\|v\|^2-\left(\sum v\right)^2-\left(\sum \lambda v\right)^2.
$$

The space perpendicular to $1$ and $\lambda$ is preserved by convolution, since each of the two sums factors under convolution. On that space $h$ multiplies lengths by $\sqrt r$ and hence $H$ multiplies them by $r$.

On the whole space $U$ has convolution norm at most $\sqrt r$. In fact for one representative $c$ of each square class put $v_c(t)=v(ct^2)$. Then $(U*v)(cx^2)=(h*v_c)(x)$. Sum the squared norm inequalities for the two representatives. Every input and output is counted twice. Finally $I$ acts as the identity, so the perturbation $2U+I$ has norm at most $2\sqrt r+1$.

For a real vector $x$ on nonzero shifts put $v(z)=\sum_{d^2=z}x_d$ and project away $1,\lambda$ to give $v^\circ$. By (2) and the class sums of $F$,

$$
16m\,x^\top K_r x=\|F*v\|^2=\|F*v^\circ\|^2.
$$

The vector $v$ vanishes on nonsquares. Its two removed components each have squared norm $(\sum_d x_d)^2/m$. Grouping $d,-d$ gives

$$
\|v^\circ\|^2=x^\top B_r x,\qquad
B_r(d,e)=\mathbf1_{d=e}+\mathbf1_{d+e=r}-\frac{2}{r-1}.
$$

Set $A_r=16(r-1)K_r/r^2$ and $\delta_r=2/\sqrt r+1/r$. The triangle and reverse triangle inequalities give the following order of quadratic forms,

$$
(1-\delta_r)_+^2 B_r\ \preceq\ A_r\ \preceq\ (1+\delta_r)^2 B_r , \tag{3}
$$

where the positive part truncates at zero. In particular this controls **all** shift combinations at once. A restriction to fewer shifts preserves these inequalities by extending vectors by zero.

## 4. The factor 64 and the factor 3

Write $\langle C,D\rangle_w=\sum_{d,e=1}^{p-1} w_dw_e C(d,e)D(d,e)$. This is nonnegative for two positive semidefinite matrices. For example, decompose them into sums of rank one outer products. The pairing of two such products is a square. Hence (3) can be applied in each argument of

$$
64(p-1)(q-1)M=\langle A_p,A_q\rangle_w.
$$

The 64 comes from the two factors of 16 in the covariance normalisations divided by the 4 in (1). Define

$$
S=\sum w_d^2=\frac{p(p-1)(2p-1)}6,\qquad L=\max(0,2p-q).
$$

Since $B_p w=0$, the constant part of $B_q$ drops out. Only the main diagonal is common to the two sets of indicators. The two reverse diagonals are disjoint and neither meets the main diagonal for odd primes. The weight along $d+e=q$ sums to $(L^3-L)/6$ by summing $j(L-j)$ for $1\le j<L$. Thus

$$
T=\langle B_p,B_q\rangle_w=S-\frac2{p-1}\left(S+\frac{L^3-L}6\right).
$$

This is exactly the weight in the [independent fair-bit calculation](../decay/binary.md), where the mean square was $T/(64pq)$. Here the arithmetic mean square satisfies

$$
T\prod_{r=p,q}(1-\delta_r)_+^2\ \le\ 64(p-1)(q-1)M\
\le\ T\prod_{r=p,q}(1+\delta_r)^2. \tag{4}
$$

Uniformly for $q>p$, $T=p^3/3+O(p^2)$. The 3 comes from the sum of squared window weights. This proves the leading term $p^2/(192q)$ with relative error $O(p^{-1/2})$.

## 5. A sharper finite interval

Let $E_r=A_r-B_r$. Since $B_r$ is twice the orthogonal projection onto even vectors of mean zero, (3) gives

$$
\|E_r\|_{\rm op}\le a_r=2(2\delta_r+\delta_r^2).
$$

The operator norm is the maximum length of the matrix times a unit vector. The local diagonal is constant by (2). Write

$$
G_r=\sum_{z\in G}F(z)^2,\qquad e_r=E_r(1,1)=\frac{G_r}{r^2}-1+\frac2{r-1}.
$$

Here $G_r$ can already be obtained from two representative masks by summing $(4D_n(d))^2$ over the first half of the shifts for each. In section 6 we evaluate it directly. Let $J(k)=\sqrt{(k^5-k)/30}$ and $P_r=B_r/2$. Inequality (3) gives $-a_r P_r\preceq E_r\preceq a_rP_r$. The range of $E_r$ lies in the range of $P_r$ since both positive bounding differences vanish as quadratic forms on its kernel. Each row of $E_r=P_rE_r$ therefore has norm at most $a_r/\sqrt2$, as each row of $P_r$ has squared norm $P_r(1,1)\le1/2$. Put

$$
Q=w^\top B_q w=S+\frac{L^3-L}6-\frac2{q-1}\left(\frac{p(p-1)}2\right)^2.
$$

The following two expressions give a finite interval for $M$.

$$
64(p-1)(q-1)M=T+S(e_p+e_q)+\rho ,
$$

$$
|\rho|\le \frac{a_p J(L)+a_q J(p)}{\sqrt2}+\frac{a_q Q}{p-1}+\frac{a_pa_q T}{4}. \tag{5}
$$

To prove this, expand the pairing in section 4.

* In $\langle E_p,B_q\rangle_w$ the main diagonal gives $Se_p$. The constant part gives zero because $E_p w=0$, from $B_pw=0$ and (3). On $d+e=q$ we have $E_p(d,e)=E_p(1,e/d)$ by simultaneous dilation of both indices modulo $p$ in (2). The ratios $q/d-1$ are distinct modulo $p$. The entries are therefore a subset of a single row, whose Euclidean norm is at most $a_p/\sqrt2$. The squared weights sum to $\sum_{1\le j<L} j^2(L-j)^2=(L^5-L)/30$. Cauchy–Schwarz bounds this term by $a_pJ(L)/\sqrt2$.
* In $\langle B_p,E_q\rangle_w$ the main diagonal gives $Se_q$. The ratios $p/d-1$ along $d+e=p$ are distinct modulo $q$, so this contribution is bounded in magnitude by $a_qJ(p)/\sqrt2$. The constant part has magnitude at most $a_q Q/(p-1)$ since $|w^\top E_q w|\le a_q Q/2$.
* For the final term pair $a_p P_p\pm E_p$ with $a_q P_q\pm E_q$. Both matrices are positive semidefinite for either choice of sign. Average the pairings with matching signs, then those with opposite signs. The two resulting inequalities give $|\langle E_p,E_q\rangle_w|\le a_pa_q\langle P_p,P_q\rangle_w=a_pa_q T/4$.

In particular $\rho=O(p^2)$ uniformly in $q>p$. It remains to show $G_r=r^2+O(r)$ to get the same bound for $S(e_p+e_q)$.

## 6. The diagonal correction

Write $\epsilon=\lambda(-1)$ and $\eta=\lambda(2)$. For $r\equiv1,3\bmod 8$ write $r=a^2+2b^2$ and put $D=a^2-2b^2$. For $r\equiv5,7\bmod 8$ put $D=0$. We will show

$$
G_r=r^2+2r-9-6\epsilon+4\eta+8D. \tag{6}
$$

First $\sum H^2=r^2-2r-2$ by applying the norm identity in section 3 to $h$ itself. Here $\sum h=\sum\lambda h=-1$ by the linear and quadratic sums. Also $\sum U^2=r-3-\epsilon$, since the terms with opposite roots add $\sum_{x\ne0}\lambda(1-x^2)=-1-\epsilon$ to $\sum h^2=r-2$. Finally $H(1)=-\epsilon$ and $U(1)=\eta$ by direct substitution. Expanding $F^2$ gives

$$
G_r=r^2+2r-13-6\epsilon+4\eta+4\sum_{z\in G}U(z)H(z).
$$

For $t\ne0$ the convolution $H(t^2)$ equals $\sum_x\lambda(x(1+x)(x+t^2))$. Extending to $t=0$ adds $-1$ to the cross term, so

$$
\sum_{z\in G}U(z)H(z)=1+C,\qquad
C=\sum_{t,x}\lambda((1+t)x(1+x)(x+t^2)).
$$

The last sum is over the full field twice. To reduce it to a known evaluation set

$$
Y=x/t,\qquad X=(1-Y)/(1+t).
$$

Off $t=0,-1$ and $x=t$ this is a bijection onto $X\ne0$, $Y\ne1$, $X+Y\ne1$, with inverse $t=(1-Y)/X-1$, $x=tY$. The two polynomials differ by a nonzero square factor,

$$
XY(1-X)(1-Y)(X+Y)
=\frac{(1-Y)^2}{t^2(1+t)^4}(1+t)x(1+x)(x+t^2).
$$

On the original side $t=0$ contributes $-1$, $t=-1$ contributes zero and the remaining $x=t$ terms give $\sum_{t\ne0,-1}\lambda(1+t)=-1$. On the new side $X=0$ and $Y=1$ contribute zero. On $X+Y=1$ the summand is $1$ except at the two endpoints where it vanishes. Consequently

$$
C=Z-r,\qquad Z=\sum_{X,Y}\lambda(XY(1-X)(1-Y)(X+Y)).
$$

Inverting $X$ and using $\lambda(X^{-3})=\lambda(X)$ on the nonzero terms gives

$$
\epsilon Z=\sum_{u,v}\lambda(uv(1-u)(1-v)(1+uv)).
$$

By equation (1.8) of [Evans and Greene, *Evaluations of hypergeometric functions over finite fields*, Hiroshima Math. J. 39 (2009), 217–235](https://mathweb.ucsd.edu/~revans/EG_Hiroshima.pdf), the right hand side is $r^2$ times their finite-field $\,{}_3F_2$ at $-1$ with three quadratic numerator characters and two trivial denominator characters.

Take their character $C$ in Theorem 1.4 to be trivial. The worked evaluation on pp. 221–222 gives $\epsilon Z=\epsilon(4a^2-r)$ for primes $r\equiv1,3\bmod8$. For $r\equiv5\bmod8$ a quartic character is not a square in the character group, giving $r$ on the right. For $r\equiv7\bmod8$ we have $\lambda(2)=1$, giving $-r$. The smallest field $r=3$ also gives $Z=1$ directly. Hence in all cases $Z=r+2D$, so $C=2D$. Substitution proves (6).

Since $|D|\le r$, (6) gives $e_r=O(1/r)$. Inserting this into (5) yields

$$
64(p-1)(q-1)M=\frac{p^3}{3}+O(p^2).
$$

Dividing proves the stated uniform relative remainder. This leaves open how much of the cancellation persists within one prescribed pair of square classes.

## 7. A bound using just the smaller prime

For **every** $q>p\ge 10\,000$ in the theorem,

$$
\left|\frac{192qM}{p^2}-1\right|\le\frac{48}{p}. \tag{7}
$$

For detail, put $c=8.13$. Then $a_r\sqrt r=8+12/\sqrt r+8/r+2/r^{3/2}\le c$. From (6), $-4.01\le r e_r\le12.01$ since $2/(r-1)+19/r<0.01$. Also $0\le (L^3-L)/6\le S/2$ as $L\le p-2$, so $1-3.01/p\le T/S\le1$. Combining the signed bounds gives

$$
|T/S-1+e_p+e_q|\le24.02/p.
$$

We have $J(L)\le J(p)$ and $J(p)\sqrt p/S\le\sqrt{3/10}/((1-1/p)(1-1/(2p)))<0.55$. Using $Q\le2S$, $1/\sqrt2<0.71$ and (5),

$$
p|\rho|/S\le 2c(0.55)(0.71)+\frac{2c\sqrt p}{p-1}+\frac{c^2}4 <23.1.
$$

Finally $192qM/p^2$ is $(T/S+e_p+e_q+\rho/S)$ times $(1-1/(2p))q/(q-1)$. This multiplier differs from $1$ by at most $1/(2p)$ as $q-1\ge p$. Thus the constant is at most $(24.02+23.1)(1+1/20000)+1/2<48$. The rounded inequalities are checked with rational arithmetic in [study.py](study.py).

## Reproduction

[The checks](check.py) compare (2) with binary masks, both double sums with the cross term, the pairing with direct dot products and the final answer with sliding window counts. [The diagonal check](diagonal.py) computes the left side of (6) from the masks alone. Its equivalent expression for the right side uses $\eta=\epsilon$ in the represented cases and $\eta=-\epsilon$ otherwise. [The interval calculation](study.py) uses rational arithmetic and upper bounds for square roots. It reads the measured local sums before comparing them with (6).
