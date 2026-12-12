# Which affine changes preserve a whole window map?

**Proof draft · 12 December 2026.** This argument is independent of the numerical census. The modulus has two distinct odd prime factors. We do not assume a particular prime ratio or a particular pair of square classes.

## Statement

Put H = pq with p < q odd primes. Let N and M be units modulo H. Let f_N(x) be one if x² − N is a square modulo both primes (zero allowed), and zero otherwise. Write

    X_N(x) = sum of f_N(x+t) over 0 ≤ t < w.

Fix the same width on both sides. Suppose u is invertible modulo H and

    X_N(x) = X_M(ux+v)    for every x modulo H.

For **2 ≤ w ≤ H − 2** this holds exactly when M = N modulo H and either

* u = 1 and v = 0, or
* u = −1 and v = 1 − w.

All address equations here are modulo H. Reversal works because f_N is even. The converse is the substance of the proof.

For **w = 1** the rule is M = u²N and v = 0. For **w = H − 1** it is M = u²N and v = 1 − u. So for a fixed product these two widths each allow four choices of u, namely independent signs at the primes. A full cycle is constant and is excluded.

## 1. Local masks have independent translates

Write x as (i,j) = (x mod p, x mod q). Then f_N(x) = a(i)b(j), the two local binary masks. At an odd prime r the mask has (r+1)/2 ones if N is a square there and (r−1)/2 otherwise. Indeed, the r−1 ordered pairs (z,N/z) give midpoints (z+N/z)/2, with two orders per midpoint except at a repeated factor. In particular both masks are nonconstant.

For any nonconstant binary mask a of prime length r, the matrix of its r cyclic translates is invertible. To see this, write the circular convolution matrix as A(S), where S shifts by one and A has the mask entries as coefficients. Over integers modulo r we have (S−I)^r = 0 by the binomial theorem. Thus A(S) is A(1)I plus a nilpotent matrix. The number of ones A(1) is nonzero modulo r, so a finite geometric series gives an inverse there. Its integer determinant is therefore nonzero, giving invertibility over the reals and complex numbers too. Reordering or reversing indices does not change this conclusion.

In particular A(z) is nonzero at every r-th root of unity, since those roots are eigenvalues of S, with geometric sequences as eigenvectors. The same facts hold for any integer mask whose sum is nonzero modulo r.

## 2. Width coprime to H

For an H-th root z define B(z) = 1 + z + ⋯ + z^(w−1). No such value vanishes when w and H are coprime. Write z = αβ uniquely with α a p-th root and β a q-th root. The finite sum of f_N(x) z^x over x factors as A_N(α) C_N(β), the local mask polynomials, since the coordinates run independently. Summing X_N(x) z^x adds the factor B(z^−1).

Compare the sum for X_N at z^u with the sum for X_M at z using y = ux+v. Taking absolute values eliminates the translation. It follows that

    R(z) = |B(z^u)| / |B(z)|
         = |A_M(α)| / |A_N(α^u)|  ×  |C_M(β)| / |C_N(β^u)|.

Every factor is positive. Since R(1) = 1, this separation gives R(αβ) = R(α) R(β).

Here is the key restriction on that separation. The product of B(αβ) over all q-th roots β is B(α^q). For α ≠ 1 this follows by multiplying (1−(αβ)^w)/(1−αβ), using that β ↦ β^w permutes the roots. For α = 1 the factor at β = 1 is w and the remaining product is one. The same identity holds with α replaced by α^u and the β values permuted by u. Consequently

    R(α^q) = product over β of R(αβ) = R(α)^q,

because the product of R(β) is one. Raising to q permutes the p-th roots. Following any finite cycle forces R(α) = 1, since a positive number equal to its own q^k-th power for k > 0 is one. Swapping p and q gives R(β) = 1. Hence |B(z^u)| = |B(z)| at every H-th root.

The coefficients of B(z)B(z^−1) modulo z^H−1 count overlaps of the interval with its translates. They are determined by the H values just obtained, since a polynomial of degree below H vanishing at H distinct roots is zero. Thus multiplying the shift by u preserves every overlap. For 0 < d < H the overlap at shift d is

    max(0, w−d) + max(0, w−(H−d)).

For 2 ≤ w ≤ H−2 its maximum w−1 occurs only at d = 1 and H−1. Therefore u = ±1.

## 3. Width divisible by one prime

Write w = kr with r one of the primes, s the other and 1 ≤ k < s. Use r as the row modulus even if it is the larger prime. Call the two local masks a and b in this order. Group the window into k pieces of length r and put

    c(j) = sum of b(j+hr) over 0 ≤ h < k,
    X(i,j) = sum of a(i+t)c(j+t) over 0 ≤ t < r.

The s translates of c are independent by section 1 since its sum is k times the number of ones of b, nonzero modulo s.

Look at the matrix of differences X(x+d) − X(x), with rows indexed modulo r and columns modulo s. At d = 1 it is a(i)[c(j+r)−c(j)], a nonzero matrix of rank one. The proposed address change permutes rows and columns separately, so the difference matrix for M at d = u must also have rank one.

Expand this last matrix in the two bases of translates of a and c for M. Invertible changes of basis preserve rank. Let h be the residue of u modulo r in 1,…,r−1 and l its residue modulo s. For a row t of coefficients, the original term is in column t. The shifted term comes from index t−h reduced modulo r and is in column t−h+l, with an extra r added if t < h. Thus the coefficient rows are

    e_(t+l−h+r) − e_t    for 0 ≤ t < h,
    e_(t+l−h)   − e_t    for h ≤ t < r,

where e_j is a coordinate vector and subscripts wrap modulo s.

Within either stretch, two consecutive rows with a nonzero common offset are independent. Each has two nonzero coordinates and the second support is the first shifted by one, which cannot preserve a two-element set on an odd prime cycle. Therefore every stretch of length at least two must have zero offset modulo s. The offsets differ by r, so they cannot both vanish. One stretch has length one. If h = 1 the other stretch forces l = 1 modulo s. If h = r−1 it forces l = −1. In either case u = ±1 modulo H.

## 4. Removing the translation and identifying the product

If the multiplier is negative, compose with the known reversal on the target. We now have X_N(x) = X_M(x+d). Put g(x) = f_N(x) − f_M(x+d). Subtract consecutive zero window sums of g to get g(x+w) = g(x). Its period divides gcd(w,H), so g depends on at most one prime coordinate. Put that coordinate first.

For fixed i the difference a(i)b(j) − a'(i+d)b'(j+d) must be constant in j. Because both b masks are nonconstant, the two a entries must agree. Taking an i where both are one then forces b(j) = b'(j+d), since two nonconstant binary masks cannot differ by a nonzero constant. Thus the raw masks agree after translation. Each is even, so this would give period 2d locally. A nonconstant mask on an odd prime cycle has no nonzero period. Hence d = 0 at both primes.

Finally the local mask determines the local N. Its size gives the square indicator I. At r = 3 that already distinguishes the two units. For r ≥ 5 sum the squares of the midpoints (z+N/z)/2 over nonzero z modulo r. The sums of z² and z^−2 vanish, since multiplication by 2 permutes the units and 4 ≠ 1. The sum is therefore −N/2. Correcting for the two repeated factors when I = 1 gives

    2 sum over allowed x of x² = −N/2 + 2IN    modulo r.

The coefficient of N is nonzero. This recovers N at each prime and proves the interior claim.

## 5. Boundaries and changes of stride

For w = 1, scaling the target by u^−1 changes its product to M/u². Apply the translation and mask argument above to get v = 0 and M = u²N. For w = H−1 the count omits just x−1. Equality of the full maps first implies equal total survivor counts by summing over starts. Apply the one-position case to the omitted positions to get v = 1−u.

For windows sampled at an invertible stride t, dividing all coordinates by t gives the ordinary map with product N/t² and start x/t. Two stride choices can therefore reuse a whole interior-width map by an affine address change exactly when their normalised products agree. For fixed N the ratio of the strides may have independent signs at the two primes. This can share work across queries. It gives no further symmetry within one fixed-stride map.

The argument concerns equality at **every** start. It does not classify coincidences of histograms, threshold labels, nonlinear changes of address, or more than two prime factors.
