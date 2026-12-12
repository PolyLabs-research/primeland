"""Exact integer checks for the conservative upper bound in rank.md."""
from fractions import Fraction as F
from math import prod

assert __debug__
primes = [p for p in range(3, 256, 2) if all(p % j for j in range(2, p))]
assert len(primes) == 53
assert (F(3, 2)**8 < 3**3 and 8**8 == 256**3)
assert 8**(8*len(primes)) < (2*10**10)**8 * prod(primes)**3
assert F(22, 7)*F(5, 2) + F(22, 7)**2 < 18
assert 4**2 * 21 < 19**2 and F(9, 4)**2 * F(242, 80) < 4**2
assert 162*19*10**2 < 5000*4**3
ratio = F(5000*(2*10**10)*(1+3*160)**2, 10**20)
assert ratio < 1
print('Upper bound on error/signal at 10^160:', ratio)
