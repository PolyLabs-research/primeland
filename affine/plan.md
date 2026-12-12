# Exact changes of address

12 December 2026. Local exploratory plan, before enumeration.

Fix odd primes p < q, H = pq and a unit product N. For a width w let X(x) count surviving midpoints in the w consecutive positions starting at x. Check every change of address x ↦ ux + v modulo H with invertible u. A hit must preserve X at every start, with no tolerance.

1. Expect four independent sign choices for the raw mask w = 1, but only identity and the known reflection for w = p. Check every unit N on all grids H ≤ 250, including p = 3 and both local nonsquares. Record all exceptions. Use all widths 2 through p as a further test.
2. Seek a proof using the two local coordinates. Check whether the same reasoning compares different products and different invertible strides. Distinguish repeated values from whole-map identities.
3. Independently compare all pairs of products at width p on grids H ≤ 100. Check whether an address change alone can reuse a different product's whole count map.
4. Investigate what additional compression might still be available after classifying global symmetries. Keep this exploratory part separate.
