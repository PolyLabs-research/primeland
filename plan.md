# Changing the odd modulus

Study periodic sequences of weights for every invertible product residue N modulo an odd M, with x running through consecutive midpoint residues. Discard zero weights. The weight is the number of d satisfying d² = x² − N modulo M. Starting elsewhere rotates the list. An invertible stride t rescales x by t and N by t², so the collection of weight periods is unchanged. All counts are over modular classes, with no input prime-pair generation or search timing.

For a prime power p^e, conjecture that the following effective cycle lengths suffice.

* If N is nonsquare modulo p, the weight depends only on x mod p, the number of survivors is (p−1)/2 and the weights are constant on those survivors.
* If N is square modulo p, the number over p^e is 2 + (p−3)p^(e−1)/2 + sum of phi(p^(e−2t)) for 1 ≤ t < e/2. The surviving weights vary except at 3 and 9.

For each combination multiply effective lengths, ignoring combinations where all surviving weights are constant. Let U be the least common multiple of the resulting lengths, default 1. It is an upper bound for the least common repeat across the modulus. Test the sharper prediction that U is always attained as an LCM of actual shortest repeats. For each witness use the full nonzero word and verify shortest repeat independently. A single smaller repeat does not refute the sharper prediction. A smaller LCM over all invertible N would.

1. Exhaustively evaluate every unit N for every odd modulus 3 through 501. Include squareful examples. Compare with the formula, tabulate exceptions and test all local counts.
2. Seek exact lower certificates on every odd modulus through 10,001 and selected larger cases including 15, 21, 35, 105, 315, 1155, 15015, 255255 and repeated powers. A missing certificate is unresolved unless exhaustively checked. Check if the prediction survives adding a prime, replacing a prime by its square, and the anomalous case of 3. Test the special prediction that replacing 3 by 9 preserves U when the power of 3 was one.
3. For each certified repeat derive the smallest radix at fixed digit count, and the smallest radix permitting any finite digit count. Check the minimality of the proposed radices arithmetically.
