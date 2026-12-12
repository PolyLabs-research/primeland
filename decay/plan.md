# Does the variance prediction get better on larger grids?

12 December 2026. Controlled computational study following the 70-input comparison in limits. We have inspected the selected inputs and their matching tolerances. This plan precedes scoring these cases. The files have local SHA-256 fingerprints, without an external timestamp.

## Sample

Use all the inputs from design.py. Exclude all primes in the previous 79 variance examples. Use distinct primes throughout the new pair list. Match H = pq near 10^9, 10^10, 10^11, 10^12 and 10^13. At each scale use q/p near 1.18, 1.60, 2.30 and 5.41. A ratio cannot repeat exactly with distinct ordered prime pairs. Require less than or equal to 0.1% relative deviation in ratio and 4% in H. For each ratio use each of the 16 possible pairs of odd remainders of p and q modulo 8. The offset in the target p is matched across scales.

Use 16 independently keyed draws with replacement from each of SS, SN, NS and NN at every pair. S means N is a nonzero square at the corresponding prime, N means it is a nonsquare. Use separate SHA-256 draws for the two local dilations, then combine the two remainders. The unit for sensitivity resampling is a matched series of prime pairs, with all 64 inputs per pair kept together. These are synthetic arithmetic maps.

Reserve 10^13 for testing a prediction made using only 10^9 through 10^12. Also test an extension to 10^14 with the same ratios, four of the 16 residue blocks per ratio (0, 6, 9, 15 covering the four combinations modulo 4) and the first eight draws per square class. Use the corresponding matched slice of the smaller scales when forecasting that extension.

## Scores fixed before measurement

Compute the exact population variance V with integer cyclic correlations, and the two shuffle predictions from limits unchanged. The primary error is the arithmetic mean of |V_short/V − 1|, reported as a percentage. V_short keeps the longer cycle intact and shuffles the shorter one. Compare against shuffling both cycles. Also report median, 95th percentile, maximum, and wins for keeping the longer cycle. Use nearest rank for the 95th percentile. Each prime pair and each sign class has equal weight in its band.

Fit log10(mean error) against the target log10 H. Use the first four bands to make two forecasts at 10^13. One uses the fitted slope. The other fixes the slope at −1/4 with a fitted intercept. The heuristic behind the second is square-root cancellation over order p terms in the centred pair sum, divided by a variance of order p at fixed ratio. Compare against carrying forward the last measured mean. Freeze the forecasts locally before scoring the reserved inputs. Repeat the forecasts at 10^14 from the restricted slice of the same four training bands.

The principal estimate uses the five fully balanced bands. Resample 5,000 times with replacement within ratio, preserving matched blocks, using seed 712031. Give a 95% percentile interval for the fitted slope. It describes sensitivity to which prime pairs were used. Also give an endpoint comparison by ratio, sign class, each of their 16 combinations and each of the 64 matched series. Use actual log10 H in a within-series regression as a check on imperfect size matching.

Call the decline supported if the slope interval lies below zero, all 16 ratio and sign groups improve between the first and fifth bands, and the fitted prediction beats the flat forecast at 10^13. Assess consistency with a fourth-root law separately. Ask whether the interval includes −1/4 and whether the fixed-slope predictions come within 15% of the measured mean on both reserved bands. Check how often individual draws go the other way. None of this establishes an asymptotic law or a worst-case guarantee.
