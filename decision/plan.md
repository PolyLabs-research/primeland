# Does the interaction choose better filters for an individual product?

12 December 2026. We can calculate a two-prime group statistic from the grid primes before seeing a product. This test asks whether that information helps choose the last two masks for the first midpoint window. The experiment is on generated integers with known ground truth, wholly separate from the earlier grid panels. We keep the search itself fixed.

## Workload

Use ordinary pairs of distinct 20-bit or 24-bit primes conditioned on products of exactly 40 or 48 bits respectively. Seed a reproducible shuffle of the list of primes at each width. Reserve a half for training and a quarter each for two test cohorts, with no shared factors across partitions. Draw 65,536 unique products per width for fitting and 32,768 in each test cohort. Give the scanner only the products. Check every returned answer against the withheld generating pair.

Use the project's first equal-ratio window. Begin at the least integer at least √N with the parity of the true midpoint, then visit 12,032 positions two apart, stopping at the first exact square. Use the common masks 64, 9, 5, 7, 11, 13, 17 and 19. The reference adds 23 and 29. Allow a choice of two distinct primes from 23, 29, 31, 37, 41, 43, 47, 53. The 28 possible grids change the number of tests but cannot remove the successful position. Use a native word implementation for this small domain and a common FLINT fallback on every miss. This isolates one window. The previous multi-window schedule is outside this timing comparison.

## Decisions fixed before testing

1. Fixed 23 and 29 with no selection.
2. Density alone. For a grid p,q use the product of (r + s)/(2r), where s is 1 for a square and −1 for a nonsquare at r. Pick the smallest.
3. Density plus the signed interaction estimate. Add beta times the product of the two signs times the earlier I estimate using the 80% weight rule. Fit beta for each width on training products alone by minimising actual tests up to the stop. Search zero and both signs of powers of two with exponents −24 through 8, in order of increasing magnitude, positive first. Break ties between grid pairs in lexicographic order.
4. Repeat using the exact interaction. This checks whether approximation caused a failure.
5. Learn an unrestricted pair for each of the 256 sign patterns using training counts. This tests the value of extra freedom within the same inputs. Prefer density on tied minimum counts.
6. Apply all eight optional tests, only while a word is nonempty. This is a separate control with a larger filter allowance.

At run time the selection uses only a product's eight signs and a frozen lookup table. A hindsight best pair for each product is a diagnostic, never a deployable choice. Do not include the compulsory hit as a saving. Count all exact square tests including the hit. Verify identical stopping and recovery. The primary incremental comparison is route 3 against 2. Compare every route against fixed 23 and 29. Freeze model tables and hashes before generating the test products.

## Cost and criteria

Report counts, scanner time, and complete CPU including selection, verification of factors and fallback. Use matched blocks of 256 products, alternating order with a balanced six-route schedule across repetitions. Give paired intervals by resampling blocks separately within the two test cohorts. Include the cost of building reusable tables separately, and estimate the effect of amortising it. Report training work separately. A recommendation for the interaction requires lower test counts in both cohorts, a positive lower confidence limit on complete CPU saved versus density and versus fixed, and verified results on all inputs. Keep and report failed comparisons and empty decisions. Restrict all speed claims to this implementation and machine.
