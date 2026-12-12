# When do faster masks save time on the complete answer?

12 December 2026. We have already seen 40 and 48 bits in the earlier study. Use fresh synthetic products. All measurements compare the same six-window solver, changing only the short mask update. Keep the compressed 143 lookup, the original modulo-9 route, the schedules, stopping rules, cofactor checks and FLINT fallback. Also measure direct FLINT for ordinary inputs. This is a speed test. A change to any trace or answer invalidates the comparison.

## Draws

Use 25 even widths in [cases.py](cases.py), from 24 to 128 bits. Draw two distinct primes uniformly by rejection from odd integers of half the width. Require their product to have the full width. Reject repeated products within and across these trials. Save the seed, generator, counts and hashes. Independent draws may share a factor. All inputs are generated for this experiment. The timing code sees the product and width. Keep labels for checks outside the clock.

At 48, 56, 64, 80, 96 and 128 bits also draw two controls, using the same batch size at each width.

* Close pairs deliberately land in the first window. Choose a prime in the upper part of the range, draw a target position, choose the next prime near that gap, then check the actual position. These are a workload control with no fallback.
* In separate mixed blocks replace one in eight close pairs with fresh ordinary draws. The ordinary draws can themselves hit. Compare the observed saving with that predicted by combining ordinary and close mean **times** with weights 1/8 and 7/8, taking the ratio last. Compare the predicted and observed fallback fractions too. This is a diagnostic test of whether changes to the workload explain the trend. Do not fit a curve to the mixed sample.

## Measurements

Build two temporary variants using the previous [transfer harness](../decision/legacy.py). Before timing compare every returned divisor, window, phase, offset, first-window visit and test count, and total visits. Check all answers against the draw. Run the ordinary blocks three times, both controls twice. Randomise the route order in each block, rotate on each pass and shuffle the same inputs for each paired pass. Pin each block to one physical core, distribute blocks across cores and keep one thread per job. Measure thread CPU with tables and schedules warm, including input conversion and plan choice, searching, cofactor checks or fallback. Omit case generation, the one-off build, timing harness checks and reporting.

## Analysis

Report the ratio of means. Positive savings favour shifts. Use 40,000 paired bootstrap samples of whole blocks, averaging passes first. Use 95% intervals with a Bonferroni adjustment over the 25 primary ordinary comparisons for complete CPU. Separate families for 25 comparisons with direct FLINT and 12 controls. Use unadjusted 95% intervals for descriptive quantities. Do not infer a universal cutoff from the last width clearing zero. Highlight widths where the full adjusted interval clears 1% savings.

As a diagnostic hold finishing cost equal on each paired block by using the mean time after the scan. The expected fraction saved if only scanning changes is the scanner's share of the baseline budget times its fractional reduction. Compare with the separately timed complete results. For each control width estimate how much ordinary work can enter the close workload before this model falls below 1% and 5% savings. Report the corresponding expected fallback fraction. This is interpolation between the specified sources, with no claim that a single fallback fraction fits other sources.
