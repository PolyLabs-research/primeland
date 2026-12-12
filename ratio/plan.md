# Does the ratio explain the time saving?

12 December 2026. Exploratory plan fixed locally before scoring, after seeing the six pairs in the scale study.

Build 12 sets of new pairs, six near H = 10¹⁰, four near 10¹¹ and two near 10¹². In each set hold the product scale nearly constant and move q/p through 1.11, 1.56, 2.52, 4 and 6.25. Use SS, SN and NS once per pair with the earlier integer cutoffs. Shuffle job order, alternate method order, use 16 physical cores, and count every start with the 512 then 64 rule and the tiled exhaustive scan. Use one run per grid for each method. Include setup in the main result and separate it from the loop.

Primary prediction. On at least nine of the twelve matched sets, the closest pair has fewer individually checked starts per million AND a larger time ratio (scan seconds divided by refined seconds) than the widest pair. Pool the three products within a pair. Report both contrasts separately, and how often all five levels line up in order. Also compare with the exhaustive scan after removing its initialisation, to see how much depends on the reference. Require exact counts on all cases.

Mathematical prediction. In a random ordering of both masks X has the distribution of a draw of A positions from q with B permitted. Its leading variance is p(1−p/(2q))/8. Test if this finite-population model predicts more individual checks at large ratios. Compare it with a second model retaining the true q mask and randomising only p. Predict that keeping q reduces mean absolute error in individual checks per million by at least half, across the 180 grids. Use no fitted coefficients. Check both models against tiny exact enumerations. Treat this as a test of workload, separate from CPU speed.
