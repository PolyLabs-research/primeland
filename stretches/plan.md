# Can we bypass whole blocks?

12 December 2026. Exploratory plan fixed before measuring fresh cases.

Keep the query identical to the earlier selector study. Draw 15 fresh prime pairs near ten billion, a hundred billion and a trillion positions, at three prime ratios per band. Use 3 product classes per pair and the same integer thresholds. Require exact sparse and dense counts against the existing tiled exhaustive scan on all 45 grids.

1. Compare the previous fixed rule (512 steps in the smallest band and 1,024 in the others) with folding rows by reversal. Time the earlier automatic selector too. Expect folding alone to save at least 30% against the fixed rule overall.
2. Test a second level above the folded fixed rule. Try groups of two and four blocks. Compare summing actual rises and falls with a map using only a signed group total and precomputed prefix counts from the longer cycle. Both return to the normal block rule for uncertain groups. Track the proportion of starts on retained rows that bypass the normal block rule. Keep omitted reflected rows separate. A group still reads compressed masks.
3. Primary test of the extra level. Predict that the signed map covering two blocks will bypass the ordinary block checks for at least 75% of retained starts and cut total time by at least 5% against folding alone, including setup. Show all four variants even if another wins. Use mixed method order and medians of three runs per method per grid, summing those medians. Compare the best follow-up with folding alone on a repeat panel if the timings suggest a practical gain.

Timings use 16 CPU workers. They include building masks, choosing a width if applicable, table setup, work on uncertain groups and cleanup. Input generation and independent exhaustive verification are outside the timer.
