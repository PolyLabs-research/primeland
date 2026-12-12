# Can we find the locations?

The fresh-grid results showed that keeping q and shuffling p predicted the frequency of extreme p-wide windows. Test location on 24 more prime pairs, eight per scale at 10^8, 10^9 and 10^10, with SS, SN and NS products. Use the same global shuffle cutoffs as before.

Before using any combined grid counts, select floor(q/100) starting residues modulo q with the lowest q-only counts in p positions for sparse windows, and the same number with the highest counts for dense windows. Break ties by smaller residue. Each chosen residue covers p actual starts. Enumerate all starts. Compare the fraction of tail events captured to the fraction of starts examined. Score both tails separately, pool event counts and report results by grid, including cases with no events. A uniform choice would capture about 1% of events. Predict at least 5% on each side across the whole panel. This is a separate exploratory follow-up about locating unusual model windows only.
