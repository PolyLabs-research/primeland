# Does the result depend on the worker pool?

During the 16-worker comparison the two groups of cores on this machine sometimes reported markedly different clock frequencies. This may give dynamic assignment an advantage. Fix the previously selected 1,024 phases and use another roughly trillion-position grid (id 41 from stretches/inputs.txt). It has not been used for selecting or timing these workers. Keep both controls of interest, the original full table and a round-robin assignment of the independent chunks.

Run three rotated rounds per pool, comparing CPUs 0–7 with CPUs 0–15. Each case uses one worker per listed CPU. Alternate pool order between rounds. Record the CPU frequencies reported by Linux at intervals where available. These readings are descriptive and do not establish the cause of differences. The change of pool changes both core count and cache topology. Compare methods within each pool.

Require exact histogram agreement against the first full-table answer, independently verify the total and first moment and compare the two tails with the previous exhaustive census. Report all results, including any condition where the new version loses. This is an exploratory check on one more grid.
