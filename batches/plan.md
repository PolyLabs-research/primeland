# How much of the jump table do we need in memory?

12 December 2026. Exploratory plan saved before benchmarking.

Keep the previous eight-site jump rule, the complete histogram query and the 13 grids from the gap study. For every trial require exact agreement of every bin with the saved full scan. Track whole-process peak resident memory in a new Linux process for each method and grid, separately from the computed table size. Time in-process work including setup, building the tables and reduction. Exclude compilation, process startup, reading the case and writing the answer. Use 16 workers, mixed orders, and sums of per-grid medians.

Choose a batch size on the nine ten-billion grids. Test 16, 64, 256 and 1,024 groups per shared table. Each group has room for at most 256 entries. Compare with the published routine and with the new parallel table builder holding all groups at once. Use three rounds per grid. Select the smallest finite batch within 3% of the fastest finite batch by total time.

Then compare the selected batch with both controls on the remaining three hundred-billion grids and the trillion grid, three rounds rotating through all three slots. Call the change useful for memory on the largest case if it cuts median peak RSS by at least 30% against the published version without costing over 5% in elapsed time. Treat timing changes under 5% cautiously. These are known grids at new settings. Keep further changes and any new inputs separate.
