# Can the workers finish independently?

12 December 2026. Exploratory comparison. This plan is recorded locally before testing.

Keep the full width-p window histogram, 16 pinned CPU workers and the same three large pairs as the batching study. Check every histogram against the archived frequencies, with no tolerance. Measure elapsed time including setup, table building, reductions and workspace cleanup. Measure peak resident memory for the whole calculation in a fresh Linux process for each run.

First compare the published all-at-once and bounded counters on the three grids near 100 billion starts with the following changes.

1. Keep shared tables and both batch barriers. Replace the per-batch shared reductions with worker-local 64-bit totals, combined only after the scan.
2. Test a builder that constructs each activation pattern by adding its last change to a known pattern. Try it with shared tables and then with one private group table per worker to remove the two barriers per batch.
3. With private tables, compare fixed phase assignments with dynamic scheduling in chunks of 1,024, 2,048, 4,096 or 8,192 phases. A chunk follows all groups. Smaller chunks let workers take more work but repeat table construction.

Use three rounds of mixed order, sum per-grid median times. Select the fastest new variant by this sum among those using at most 125% of the bounded version's median peak RSS at each grid. Report any failure. Compare the selected method with both published controls on the three trillion-position grids, rotating three times. Target median time no greater than the all-at-once version on each grid and peak RSS at most 12% of that version. Treat small timing differences cautiously. Record further changes and tests separately.

These are known inputs. The previous study's frequencies for the extra two trillion grids came from the original jump counter with an independent check on both tails. They do not have independent full histograms.
