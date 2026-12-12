# Reproducing the interaction map

All commands below run from the repository root with assertions enabled. Use Python 3.10 or newer, GNU C++17 with OpenMP and GNU sha256sum. The reports use NumPy for the matrix fit. The static plot uses Matplotlib. The explorer build uses only the Python standard library. No packages or web access are needed to open the finished HTML file.

## Audit the results

    python3 -B interaction/check.py --sanitize
    python3 -B interaction/report.py --check
    python3 -B interaction/combined.py
    python3 -B interaction/timing.py
    python3 -B interaction/explorer.py --check

The first command checks plan hashes, orders and disjointness of the new panels, primality, integer cutoffs and counts. It runs the C++ counters under address and undefined behaviour sanitisers on small tests. The tests compare directly walked windows on all 45 pairs of odd primes through 31, all ten cutoff sums on 49 pairs, 24 full totals against the previous study and four overlaps between the two new counters. The large table audit uses Python integer arithmetic. The report check compares CSV summaries including rounded numerical matrix fits. Last-place rounding in those fits may depend on the linear algebra library.

## Full calculations

    OMP_NUM_THREADS=16 python3 -B interaction/run.py
    OMP_NUM_THREADS=16 python3 -B interaction/bigger.py
    OMP_NUM_THREADS=16 python3 -B interaction/combined.py --full
    python3 -B interaction/report.py
    python3 -B interaction/plot.py
    python3 -B interaction/explorer.py

The first three compare regenerated integer outputs with the saved tables byte for byte. The first command processes map, test and scale in that order. The second processes new and archive. To rerun only a subset pass the desired table names as arguments. For example, use python3 -B interaction/bigger.py archive for only the previously measured cases. The largest panel took about five minutes on the study machine. Reduce thread count for machines with less memory. The last three commands refresh derived files.

For a new timing run on one available processor use a fresh output path. For example, on Linux with CPU 5 available,

    taskset -c 5 python3 -B interaction/timing.py --save /tmp/primeland-timing.csv

The saved measurements used an AMD Ryzen AI Max+ 395. We used the first pair at each of the 1.60 and 5.40 targets in the groups starting at 50,000 and 100,000. Both methods use the same two integer transforms and one thread. The timed region includes building both local tables, choosing the cutoff on the approximate path, and calculating the requested sum. It excludes compilation, reading the pair and writing its answer. Each run checks its result against the earlier integer table. The order alternates over three repeats and across pairs. Timing is machine dependent.

The optional browser test uses Node with Playwright and Chromium available.

    node interaction/view.test.cjs

Set CHROME_PATH to select a local Chromium executable and SCREEN_DIR to save inspection images. The test exercises both prime panels, all three map views, all ten ratio limits, the row and column controls and selecting points at 390 and 1,366 pixels wide, with the network disabled.

## Reading the files

* [design.py](design.py) and [bigger.py](bigger.py) specify the prime choices. Selection uses the first available prime strictly above each target. Excluding used primes occasionally moves the actual grids beyond the nominal ranges, especially in the second and third size bands. Prime pairs on one rectangle share axes and the scale panel reuses each smaller prime four times. These are deterministic checks with dependence between observations.
* [map.csv](map.csv), [test.csv](test.csv) and [scale.csv](scale.csv) give one exact integer total and ten partial totals per pair. The b columns give the denominator limits. The band is the initial power of two on the scale panel and zero on rectangles. Target100 is the target q/p times 100, or zero on rectangles.
* [new.csv](new.csv) and [archive.csv](archive.csv) give the larger follow-up and earlier examples. Band gives the smaller prime target group, zero for earlier cases. Half and cut are the first denominators reaching 50% and 80% of squared weight. Count is the number of reduced ratios through cut. Weight and mass are the raw cumulative and total squared weights. The sqrt column keeps denominators through the integer part of the square root of p. Chosen keeps denominators through cut.
* In both sets of tables whole and the partial sums use the integer W units of [the derivation](mathematics.md). Multiply by the exact factor in [model.py](model.py) for I, and then by the square root of pq for J.
* [scores.csv](scores.csv) and [budgets.csv](budgets.csv) report squared error reductions as fractions. Columns containing pct are percentages of the direct upper triangle, including its diagonal. The sign score counts a success only when the product of prediction and observation is positive.
* [combined.csv](combined.csv) uses the [previous four-class table format](../constant/computation.md). [chosen.csv](chosen.csv) gives the adaptive partial sums on the scale panel. The follow-up calculation reports errors in parts per million of the leading formula, before taking the interaction scaling into account.
* [plan](plan.md) and [hashes](plan.sha256), [locked rules](rules.md) and [hashes](rules.sha256), and [extension](extension.md) and [hashes](extension.sha256) document the order of work. These are local records without an independent timestamp. The timing and four-class follow-up were added after scoring.
