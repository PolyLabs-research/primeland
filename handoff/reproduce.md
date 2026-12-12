# Reproducing the two timing studies

Run these commands from the handoff directory in a complete checkout. Use Python with assertions enabled. We used Python 3.12.3, python-flint 0.9.0 and NumPy 1.26.4. The plotting script also needs Matplotlib. Each plan has a local checksum manifest. These identify the files fixed before measuring and provide no external timestamp.

## Check the published results

    export OPENBLAS_NUM_THREADS=1
    sha256sum -c plan.sha256 before.sha256 sparse.sha256
    python3 -B verify.py
    python3 -B sparse.py
    python3 -B overlap.py
    python3 -B score.py --check
    python3 -B sparse_score.py --check
    python3 -B explorer.py --check

The checks regenerate all products, reconstruct the solver's stopping records and recalculate the interval tables. The solver archive is unnecessary for these steps. To regenerate the figure run `python3 -B plot.py`. Fonts and library versions can change the image checksum. For an optional offline test of the [explorer](rare-misses.html) use Node and Playwright with Chromium and run `node view.test.cjs`. It checks keyboard and pointer selection, the unmeasured setting, measured percentages, offline use and horizontal fit at 320, 390 and 1,366 pixels.

## Independent reconstruction

[The first generator](cases.py) draws ordinary and deliberately close pairs. [The follow-up](sparse.py) reuses close pairs only across the matched mixes of a given block. Every test input is synthetic. The scanner sees the product and width. The checks can also use the factor labels.

For a scheduled target M times the product pq, a successful square gives (x − y)(x + y) = Mpq. As the smaller factor must share exactly one prime with the product, the two primes appear on opposite sides. Both exceed every multiplier used here. All possibilities therefore come from splitting M into a pair of divisors and assigning one to p and the other to q. [The verifier](verify.py) enumerates these possibilities, checks the parity and scheduled ranges, and finds the first successful offset or proves a miss. It uses the [saved schedule tables](run.json) and checks the original first-window test counts with integer bit masks. Block hashes cover ordered products, answers and traces. Records include the returned divisor, window ID, phase, offset, first-window visits and tests, and total visits.

The [overlap audit](overlap.py) counts 593,920 distinct products across the trials. Replacing pairs in the follow-up reuses inputs and does not increase this count. Prime factors can recur. Draws were independent of the earlier studies, with no attempt to exclude all their products. The earlier ordinary archive contains 851, 67, 30 and 1 of these products at 24, 28, 32 and 40 bits respectively. The earlier decision study has three overlaps at 40 bits. We found none at higher widths in these comparisons. To include both historical comparisons pass `--archive /path/to/end_to_end_scales` to overlap.py.

## Data and intervals

* [Blocks](blocks.csv) and [timings](timing.csv) contain the first trial. Scan and complete CPU times are nanoseconds per batch. Entries labelled direct have zero scan time. For each block the route order rotates once per pass. We shuffle the common input order within each pass. The [analysis](score.py) checks ordering, pairs the observations and averages passes before drawing 40,000 bootstrap samples of whole blocks at each width and source.
* [The summary](summary.csv) reports per-product times, the savings relative to the original scanner and, separately, the complete shift route relative to direct FLINT. Positive savings mean less CPU used. Complete-time percentile intervals use Bonferroni correction in separate families of 25 ordinary, 25 direct and 12 control comparisons. Scan and equal-finish intervals are unadjusted 95% diagnostics.
* [Mixtures](mixtures.csv) gives predictions at one ordinary input in eight and observed minus predicted differences in percentage points. The first prediction mixes raw timings. The second holds finishing costs equal. For each goal, interpolate mean times between the two sources, solve the linear inequality for the largest ordinary share meeting the goal, and multiply by the measured ordinary miss fraction. A limit at 100% ordinary means the entire tested range meets the goal. Zero means there was no room for ordinary work or even the close endpoint missed the goal. Limits describe only these two sources.
* [Sparse blocks](sparse-blocks.csv) and [timings](sparse-times.csv) record the follow-up. Each timed entry sums the calls for one outer block. The [analysis](sparse_score.py) retains all replacement levels and both passes together within a block. The [eight complete comparisons](sparse-results.csv) form a new family for interval adjustment. The predictions use the original saved means. Intervals describe sampling and timing variation within this experiment on one machine. They do not include systematic changes in processor, system load or software.

## Re-time the original solver

The timing harness uses the separate end_to_end_scales archive from the [earlier transfer check](../decision/reproduce.md), including its compiled dependencies, GMP and headers. GCC 13.3 compiled the temporary variants. Each block ran on one thread pinned to one physical core, with eight workers running concurrently on logical CPUs 3 through 10. The same calls and outputs are checked in both versions. Timers exclude job launch, the initial build, generation, common shuffling, comparing to the sealed answers and the independent audit.

With the archive present, use new output directories. The second collector uses the original core list and schedules. The follow-up scoring command deliberately compares new measurements with the original fixed forecasts. These commands leave the published results alone.

    root=$(mktemp -d)
    archive=/path/to/end_to_end_scales
    python3 -B collect.py "$archive" "$root/main"
    python3 -B verify.py "$root/main"
    python3 -B score.py "$root/main"
    python3 -B sparse_collect.py "$archive" "$root/check"
    python3 -B sparse.py "$root/check"
    python3 -B sparse_score.py "$root/check"
