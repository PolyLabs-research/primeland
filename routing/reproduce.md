# Checking the product rule

Run from the routing directory of a full checkout. The calculations use the generators and checks from the previous handoff study. We used Linux, Python 3.12.3, NumPy 1.26.4 and python-flint 0.9.0 with assertions enabled. Drawing the figure needs Matplotlib.

## Rebuild the results

    export OPENBLAS_NUM_THREADS=1
    sha256sum -c plan.sha256 design.sha256 locked.sha256 repeat.sha256
    python3 -B audit.py --check
    python3 -B report.py --check
    python3 -B law.py --check
    python3 -B contributions.py --check
    python3 -B confirmation.py --check --verify

These commands regenerate and check the deterministic records and statistics. The largest checks use seven worker processes. Pass `--workers 2` to audit.py and contributions.py to use fewer. Use `python3 -B plot.py` to draw the figure. Font or library changes can affect the image digest.

* [First plan](plan.md), [design files](design.sha256), [price and policy lock](locked.sha256) and [follow-up lock](repeat.sha256) identify the dependencies at each stage. These are local hashes without an independent timestamp.
* [The initial audit](audit.py) checks 57,344 table entries by enumerating the multiplier pairs and combining individual stages. It repeats the calibration draws and verifies the schedule counts. For each test product it uses the withheld factors, enumerates all splits of each multiplier and reconstructs the first divisor or a miss. It checks the hashes of ordered products, labels, selections and divisors, plus the observed counts, forecasts and [bin data](bins.csv).
* [The contribution check](contributions.py) reconstructs those same main trial divisors a second way using the six explicit midpoint formulas. [The scale calculation](law.py) integrates the leading terms over the scheduled product bands. These are post-trial diagnostics.
* [The follow-up audit](confirmation.py) regenerates the previous 86-bit inputs to check for repeats, then reconstructs every decision and divisor in the larger experiment. In all there are 3,670,016 main evaluation inputs, 8,192 first live inputs, 131,072 additional live inputs and 28,672 separate calibration inputs. Products are distinct within this study. Prime factors may recur.

## Timing boundaries

The raw tables use nanoseconds per block. Each block has 1,024 inputs. The summary tables use nanoseconds per product. CPU timers measure the executing thread. The build, engine warm-up, generating and checking test data against the hidden answers, and file operations are outside the clocks. A search includes choosing the schedule from the product, packing inputs, running the scanner and returning its output. A table route also pays to select inputs and restore their original positions.

In [increment.csv](increment.csv) the original fixed scan time is A and the chosen scan time is T. Both are measured on the same inputs in a random order. Among successes of the full scan, let K be the total direct cost minus checking cost on hits retained, and L the same difference on hits given up. Under the assumption that shared finishing work costs the same, the table saves K − T against direct and A − T − L against always scanning. The harness pays for measurements on every hit. It omits the identical direct factorisations on joint misses. This calculation cannot capture differences in common work caused by the rest of the pipeline.

[The main analysis](report.py) takes 40,000 paired bootstrap draws of whole blocks within the two cohorts at each width. The Bonferroni adjustment covers seven widths and two controls. A pass requires positive lower bounds against both controls and positive point estimates on each cohort for both. The [price file](calibration.json) includes data generation, calibration and table construction CPU separately. The advice is stored in hexadecimal, one byte per bin. The direct and verification prices are measured using the first 512 cases. Search prices use all 4,096 calibration cases per width. Setup time is charged separately from online costs.

In [live.csv](live.csv) the routes are direct, all and chosen. Each completes all factorisations, including misses. Each block has three passes with balanced positions. Bootstrap the eight blocks with their passes averaged, using ordinary descriptive intervals. [The repeat](repeat.csv) uses 128 new blocks, each with two direct calls, always scanning and the product table. Orders rotate in groups of four blocks per core. Resample these groups within each core, preserving every comparison. Adjust the live intervals over both timing comparisons and the duplicate direct control. The additional component comparisons are descriptive.

## Optional re-timing

Rebuilding and timing the original six-window implementation requires the separate end_to_end_scales archive, its compiled dependencies, GMP and a C++17 compiler, as in the [earlier study](../handoff/reproduce.md). No archive is required for the deterministic checks above. The runs used logical CPUs 3 through 10 on different physical cores. Each worker handled one input block at a time. Use a fresh output location. These commands use the study's saved tables when measuring, keeping the comparison independent of the new calibration.

    archive=/path/to/end_to_end_scales
    out=$(mktemp -d)
    taskset -c 5 python3 -B calibrate.py "$archive" "$out/prices.json"
    python3 -B measure.py "$archive" "$out/main"
    python3 -B audit.py "$out/main"
    python3 -B report.py "$out/main"
    python3 -B repeat.py "$archive" "$out/repeat.csv"
    python3 -B confirmation.py "$out" --verify

The shifted scanner was compiled in temporary directories. One baseline always runs that same scanner. The other calls FLINT directly. Timing results and the choices suggested by new calibration prices can vary.
