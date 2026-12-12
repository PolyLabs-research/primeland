# Reproducing the grid decision study

Run the following from the decision directory of the complete repository. The study imports the earlier interaction and constant calculations. The main trials generate all products from fixed seeds and use no external data. Use Linux, g++ with C++17, the GNU checksum tools and Python with assertions enabled. The recorded runs used Python 3.12.3, NumPy 1.26.4, python-flint 0.9.0 and GCC 13.3.0 on a Ryzen AI Max+ 395. The plot also uses Matplotlib. All C++ libraries are built in temporary directories with native optimisation.

## Check the data and analysis

    export OPENBLAS_NUM_THREADS=1
    sha256sum -c plan.sha256 frozen.sha256 follow.sha256
    python3 -B train.py
    python3 -B verify.py --full
    python3 -B scores.py --check
    python3 -B replica.py
    python3 -B transfer.py

The three manifests record the [plan](plan.md) and its dependencies, the fitted rules and [scoring](scoring.md), then the [follow-up design](follow.md) and original observations. These are local checksums, without an external timestamp. The repository's results.sha256 also covers the final files.

* The training check reproduces the fitted decisions and input hashes. It prints current setup times separately from the original measurements in setup.json.
* The full verification checks all 262,144 held-out products, the two disjoint cohorts and the absence of repeated products between trials. It builds the square masks independently using Python integers and compares the stopping position and counts for all 28 optional pairs. Omitting the full flag samples every 251st product for this independent check.
* The next two checks reproduce the scores for cores 5 and 6 from paired block timings. The repeat used identical products and decisions. Only the timing tables, CPU metadata and scores are stored twice. The raw time columns are nanoseconds per block. Reported times are per product. Positive savings mean lower CPU time.
* The transfer check recalculates the intervals from the earlier solver's paired timing table. It prints the original and modified times, percentage saved, then the two interval endpoints.
* To regenerate the figure run `python3 -B plot.py`. Rendering may vary with the fonts and library versions.

## Repeat the timings

Choose a CPU available on the machine in place of 5. On Linux, taskset pins the worker to that CPU. The following writes fresh raw timings, input fingerprints, counts and scores under a new directory. The script checks the deterministic counts and follow-up fingerprints against the saved study. Timings will vary.

    output=$(mktemp -d)
    OPENBLAS_NUM_THREADS=1 taskset -c 5 python3 -B repeat.py "$output"
    cat "$output/scores.csv"

The six first comparisons and eight follow-up routes use groups of 256 products. Within each group the initial route order is randomised, then rotated once per pass. Products are shuffled on each pass. Each route occupies each position once. The intervals resample whole groups within each cohort, preserving paired timings. They describe uncertainty on this workload and machine. Different cores on one machine do not measure variation between processors.

## Optional earlier solver

Re-running the multi-window transfer benchmark requires the separate end_to_end_scales archive with its inputs, answers, earlier source tree, compiled dependencies and GMP. The [archive fingerprints](legacy.json) identify the inputs and principal sources used. The public repository includes the [variant generator](legacy.py), [paired measurements](legacy.csv) and [analysis](transfer.py). The original solver is untouched. With the archive available, copy the harness to an empty directory so the saved study stays intact.

    run=$(mktemp -d)
    cp legacy.py transfer.py "$run/"
    taskset -c 5 python3 -B "$run/legacy.py" /path/to/end_to_end_scales
    python3 -B "$run/transfer.py"
