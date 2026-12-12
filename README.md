# Primeland · Which base makes the rows line up?

> **Publication update · 12 December 2026**
>
> Further Primeland research will remain private. This repository preserves the work published up to this date.

PolyLabs Research · 12 December 2026 · [Proof](proof.md) · [Study plan](plan.md) · [Data](bounds.csv)

**We now have a computer-assisted proof draft for every odd modulus.** The [counting formula](proof.md) gives the smallest row width that preserves every midpoint weight pattern when the product and stride are coprime to the modulus. The [general proof](closure/README.md) is open for review. It has not been externally peer reviewed or formally verified.

## Can the product tell us when to search?

The [six-window forecast](routing/README.md) predicted **15,659 early hits** on 3,670,016 ordinary products of equally wide primes. We observed **15,687**. The [continuous model](routing/mathematics.md) gives a leading hit rate of about 4,573 × 2^(−B/4) for these schedules at product width B. Each additional four bits roughly halves the expected coverage.

At 86 bits the rule searched 22% of products and kept 36% of early hits. Taking the largest products alone kept almost as many. The small saving estimated after cancelling shared work disappeared in both complete timing tests. On 131,072 new products the rule cost 0.27% more CPU than always scanning. [Chart](routing/routing.png) · [Reproduction](routing/reproduce.md)

## How much does a missed window cost?

[Two timing studies](handoff/README.md) on **593,920 distinct synthetic products** checked where faster masks save time on the complete answer. For ordinary inputs the largest measured gains were **15.84% at 46 bits** and **15.54% at 48 bits**. At 128 bits the scan used 22.56% less CPU, but all 256 ordinary products required fallback and the complete savings were inconclusive.

A second test at 128 bits started with deliberately close pairs. The saving was **6.02%** with all pairs close, **1.20%** with one ordinary draw in 1,024 and **0.62%** with one in 512. The stopping points were identical in both implementations. [Chart](handoff/handoff.png) · [Offline explorer](handoff/rare-misses.html) · [Reproduction](handoff/reproduce.md)

## Can we use the interaction to choose a faster grid?

Across [two trials on 262,144 held-out products](decision/README.md), choosing the last two filters separately for each input cost more CPU than it saved. Adding the interaction estimate to the density rule gave no consistent reduction in the number of square tests.

Keeping the grid fixed and advancing its short masks with shifts saved **14.15% of complete CPU time at 40 bits and 2.78% at 48 bits** in the first-window experiment including fallback. In a separate test of the earlier multi-window solver the savings were **9.35% and 15.45%**. The change preserved every stopping point. These are small generated products on one processor. [Chart](decision/decision.png) · [Reproduction](decision/reproduce.md)

## What carries the interaction between prime cycles?

The [interaction map](interaction/README.md) groups pairs of distances in the same ratio. On 1,536 unseen pairs of primes the simplest 1,260 ratios explained **60.0%** of the squared interaction around zero. A [derivation](interaction/mathematics.md) gives a logarithmic law for the squared weights and a way to choose the number of terms before computing either mask. [See the maps](interaction/interaction.png) or [save the interactive explorer](interaction/prime-interaction.html) and open it locally.

On a further 120 larger pairs this choice removed **75.9%** of squared error versus predicting zero interaction. In four single-worker checks the approximate interaction ran 7.4 to 33.2 times faster than the exact sum including setup. These figures concern a statistic of four group averages on known grids. [Results and limits](interaction/README.md) · [Reproduction](interaction/reproduce.md)

## Why does 192 appear in the variance error?

A [proof draft](constant/proof.md) derives the mean squared error of the short-mask variance prediction for **all odd prime pairs p < q** as the smaller prime grows. Averaged over every input coprime to pq, it is asymptotic to **p²/(192q)**. For p ≥ 10,000 the relative difference from this expression is at most 48/p. This covers arbitrarily unequal primes. The error is measured in variance units before squaring.

The [full averages](constant/README.md) separate the four square classes and show how much their deviations cancel. The [chart](constant/constant.png) distinguishes 32 exact averages through about a trillion starts from three intervals through a quadrillion. The calculation takes both primes as given. On [20 additional grids](constant/classes.md), two local corrections reduced the root mean square discrepancy in predicting the four class averages by a factor of 31.8.

## How fast does the variance prediction improve?

In a [controlled study of 20,992 inputs](decay/README.md), the mean percentage error fell by about half for every sixteenfold increase in grid size. It dropped from **0.313% at a billion starts to 0.0314% at ten trillion**. All 64 matched series improved at every scale. [See the forecasts and prime ratios](decay/decay.png).

A [proof draft](decay/proof.md) gives exact cancellation of signed variance errors when averaging over one short-prime square class with the longer remainder fixed. It bounds the mean absolute relative error by an inverse fourth root of grid size. The exact leading rate for that mean absolute relative error remains open. A [separate 8,192-input check](decay/binary.md) tested a possible multiplier for the root mean square in variance units.

## How far can we measure the spread?

We counted the [complete histogram at ten trillion positions](limits/README.md#a-complete-count-at-ten-trillion-positions) in 54–59 seconds on 16 workers. The [chunk size sweep](limits/limits.png) found little reason to move beyond 3,072 phases. A separate [exact calculation](limits/mathematics.md) gave the mean and variance at **one quadrillion positions in 6.64 seconds** on one thread.

Keeping the longer prime cycle intact reduced mean absolute percentage error in predicted variance from **14.98% to 0.118% on 70 further inputs**. It beat shuffling both cycles every time in that comparison. [See the two models and their limits](limits/README.md#the-stronger-lead-for-primeland).

## Should each worker learn a chunk size?

[Choosing the chunk size during the run](adaptive/README.md) saved **7.36% with 16 workers** and **3.75% with eight** against the faster published schedule on two grids near a trillion starts each. Only the larger pool cleared 5%. Asking for 3,072 phases and shortening the last chunks came within 1.2% of learning in both pools in a separate head-to-head check. All histograms matched. [See the timings](adaptive/adaptive.png) or [try the counter](adaptive/README.md#use-the-counter).

## Can the workers finish independently?

[Independent workers](workers/README.md) cut combined time from **24.43 to 14.11 seconds** against shared batches on three grids near a trillion starts each, with every histogram unchanged. They kept the roughly 90% memory saving against the full table. On another grid, dynamic assignment saved 38.8% against round-robin with 16 workers but cost 5.2% with eight. Uneven worker progress made the difference. [See the measurements](workers/workers.png) or [try either schedule](workers/README.md#use-the-counter).

## How much of the map must stay in memory?

[Batching the jump tables](batches/README.md) and bounding the counts each worker can reach cut peak resident memory from **473.3 to 46.4 MiB** on the original trillion-position grid. The complete histogram was identical. The median time rose by 5.3% in that comparison. [See the measurements](batches/memory.png) or [try the counter](batches/README.md#try-it).

## Can gaps tell us where to jump?

The last 15 change flags gave almost no improvement in guessing the next flag across 21 trillion starts. The longer prime cycle tells us exactly where changes are possible. [Grouping up to eight such sites](gaps/README.md) built complete histograms **3.03× faster** than the earlier run walk on nine fresh grids near ten billion positions, and **3.73× faster** in one trillion-position example. All bins matched full scans. [See the measured gaps and timings](gaps/gaps.png).

## How far can we take reflection?

The [affine symmetry proof draft](affine/proof.md) gives a limit for two distinct odd primes. For every window width from 2 to pq − 2, identity and reflection are the only invertible affine changes of address that preserve every count. Local runs of equal counts still help. On nine grids of about ten billion starts, [walking between changes](affine/README.md) produced the full histogram **1.91× faster than a reflected sliding scan**. [See the example](affine/runs.png).

## Can we skip whole rows and blocks?

[Reflection](stretches/README.md) pairs rows with their reversals. Counting one of each pair cut time by **49.8%** against the earlier automatic selector across 45 grids. At a trillion starts per grid, testing two blocks together saved another 4.88% on the first panel and 6.08% on fresh grids. Smaller grids gave mixed results. Both counts matched an exhaustive scan on all 72 grids. [See the timings](stretches/stretches.png) or [try the counter](stretches/README.md#design-and-reproduction).

## Can the pattern choose a faster map?

The [automatic selector](choose/README.md) chose the fastest measured block width on **68 of 75 new grids** and was within 5% on 74. The count agreed with a complete scan on every grid. After charging the same cost for identical width choices, it saved 1.58% over always using 1,024 steps and 0.94% over choosing by size band. These are small gains on the tested processor. [See the comparison](choose/choices.png) or [try the selector](choose/README.md#use-or-reproduce).

## How much does the prime ratio explain?

In the [ratio study](ratio/README.md), the closest pair needed fewer individual checks and achieved a larger speedup than the widest pair in all 12 sets matched by grid size. Yet only one set lined up by workload at all five ratios. A [calculation that keeps the longer cycle](ratio/mathematics.md) predicts the exceptions using only the survivor total at the smaller prime.

On 120 further grids with the smaller cycle held fixed, retaining the longer pattern cut average absolute error from 525 to 10 checks per million. This estimates work on known midpoint maps. Timing also depends on setup and the cost of processing whole blocks. [See the comparison](ratio/ratio.png).

## Exact window counts at a trillion positions

The [larger-scale test](scale/README.md) covered **9.9 trillion starting positions** on 18 new grids. We can count how many times a window rises or falls within a block and use those totals to bound every count inside it. Splitting uncertain blocks of 512 steps into pieces of 64 left **0.049% of starts** to check individually. All counts matched two vectorised full scans.

Including setup, the refined method achieved a 7.13× speedup near 100 billion positions and 5.01× near a trillion against the faster scan on each grid. The gain was largest for the closest prime pairs in this small panel. The earlier mean rule continued to exclude over 99% of starts in each band but cost more than the vectorised scans. [See the results by prime ratio](scale/scale.png).

## Which windows can we safely skip?

The [two-cycle study](alignment/README.md) gives a [bound](alignment/bound.md) on how far counts can move within a group of neighbouring windows. Across 72 fresh grids, it certified **99.62% of starts** clear of both extremes. Checking the rest matched the complete scan on every grid. Near a grid size of ten billion the exact count took 3.00 seconds against 5.55 seconds on the timed prime pair. Scanning was faster at the two smaller sizes. [See the comparison](alignment/bound.png).

For a faster search that allows misses, ranking groups and selecting roughly 1% of starts per side found 99.86% of sparse and 99.89% of dense windows. Independently shuffled cycles also gave high capture. This is a way to search a known midpoint map. Its value for recovering unknown factors remains open.

## Where do extreme windows occur?

The [dense and sparse window study](tails/README.md) finds that unusually crowded or empty stretches become much rarer when the window spans a complete prime cycle. Yet their locations are partly predictable. With H = pq and p < q, we scored windows of width p using only the longer cycle at q.

On 72 fresh patterns, selecting about 1% of starts per tail caught 12.17% of sparse windows and 11.87% of dense ones. Fewer than 0.5% of the selected starts qualified. These figures describe extremes of the midpoint map. [See the chart](tails/tails.png).

## Jump to any window

The [window study and query tool](windows/README.md) count weights in a chosen interval without building the preceding list. With two comparable primes near a billion in product, looking up 64 survivors averaged 42 times faster than scanning, including setup. For 64 raw positions, scanning was faster. [See the comparison](windows/windows.png).

Across every start in each of 12 examples near a trillion, survivor count explained over 99.9997% of the variation in total weight across 64 raw positions. Fix the number of survivors at 64 instead, and at least 99.945% of windows have weight four throughout.

## How the two parts fit together

The [centred rank argument](tightening.md) covers effective moduli from ten billion upwards. Measure effective size by keeping a prime power in full when the product is a square modulo that prime and counting only the prime otherwise. This handles arbitrarily high powers on either side.

Below ten billion, individual estimates left **316,563 choices** at 123,925 distinct effective moduli for direct verification. Every choice had a product remainder whose list needed its entire length. A second implementation checked all the examples by counting ordered pairs. [See the map](closure/map.png), [download the witnesses](closure/witnesses.txt.gz) or [reproduce the proof](closure/README.md#reproduce).

The distinction between one list and a whole family matters. At modulus 105, products 31 and 19 give lists of length 18 with shortest repeats 6 and 18 respectively. The least width that works for every coprime product at 105 is 144.

In the [fixed-component experiment](fixed.md), all 1,141 combinations had a full-length example. [See how the wave changes](rank.png) when the product stays at 278 and two primes are added in turn.

## When do patterns repeat early?

The [individual period study](individual/README.md) gives a classification for prime powers. For a nonconstant list at an odd prime power, a shorter repeat can occur only at p or p² with p ≡ 3 modulo 8. Every short product at p lifts to exactly one short product at p². [See why two colours can hide a difference](individual/halves.png).

For composite moduli, we tested an exact rule using the positions of rare weights. It agreed with direct counting on 108,555 lists through effective modulus 1,001. In one [large example](individual/README.md#4-a-single-intervening-midpoint-can-suffice), a single midpoint certifies a period of 250,026,000,100 without building the list.

[The symmetry study](symmetry.md) covers 6,431,524 lists. Keeping the product at 278, the map at 55 uses its whole list. Adding 7 makes the two halves identical. Adding 13 removes that repeat. [See the three maps](symmetry.png).

The [harmonic argument](harmonics.md) proves that early repeats become rare when the primes with nonsquare products stay fixed and the square components grow. It also gives a sufficient condition for a full-length example when both sides grow.

## Is it quicker to query a few positions?

In the [period timing study](speed/README.md), a rank lookup method averaged 1.88 ms against 120.42 ms for a scan with early stopping on 12 follow-up cases near ten billion. The two primes were comparable in size. With one prime fixed at 11 and a modulus near a million, the scan was about twice as fast. The measurements include preparation. They describe the cost of determining the repeat. [See the comparison](speed/comparison.png).

## Earlier proofs for special cases

* **Every product of powers of 3, 5, 7, 11 and 13.** The [proof through 13](overlap.md) allows any of these primes to be absent. The [earlier proof through 11](mixed-case.md) gives the circle argument. The extension groups components together and checks [2,049 finite cases](overlap_cases.csv).
* **Any odd prime power**, alone or multiplied by 3 or 9, is covered by the [basic proof](proof.md).
* **Square product remainders.** For any odd modulus other than 3 or 9, at least one invertible square needs its entire list of surviving positions. The [circle proof](square-case.md) works for any number of prime factors. The [examples](square_examples.csv) give one such remainder for each applicable modulus in the study.

For any fixed finite set of odd primes, the question for all their powers [reduces to finitely many cases](mixed-case.md). The circle proofs use exact finite computations. These are research arguments, open to review.

## What repeats

Choose an odd modulus M ≥ 3. For a product remainder N coprime to M, go through the possible midpoints x in order modulo M. Count how many ordered pairs of remainders have product N and midpoint x. Discard empty positions. The remaining counts are the weights we draw. A row width works when every new row starts at the same point in the weight pattern.

For example, take M = 5 and N = 1. The possible pairs are (1,1), (2,3), (3,2) and (4,4). Their midpoints modulo 5 are 1, 0, 0 and 4, since a midpoint x satisfies 2x ≡ u+v modulo 5. The counts in order are 2, 1, 0, 0, 1. Removing zeros gives the repeating list **2, 1, 1**.

At M = 105, three product remainders 1, 19 and 22 have shortest repeats 24, 18 and 16. Any common width must be a multiple of all three. Their least common multiple is 144, and the counting argument proves that 144 works for every other remainder too. No single pattern needs to span 144 positions.

![Three maps showing the 24-position repeat at width 144, the 120-position repeat drifting at width 144 and the same repeat aligned at width 120](rows.png)

In the top panel the three colours mean weights 1, 2 and 4. In the other two they mean 2, 4 and 8. For M = 1,155 and N = 211 the row advances 144 mod 120 = 24 places per line, so the sixth row matches the first. Width 120 fixes this one pattern. For all product remainders together the smallest width is 4,320. Remainders 1, 211, 661 and 232 require repeats 144, 120, 108 and 96, respectively.

## Which changes matter?

The last two digits in base b divide the surviving positions into b² columns. Every pattern lines up exactly if the common repeat divides b². The same rule holds for any number of digits. The pattern and its starting point must already be known.

| Modulus M | Change from 105 | Common repeat | Smallest base for two digits | Base-12 digits needed |
|---:|:---|---:|---:|---:|
| 35 | Remove 3 | 72 | 12 | 2 |
| 105 | Original | 144 | 12 | 2 |
| 315 | Replace 3 with 9 | 144 | 12 | 2 |
| 525 | Replace 5 with 25 | 336 | 84 | No fixed count |
| 735 | Replace 7 with 49 | 576 | 24 | 3 |
| 945 | Replace 3 with 27 | 288 | 24 | 3 |
| 1,155 | Add a factor of 11 | 4,320 | 360 | No fixed count |
| 1,365 | Add a factor of 13 | 6,048 | 504 | No fixed count |
| 1,785 | Add a factor of 17 | 10,368 | 144 | 4 |
| 15,015 | Add 11 and 13 | 181,440 | 2,520 | No fixed count |
| 255,255 | Add 11, 13 and 17 | 13,063,680 | 30,240 | No fixed count |

The useful contrast is **11 versus 17**. With 11 there are five or six possible midpoint remainders, depending on the product. The factor of five in the common repeat can never divide a power of 12. With 17 the counts are eight or nine. The repeat grows even more, yet four base-12 digits suffice. What matters is which primes divide the repeat.

Replacing 3 with 9 kept the common repeat in all 372 matched comparisons. Locally, both admit one or two surviving positions per effective cycle with constant weights. The actual positions and weights can change. At 27 the weights can vary within a cycle, so the same reasoning no longer applies.

## What the checks establish

The [plan](plan.md) fixed the counting rule and the test of whether its bound was attained. The closed expression and the proof for special families came afterwards.

* For every odd modulus from 3 to 501 we checked every coprime product remainder, 51,032 lists across 250 moduli.
* We extended the check to every odd modulus through 10,001 and 14 larger examples through 435,435. For the larger cases it suffices to find lists whose shortest periods already require the predicted common width. The [10,936 witnesses](witnesses.csv) record these lower bounds across the full study. No case was left undecided.
* [Independent verification](certify.py) counted 62,841,382 ordered pairs using modular inverses, rebuilt 61,554 lists and measured their periods with a different algorithm. It also checked the bases. The [construction check](construction.csv) tested 1,165 examples of the proof for special families.

[Full table](bounds.csv) · [Audit totals](audit.json) · [Formula checks](law.json). In the table, unit_count, shortened and largest_seen describe only lists examined. A blank digits_in_12 means that no fixed number suffices for arbitrarily long lists.

## What this buys us

A common width preserves all the weight information once the pattern is known. It can be much larger than the width needed for one pattern. This study measures neither the information about the true position in new data nor the time needed to find it. A larger repeat alone gives no evidence of a better prediction.

## Why 13 matters

At 15,015, changing the square status of one prime at a time from the all-square case gives a common repeat of 30,240. Changing 5 and 13 together, then 7 and 13 together, brings it to **181,440**. The [worked example](overlap.md) explains when to group primes this way.

We also checked all 5,760 invertible remainders at 15,015. Every one of the 5,400 nonconstant lists needs its full length. Two lists had repeated early at 1,155. [See what happened to their patterns](overlap.md#how-often-does-a-shorter-repeat-occur).

Storing the shortest individual repeats saved 0.089% of the nonconstant entries in the [exhaustive composite panel](individual/panels.csv). A separate [timing comparison](speed/README.md) measures the cost of finding the period, including building and ordering local sets.

## Reproduce

Run from this directory with Python 3.10 or later. The plots use NumPy and Matplotlib. The interaction report uses NumPy for its matrix fit. The [grid decision study](decision/reproduce.md) also needs python-flint and a C++17 compiler on Linux. The [fallback](handoff/reproduce.md) and [routing](routing/reproduce.md) checks use python-flint and NumPy. Repeating the original multi-window timings requires a separate source archive. The finite proof, symmetry and fixed-component studies also need g++ with C++17 and OpenMP. Run the checks with assertions enabled.

    sha256sum -c plan.sha256
    python3 -B periods.py
    python3 -B certify.py
    python3 -B law.py
    python3 -B square_check.py
    python3 -B square_examples.py
    python3 -B mixed_check.py
    python3 -B mixed_audit.py
    python3 -B overlap.py
    python3 -B overlap_audit.py
    python3 -B overlap_census.py
    sha256sum -c symmetry-plan.sha256
    OMP_NUM_THREADS=10 python3 -B symmetry.py
    python3 -B symmetry_harmonics.py
    sha256sum -c fixed-plan.sha256
    OMP_NUM_THREADS=10 python3 -B fixed.py
    python3 -B rank_check.py
    python3 -B rank_constants.py
    python3 -B tightening.py
    python3 -B tightening_check.py
    OMP_NUM_THREADS=12 python3 -B closure/run.py
    python3 -B closure/plot.py
    python3 -B individual/run.py
    python3 -B individual/plot.py
    python3 -B speed/run.py
    python3 -B speed/plot.py
    python3 -B windows/run.py
    python3 -B windows/plot.py
    OMP_NUM_THREADS=16 python3 -B tails/run.py --full
    python3 -B tails/plot.py
    OMP_NUM_THREADS=12 python3 -B alignment/run.py
    python3 -B alignment/plot.py
    python3 -B scale/run.py --data-only
    python3 -B scale/plot.py
    python3 -B ratio/run.py
    python3 -B ratio/plot.py
    python3 -B choose/run.py
    python3 -B choose/follow.py
    python3 -B choose/contrast.py
    python3 -B choose/plot.py
    python3 -B stretches/run.py
    python3 -B stretches/plot.py
    python3 -B affine/check.py
    python3 -B affine/hist.py
    python3 -B affine/plot.py
    python3 -B gaps/run.py
    python3 -B gaps/plot.py
    python3 -B batches/check.py
    python3 -B batches/plot.py
    python3 -B workers/check.py
    python3 -B workers/plot.py
    python3 -B adaptive/check.py
    python3 -B adaptive/plot.py
    python3 -B limits/check.py
    python3 -B limits/plot.py
    python3 -B limits/spread.py
    python3 -B decay/check.py
    python3 -B decay/plot.py
    python3 -B constant/check.py
    python3 -B constant/compare.py --check
    python3 -B constant/contrast.py
    python3 -B constant/plot.py
    python3 -B interaction/check.py
    python3 -B interaction/report.py --check
    python3 -B interaction/combined.py
    python3 -B interaction/timing.py
    python3 -B interaction/explorer.py --check
    python3 -B interaction/plot.py
    python3 -B decision/train.py
    python3 -B decision/verify.py --full
    OPENBLAS_NUM_THREADS=1 python3 -B decision/scores.py --check
    OPENBLAS_NUM_THREADS=1 python3 -B decision/replica.py
    python3 -B decision/transfer.py
    python3 -B decision/plot.py
    python3 -B handoff/verify.py
    python3 -B handoff/sparse.py
    python3 -B handoff/overlap.py
    OPENBLAS_NUM_THREADS=1 python3 -B handoff/score.py --check
    OPENBLAS_NUM_THREADS=1 python3 -B handoff/sparse_score.py --check
    python3 -B handoff/explorer.py --check
    python3 -B handoff/plot.py
    python3 -B routing/audit.py --check
    OPENBLAS_NUM_THREADS=1 python3 -B routing/report.py --check
    python3 -B routing/law.py --check
    python3 -B routing/contributions.py --check
    OPENBLAS_NUM_THREADS=1 python3 -B routing/confirmation.py --check --verify
    python3 -B routing/plot.py
    python3 -B plot_rank.py
    python3 -B plot_symmetry.py
    python3 -B plot_families.py
    python3 -B plot_overlap.py
    sha256sum -c results.sha256

Use results.sha256 to check the saved files. Rendering the plots with different fonts or library versions may change their checksums.
