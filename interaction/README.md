# Which distances make two primes interact?

**12 December 2026 · PolyLabs Research**

The useful repetition is in the **ratio of two distances**. A pair of distances 2 and 3, another of 4 and 6, and another of 400 and 600 all read the same two local values. We can combine every multiple of 2 to 3 into one weighted term.

On 120 new pairs of primes we used the window geometry to choose how many ratios to keep. We removed **75.9% of the squared error** relative to predicting zero interaction. We got the sign right on 106 of 120 pairs. The approximation used about one weighted term per 2,000 in the direct sum. On four single-worker timing checks including setup the approximation ran **7.4 to 33.2 times faster** than this project's exact interaction counter.

[Offline interactive map](prime-interaction.html) · [Derivation](mathematics.md) · [Scores](scores.csv) · [Larger grids](budgets.csv) · [Reproduction](reproduce.md)

Save the HTML file and open it in a browser. Select a smaller prime to hold one row fixed. Follow the measured and predicted values across larger primes, vary the ratio limit and switch to the remaining difference. Each column is one tested larger prime. The map contains both complete rectangles and makes no network requests.

![Measured joint effect on 1,536 new pairs, approximation with 1,260 ratios and residual. The smaller-prime range affects how much the same number of terms recovers.](interaction.png)

## What the colours mean

We start with two known grid primes $p<q$. At each one, mark positions $x$ where $x^2-N$ is a square, including zero. Count the positions that pass both tests within a moving window $p$ wide. Our [variance prediction](../constant/README.md) estimates how much those counts spread out across all starts.

Sort inputs by whether $N$ is a nonzero square or a nonsquare at each prime. There are four equally sized groups. In each, take the mean squared variance error divided by $p^2/(192q)$. **The interaction** $I$ is one quarter of the sum of the two matching groups minus one quarter of the sum of the two mixed groups. This cancels a constant offset and any separate contribution of either prime.

The maps show $J=\sqrt{pq}\,I$ to keep larger grids visible. Green means matching square status gives greater mean squared error on average. Orange means the mixed groups do. Our score is one minus the sum of squared errors in predicting $J$ divided by the sum of $J^2$. Zero is a tie with predicting no interaction, 100% is exact and scores can go negative. This measures an effect in group averages. A good score need not make a particular input predictable.

## Testing on unseen primes

We inspected [3,072 pairs](map.csv) on the first map, then fixed the [rules](rules.md) before computing a [fresh rectangle](test.csv) and [six size bands](scale.csv). The three panels have disjoint prime sets. We evaluated every pair. There is no fitted multiplier in the distance calculation. At a limit of 64 we keep the 1,260 distinct reduced ratios whose larger member is at most 64. At 512 we keep 79,852.

| Panel | Pairs | Limit 64 | Limit 512 | Signs correct at 64 |
|---|---:|---:|---:|---:|
| First rectangle, exploratory | 3,072 | 71.3% | 96.1% | 81.8% |
| Fresh rectangle | 1,536 | 60.0% | 92.3% | 77.1% |
| Six size bands | 576 | 55.5% | 82.2% | 78.3% |
| Largest two of those bands | 192 | 41.5% | 70.6% | 75.0% |

The planned 50% and 35% thresholds for the fresh rectangle and largest two bands both held. The decline with size was uneven. The scores at 64 from smallest to largest band were **77.0%, 77.2%, 42.6%, 53.0%, 46.8% and 35.9%**. Weaker individual predictions can result even from adding terms.

We also looked for repetition in the columns themselves.

* None of the [12 rules](residues.csv) trained on the first map beat zero on the fresh rectangle. These tried the remainders of both primes at small widths, whether each prime is a square modulo the other and a combination of those tests with remainders modulo 8.
* On the [hidden corner](corner.csv) of the fresh rectangle, predicting a row by its earlier average scored −2.7%. A single shared pattern fitted to the other cells scored −6.0%. Repeating the last two columns scored −151.3%. The limit of 64 scored +55.2% on those same cells. None of the wider scans of period, width or fitted rank beat zero there. This rules out those particular predictions on this panel. More complicated patterns remain possible.

## How much can the geometry tell us in advance?

Each ratio has a weight that counts its multiples and the places where each pair fits in a window. We can sum their squares using only the smaller prime. The [derivation](mathematics.md) gives a logarithmic growth law for the sum of the squared normalised weights. A fixed limit retains a shrinking fraction. Taking ratios through the square root of the smaller prime retains a fraction tending to one half, using order $p$ terms in place of order $p^2$ after local setup.

Turning that fraction into a prediction of **actual** squared error removed assumes the signed contributions for different ratios behave like uncorrelated variables with comparable size. This is a model. The exact identities and the growth law for weights do not require it.

| Panel | Predicted share at 64 | Measured share | Predicted RMS of J | Measured RMS of J |
|---|---:|---:|---:|---:|
| Fresh rectangle | 61.67% | 60.03% | 4.918 | 4.475 |
| Six bands pooled | 55.48% | 55.50% | 5.188 | 5.025 |
| Largest two bands | 47.04% | 41.48% | 5.657 | 5.453 |

The first two rows met both pooled tolerances. The close match across all six bands hides discrepancies as large as 16 percentage points within one band. For the pooled six, a constant RMS fitted on the first map gave 4.620, while a square-root-of-log trend gave 4.955. On the fresh rectangle the flat prediction was closer than either growth model. The exact large-prime law for $I$ remains open.

## Choosing the limit for each grid

The [extension](extension.md) fixed a new group of [120 larger pairs](new.csv). We took the first limit reaching 80% of the squared weight, calculated before using the masks. The comparison with the square-root limit uses the same pairs.

| Approximate smaller prime | Pairs | Limit chosen for 80% | Score at √p | Score at chosen limit | Terms as share of direct sum |
|---:|---:|---:|---:|---:|---:|
| 50,000 | 40 | 1,858–1,997 | 24.9% | 69.3% | 0.0822% |
| 100,000 | 40 | 3,195–3,437 | 52.5% | 78.8% | 0.0608% |
| 200,000 | 40 | 5,507–5,925 | 50.0% | 76.4% | 0.0452% |
| **Pooled** | **120** | **1,858–5,925** | **45.6%** | **75.9%** | **0.0499%** |

All three planned checks passed. The chosen score was in 70–90% pooled and the square-root score in 40–70%. Each pair used less than 1% as many terms as the direct upper triangle. The totals were 576,742,586 against 1,155,888,829,332. These counts exclude setup. On **23 of 120 pairs** the chosen prediction was further from the truth than zero. A fixed limit of 4,096 scored 77.7% pooled. It used more terms than our choice on the two smaller groups and fewer on the third. The adaptive rule targets a fraction of weight. It does not optimise the cutoff for each measured answer.

On the [archive](archive.csv), the chosen limit scored 92.1% over the previous 20 additional pairs and 94.0% over four trillion-scale pairs. The latter limits ranged from 10,098 to 18,273. Those four cases used 0.0262% of the direct terms and got all signs right. These answers were already known and the sample is small.

## What did we gain on the original four groups?

A follow-up rebuilt all four class means on the 576 pairs. The direct interaction agreed with their signed combination as an exact integer on every pair. The entries below are root mean square discrepancies of the four class estimates, in parts per million of $p^2/(192q)$. Smaller is better. The shared shift uses the central expression in [equation (5)](../constant/proof.md#5-a-sharper-finite-interval). We then add the estimated interaction to the two matching groups and subtract it from the other two.

| Pairs | Two local shifts | Plus shared shift | Plus chosen ratios | With exact interaction instead |
|---|---:|---:|---:|---:|
| 576 across six sizes | 2,770.91 | 1,283.48 | 577.94 | 206.13 |
| 192 in the largest two bands | 330.97 | 178.63 | 77.83 | 17.15 |
| 20 earlier pairs | 128.75 | 80.62 | 22.10 | 5.19 |
| 4 earlier trillion-scale pairs | 12.66 | 8.72 | 2.32 | 0.92 |

These figures use the original unscaled class discrepancies. They weight the smaller grids more heavily than the map score does. The last column uses the measured interaction and shows how much of the error would remain with perfect knowledge of that part alone.

## Time with setup included

We used one CPU worker and rebuilt both local tables from scratch for every run. The approximate path includes choosing its cutoff. The exact path sums the upper triangle. Each figure is the median of three runs in seconds on the same machine. [Individual runs](timing.csv) record setup and summation separately. These four speed comparisons are descriptive.

| p | q | Exact | Approximate | Speed ratio |
|---:|---:|---:|---:|---:|
| 50,129 | 80,207 | 1.019 | 0.064 | 15.9× |
| 50,377 | 272,039 | 1.431 | 0.194 | 7.4× |
| 100,267 | 160,441 | 4.845 | 0.146 | 33.2× |
| 100,769 | 544,171 | 5.882 | 0.427 | 13.8× |

The longer cycle costs more to build as $q$ increases. That setup absorbs most of the approximate runtime in these checks. This is a speed comparison for estimating a statistic on known grids. It gives no corresponding factorisation speedup.

## Where this takes the research

For a given product and two chosen grid primes, the two square tests and the whole ratio calculation are available before factorisation. They estimate group behaviour. The missing link to recovery is whether these estimates improve a decision on a **single** input, such as which of several available grids to use. A fair next test would fix a set of possible grids, charge the cost of preparing and choosing them and measure the resulting work on unseen inputs. The mathematical question in parallel is why the squared weights give good pooled predictions despite collisions between ratios modulo a prime.
