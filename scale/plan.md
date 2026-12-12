# Scaling the exclusion proof

12 December 2026. Local plan written before scoring. The earlier 72-grid study is known.

* Test six fresh prime pairs near H = 10¹¹ and 10¹², for q/p near 1.11, 2.52 and 6.25 in each band. Use SS, SN and NS once per pair with the earlier width p, survivor definition and integer shuffle cutoffs. Enumerate all cyclic starts. No sampling.
* Primary test. With the previous group length at most floor(√p), check whether the pooled fraction of starts certified clear of both extremes remains at least 99% in each band. Check every remaining group. Require exact agreement with exhaustive counts on all 18 grids. Report per-pair results and the worst grid.
* Compare total time including masks and verification with an exhaustive scan. Use the same CPU set and number of workers per method. Include a vectorised full scan on all grids and a parallel version of the earlier scalar rolling scan on the SS case of the middle ratio at each scale. Record actual measurements, with one full run per case and method. Report time ratios for matching inputs. These timings are exploratory and the new parallel runs are separate from the earlier single-core results.
* Test a second exact exclusion using the number of possible rises and falls in a block of 512 updates. Count these using packed bits, then inspect unresolved blocks. Report its own exclusion rate and timing separately. The mathematical target is counting extreme starts on supplied midpoint maps only.
