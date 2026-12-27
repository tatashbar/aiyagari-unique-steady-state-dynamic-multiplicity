# Programs for "A Unique Steady State Does Not Determine the Future in the Aiyagari Model"

Python 3.11 or later with assertions enabled (do not use `-O`), and GNU `g++` with C++17 for seven programs in `benchmark/` (`direct3`, `direct_check`, `direct4`, `fourth_check`, `direct5`, `cone`, `large`). `verify.py` and the programs it starts use only the standard library. Nothing is random and no saved output is an input. The programs in `annual/`, `corridor/` and `benchmark/` read tables of proposed bounds that are kept beside them (the `.txt` files), and verify every inequality that the proofs need of them; it does not matter how the tables were found. Run times are wall times on a desktop computer (Python 3.11.0). The saved outputs in `../outputs/` begin with the command that produced them.

    python3 code/verify.py

runs all checks used in the proofs (about fifty minutes; `outputs/verify.txt`). `aggregates` and `welfare` first run the checks of `cycle`, and `welfare` those of `transition`.

## The five-state economy and the matched moments

| Program (`python3 code/certificates/<name>`) | Time | Output | Statement it supports |
|---|---|---|---|
| `algebra.py` | 1 s | `algebra.txt` | Theorem 1, item 1 (Section 4): calibration, return bounds, polynomial identities and signs |
| `unique.py` | 1 s | `unique.txt` | Second check of Theorem 1, item 1: interval test over all patterns of binding constraints for gross returns in [.001, .06]; also the interval arithmetic used by the other programs |
| `review_check.py` | 1 s | `review_check.txt` | Theorem 1, item 2 (Section 5): market derivatives, root locations and boundary determinant |
| `local.py` | 1 s | `local.txt` | Second check of Theorem 1, item 2: five-dimensional forward map and rank conditions (end of Section 5) |
| `cycle.py` | 1 s | `cycle.txt` | Theorem 1, item 3 (Section 6): the limiting two-cycle and its capital ratio |
| `transition.py` | 2 s | `transition.txt` | Theorem 1, item 3 (Section 6): the two complete paths, bounds (2) |
| `aggregates.py` | 1 s | `aggregates.txt` | Section 7: ratios of output and consumption on the cycle |
| `welfare.py` | 2 s | `welfare.txt` | Section 7: the table of consumption, wealth Gini and welfare |
| `policy_audit.py` | 3 s | `policy_audit.txt` | Theorem 6 (Section 13): paths and welfare with and without the full tax |
| `policy_branch.py` | 4 s | `policy_branch.txt` | Theorem 6: contraction for all tax rates between zero and two percent |
| `policy_marginal.py` | 4 s | `policy_marginal.txt` | Theorem 6: bounds on the welfare derivatives along both branches (runs the two programs above first) |
| `benchmark_match.py` | 1 s | `benchmark_match.txt` | Proposition 1 (Section 15.4): signs on the four faces of the rectangle, range of productivity, wealth slack |
| `params.py` | | | Exact parameters, imported by the others |

## The annual two-state economy and the narrow-risk example

| Program (`python3 code/<name>`) | Time | Output | Statement it supports |
|---|---|---|---|
| `annual/household.py` | 10 s | `household.txt` | Theorem 4 (Section 11.2): both household enclosures on the whole range of wealth (`R104044.txt`, `R104049.txt`) |
| `annual/moments.py` | 12 s | `moments.txt` | Theorem 4: return bracket and the two stationary moments (`witness00.txt`, `witness01.txt`, `witness10.txt`, `witness11.txt`) |
| `annual/moments_crosscheck.py` | 54 s | `moments_crosscheck.txt` | Second, separately written check of the two programs above |
| `corridor/bounds.py` | 13 s | `corridor_bounds.txt` | Theorem 7 (Section 14.1): the bounds 1 <= x < 1.42 |
| `corridor/check.py` | 3 min | `corridor_check.txt` | Theorem 7 (Section 14.2): the bound x < 1.13 (`cap*.txt`, `forced*.txt`; uses `dyn.py`, `egmproof.py`, `bounds.py`) |
| `annual/tail.py` | 2 s | `tail.txt` | Theorem 7 (Section 14.4): probability of high stationary wealth (`tail.txt`) |
| `annual/global_energy.py` | 22 s | `global_energy.txt` | Theorem 7 (Section 14.4): the bounds (G) (`energy0.txt`, `energy1.txt`); constants of Section 14.6 |
| `verify_entropy.py` | 1 s | `verify_entropy.txt` | Example after Theorem 9 (Section 15.2) |

## Higher risk aversion and other earnings processes

| Program (`python3 -B -S code/curvature/<name>`) | Time | Output | Statement it supports |
|---|---|---|---|
| `fixed_gamma.py` | 13 s | `curvature_fixed_gamma.txt` | Theorem 12 (Section 17.1): clearing faces, household inequalities, loss ratio, earnings moments (159 states) |
| `design_crosscheck.py` | 19 s | `curvature_design_crosscheck.txt` | Theorem 13 (Section 17.2): the same for the 684-state process |
| `stochastic.py` | 18 s | `curvature_stochastic.txt` | Theorem 14 (Section 17.3): the same for the 240-state process with a shock during saving |
| `stoch_constants.py` | 1 s | `curvature_stoch_constants.txt` | Theorem 14: second check of the constants |
| `box.py` | 11 s | `curvature_box.txt` | Theorem 15 (Section 18): price comparison over the range of the three parameters, polynomial bounds, loss below .8, moments of the 24-site chain |
| `price.py` | 1 s | `curvature_price.txt` | Theorem 15: second check of the price comparison |
| `identities.py` | 1 s | `curvature_identities.txt` | Theorems 15 and 16: polynomial identities; innovation bounds and the margin at resets |
| `labor.py` | 5 s | `curvature_labor.txt` | Theorem 16: generates the earnings process one date at a time and checks timing and budgets on a short input |
| `site.py` | 14 s | `curvature_site.txt` | Proposition 3 (Section 18.2): both 20-site processes |
| `site_crosscheck.py` | 25 s | `curvature_site_crosscheck.txt` | Proposition 3: second check; reads the table from the LaTeX source in `../paper/` |
| `high.py` | 1 s | `curvature_high.txt` | Section 19.3: rational bounds of the test that uses the earnings term |
| `audit_constants.py` | 1 s | `curvature_audit_constants.txt` | Theorem 17 and Section 19.3: scalar constants |

## The two-state benchmark at risk aversion two to five

Run these inside `code/benchmark`. The tables beside them (51 MB) are proposed bounds; the programs verify every inequality that is used.

| Program (`python3 -B -S <name>`) | Time | Output | Statement it supports |
|---|---|---|---|
| `verify2.py --others` | 4 min | `benchmark_verify2.txt` | Proposition 4 (Section 20.1): household bounds, clearing signs at risk aversion two to five, moments at two (`R*.txt`, `p*_mean.txt`, `tails2_*.txt`; uses `bounds.py`, `poisson.py`, `tails.py`, `moments2.py`) |
| `independent.py .` | 9 s | `benchmark_independent.txt` | Proposition 4: second check of the means and tails |
| `price.py` | 15 s | `benchmark_price.txt` | Theorem 19 (Section 20.4): comparison of stationary prices at integer risk aversion; derivative margins used in Theorem 24 |
| `region.py` | 3 min | `benchmark_region.txt` | Theorem 19: whole intervals of risk aversion (six more tables; uses `wide.py`) |
| `bound2.py` | 5 min | `benchmark_bound2.txt` | Theorem 18 (Section 20.2): bounds on capital |
| `energy.py` | 94 s | `benchmark_energy.txt` | Theorem 18 (Section 20.3): integrated comparison, bound .751401 |
| `crosscheck.py energy.py .` | 4 min | `benchmark_crosscheck.txt` | Theorem 18: second integration on a finer partition, bound .584903 |
| `local.py` | 56 s | `benchmark_local.txt` | Theorem 20 (Section 20.5): expected costs (`q*.txt`; uses `law.py`) |
| `local_area.py .` | 75 s | `benchmark_local_area.txt` | Theorem 20: second integration by quantiles |
| `bound3.py` | 5 min | `benchmark_bound3.txt` | Section 20.6: bounds on capital at three (`u*.txt`) |
| `gridcheck.py .` | 4 s | `benchmark_gridcheck.txt` | Section 20.6: second check of the upper arrays |
| `bound45.py` | 53 s | `benchmark_bound45.txt` | Section 20.6: bounds on capital at four and five |
| `tail45.py` | 59 s | `benchmark_tail45.txt` | Section 20.6: the ceilings 2.14 and 2.32 |
| `higher_check.py` | 96 s | `benchmark_higher_check.txt` | Section 20.6: second check of these ceilings |
| `Jbound.py` | 20 s | `benchmark_Jbound.txt` | Section 20.7: bound on the consumption ratio of the two states |
| `constants.py` | 1 s | `benchmark_constants.txt` | Theorem 21 (Section 20.8): constants for the slack terms |
| `guard3.py` | 1 s | `benchmark_guard3.txt` | Theorem 21: corridor, floors and discount checks |
| `direct3.py` | 82 s | `benchmark_direct3.txt` | Theorem 21: integrated comparison, bound .943316 (compiles `direct3.cpp`) |
| `direct_check.py .` | 6 min | `benchmark_direct_check.txt` | Theorem 21: replays all rectangle minima in Python integers; second integration, bound .943310 |
| `large.py` | 2 min | `benchmark_large.txt` | Theorem 21: second verification with guarded floating-point intervals, bound .962249 (compiles `large.cpp`) |
| `direct4.py` | 2 min | `benchmark_direct4.txt` | Theorem 22 (Section 20.9): integrated comparison, bound .945884 (compiles `direct4.cpp`) |
| `fourth_check.py .` | 12 min | `benchmark_fourth_check.txt` | Theorem 22: replay and second integration, bound .945874 |
| `Jnear.py` | 12 s | `benchmark_Jnear.txt` | Theorem 23 (Section 20.10): narrower bounds on the consumption ratio |
| `five_constants.py` | 1 s | `benchmark_five_constants.txt` | Theorem 23: scalar constants |
| `direct5.py` | 10 min | `benchmark_direct5.txt` | Theorem 23: integrated comparison, bound .997259 (compiles `direct5.cpp`) |
| `cone.py . --four` | 10 min | `benchmark_cone.txt` | Theorem 23: replay of the special cases and second integration, bound .997229 |
| `implications.py` | 1 s | `benchmark_implications.txt` | Section 20.11: table of necessary departures; risk in lifetime earnings |

The programs that compile C++ use 128-bit integers and `-fsanitize=signed-integer-overflow`, so that an overflow stops the run. They were written for Linux. The saved outputs were made on Windows with GNU g++ 16.2 (WinLibs), which has no library for this check; there `-fsanitize-trap=all` and `-static` were added to the compiler call and standard output was set to binary mode. The line `#include<cassert>` was added to `direct3.cpp`, `direct4.cpp` and `direct5.cpp`, which this compiler needs.

## The four-state economy

| Program | Time | Output | Statement it supports |
|---|---|---|---|
| `python3 -B code/four_state/second.py` | 1 s | `four_state_second.txt` | Runs `four.py` first: Theorem 26 (Section 21), derivatives, roots and projection tests, and the increases of capital, output and consumption on the first cycle. Then the enclosure of the second cycle (proved in Paper 3, Section 16.7) |
| `bash code/four_state/replay.sh` | 1 min | `four_state_*.txt` | Optional (SymPy): recomputes the first cycle and the unique stationary price of Paper 1, Section 15, by several methods, then runs `second.py` |

The exact earnings and wealth levels are in `four_state/cert_worker/exact_spell_large_independent.json`; `rebuild_main_certificate.py` derives them again.

## Optional programs (packages in `../requirements.txt`)

| Program | Time | Output | Use |
|---|---|---|---|
| `python3 code/technology.py` | 6 s | `technology.txt` | Lemma 2 (Section 9): symbolic identities and the cutoff .04524 (SymPy) |
| `cd code; python3 seeds.py` | 3 s | `seeds.txt` | Locates the centers and the matrix of Section 6 in floating point (mpmath); not used in any proof |
| `cd code; python3 policy_seeds.py` | 3 s | `policy_seeds.txt` | The same for the centers of Section 13 with the tax (mpmath) |
| `python3 code/benchmark_numeric.py` | 4 s | `benchmark_numeric.txt` | Locates the match of Proposition 1 in floating point (NumPy, SciPy) |
| `python3 code/search/crosscheck.py` | 11 s | `search_crosscheck.txt` | Section 12.3: compares the linear response with finite differences (NumPy, SciPy) |
| `python3 code/search/sweep.py` | 3 min | `search_sweep.csv` | Section 12.3: the 324 cases, in floating point (NumPy, SciPy); 94 lines marked ValueError are the cases without a positive-rate bracket |

`search/spectral.py` and `search/tail.py` hold the functions that the search uses. `annual/generate_household.py` and the options `--generate` (`annual/moments.py`, `annual/tail.py`, `annual/global_energy.py`) and `--make` (`corridor/check.py`) find the tables again in floating point and overwrite them: use them only in a copy. The same holds for `benchmark/generate.py`, `benchmark/generate_wide.py` (both use `explore.py`) and the option `--generate` of `benchmark/poisson.py`, `benchmark/tails.py` and `benchmark/law.py` (the last needs `fast.cpp`, compiled as `fast`).

In the outputs, phase 0 is path A (high limiting capital on even dates) and phase 1 is path B. Interval endpoints for the five-state economy are integer multiples of 10^-24, rounded outward. The printed bounds on the transitions are rounded upward. Welfare entries are in units of 1e-5, so 112 means .112 percent; those of the tax programs are in units of 1e-9, and their consumption equivalents in units of 1e-6 percent.
