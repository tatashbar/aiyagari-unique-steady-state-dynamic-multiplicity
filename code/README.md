# Programs for "A Unique Steady State Does Not Determine the Future in the Aiyagari Model"

Python 3.9 or later with assertions enabled (do not use `-O`). `verify.py` and the programs it starts use only the standard library. Nothing is random and no saved output is an input. The programs in `annual/` and `corridor/` read tables of proposed bounds that are kept beside them (the `.txt` files), and verify every inequality that the proofs need of them; it does not matter how the tables were found. Run times are wall times on a desktop computer (Python 3.11.0). The saved outputs in `../outputs/` begin with the command that produced them.

    python3 code/verify.py

runs all checks used in the proofs (about five minutes; `outputs/verify.txt`). `aggregates` and `welfare` first run the checks of `cycle`, and `welfare` those of `transition`.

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

## Optional programs (packages in `../requirements.txt`)

| Program | Time | Output | Use |
|---|---|---|---|
| `python3 code/technology.py` | 6 s | `technology.txt` | Lemma 2 (Section 9): symbolic identities and the cutoff .04524 (SymPy) |
| `cd code; python3 seeds.py` | 3 s | `seeds.txt` | Locates the centers and the matrix of Section 6 in floating point (mpmath); not used in any proof |
| `cd code; python3 policy_seeds.py` | 3 s | `policy_seeds.txt` | The same for the centers of Section 13 with the tax (mpmath) |
| `python3 code/benchmark_numeric.py` | 4 s | `benchmark_numeric.txt` | Locates the match of Proposition 1 in floating point (NumPy, SciPy) |
| `python3 code/search/crosscheck.py` | 11 s | `search_crosscheck.txt` | Section 12.3: compares the linear response with finite differences (NumPy, SciPy) |
| `python3 code/search/sweep.py` | 3 min | `search_sweep.csv` | Section 12.3: the 324 cases, in floating point (NumPy, SciPy); 94 lines marked ValueError are the cases without a positive-rate bracket |

`search/spectral.py` and `search/tail.py` hold the functions that the search uses. `annual/generate_household.py` and the options `--generate` (`annual/moments.py`, `annual/tail.py`, `annual/global_energy.py`) and `--make` (`corridor/check.py`) find the tables again in floating point and overwrite them: use them only in a copy.

In the outputs, phase 0 is path A (high limiting capital on even dates) and phase 1 is path B. Interval endpoints for the five-state economy are integer multiples of 10^-24, rounded outward. The printed bounds on the transitions are rounded upward. Welfare entries are in units of 1e-5, so 112 means .112 percent; those of the tax programs are in units of 1e-9, and their consumption equivalents in units of 1e-6 percent.
