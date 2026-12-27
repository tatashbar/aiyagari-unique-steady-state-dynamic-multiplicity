# Programs for "A Unique Steady State Does Not Determine the Future in the Aiyagari Model"

Python 3.9 or later with assertions enabled (do not use `-O`). The programs in `certificates/` and `verify.py` use only the standard library. No data are read, nothing is random and no saved output is an input. Run times are wall times on a desktop computer (Python 3.11.0). The saved outputs in `../outputs/` begin with the command that produced them.

    python3 code/verify.py

runs `algebra`, `unique`, `local`, `review_check`, `aggregates` and `welfare` in turn (4 seconds; `outputs/verify.txt`). `aggregates` and `welfare` first run the checks of `cycle`, and `welfare` those of `transition`.

| Program (`python3 code/certificates/<name>`) | Time | Output | Statement it supports |
|---|---|---|---|
| `algebra.py` | 1 s | `algebra.txt` | Theorem 1, item 1 (Section 4): calibration, return bounds, polynomial identities and signs |
| `unique.py` | 1 s | `unique.txt` | Second check of Theorem 1, item 1: interval test over all patterns of binding constraints for gross returns in [.001, .06]; also the interval arithmetic used by the other programs |
| `review_check.py` | 1 s | `review_check.txt` | Theorem 1, item 2 (Section 5): market derivatives, root locations and boundary determinant |
| `local.py` | 1 s | `local.txt` | Second check of Theorem 1, item 2: five-dimensional forward map and rank conditions (end of Section 5) |
| `cycle.py` | 1 s | `cycle.txt` | Theorem 1, item 3 (Section 6): the limiting two-cycle and its capital ratio |
| `transition.py` | 2 s | `transition.txt` | Theorem 1, item 3 (Section 6): the two complete paths, bounds (2) |
| `aggregates.py` | 1 s | `aggregates.txt` | Section 7: ratios of output and consumption on the cycle |
| `welfare.py` | 3 s | `welfare.txt` | Section 7: the table of consumption, wealth Gini and welfare |
| `params.py` | | | Exact parameters, imported by the others |

Optional programs (packages in `../requirements.txt`):

| Program | Time | Output | Use |
|---|---|---|---|
| `python3 code/technology.py` | 6 s | `technology.txt` | Lemma 2 (Section 9): symbolic identities and the cutoff .04524 (SymPy) |
| `cd code; python3 seeds.py` | 4 s | `seeds.txt` | Locates the centers and the matrix of Section 6 in floating point (mpmath); not used in any proof |

In the outputs, phase 0 is path A (high limiting capital on even dates) and phase 1 is path B. Interval endpoints are integer multiples of 10^-24, rounded outward. The printed bounds on the transitions are rounded upward. Welfare entries are in units of 1e-5, so 112 means .112 percent.
