# A Unique Steady State Does Not Determine the Future in the Aiyagari Model

Tohid Atashbar. Version 1.0, 26 December 2026. Not yet peer reviewed.
DOI: https://doi.org/10.5281/zenodo.25672812 (all versions). Version 1.0: https://doi.org/10.5281/zenodo.25672813

**Work in progress.** This text is still being revised. The latest version is always in this repository: check here for updates.

Uniqueness and Dynamics in the Aiyagari Model — Research Series, Paper 2. The series has three papers, all work in progress; for the most recent version of each, check its GitHub repository:

- Paper 1: [A Unique Steady State Does Not Guarantee Convergence in the Aiyagari Model](https://github.com/tatashbar/aiyagari-unique-steady-state-no-convergence), https://doi.org/10.5281/zenodo.25672721
- Paper 2 (this repository): [A Unique Steady State Does Not Determine the Future in the Aiyagari Model](https://github.com/tatashbar/aiyagari-unique-steady-state-dynamic-multiplicity), https://doi.org/10.5281/zenodo.25672812
- Paper 3: [Stationary Uniqueness, Dynamic Determinacy, and Global Convergence in the Aiyagari Model](https://github.com/tatashbar/aiyagari-uniqueness-determinacy-convergence), https://doi.org/10.5281/zenodo.25672814

## What this is

A paper (`paper/a_unique_steady_state_does_not_determine_the_future.pdf`, with its LaTeX source, one file with the reference list and the figure inside), the programs behind its computer-assisted steps (`code/`), and their saved outputs (`outputs/`).

## The question

Can an economy leave its unique steady state without an aggregate shock? In a five-state Aiyagari economy, the stationary joint distribution of wealth and productivity admits a continuum of competitive paths that return to it and two paths that approach opposite phases of a permanent cycle. Capital on the latter paths differs after one period by almost 30% of stationary capital. Households finance a predictable earnings decline at a cost that depends on the order of future returns. Their saving choices sustain distinct price sequences. Polynomial identities establish global stationary uniqueness, and a contraction on infinite sequences verifies both transitions. The result persists under small changes in primitives, including changes that give every labor transition positive probability. The example establishes possibility and is not a calibration: depreciation is 99.9%, the capital share is about 0.3% and the stationary net return is negative. This is Paper 2 of the series "Uniqueness and Dynamics in the Aiyagari Model", which has three papers; the footnote on page 1 lists them with their repositories. The paper has not yet been peer reviewed.

## Results and their status

1. **Theorem 1.** One five-state Aiyagari economy (discount factor .96, relative risk aversion 2, no aggregate shocks) has exactly one stationary equilibrium, with capital K* and joint law mu*. From mu*, every date-1 capital in an open interval around K* occurs on an equilibrium path that returns to the stationary equilibrium. From the same mu*, two further paths have date-1 capital between .85447 and .85448 and between 1.15426 and 1.15427 times K*, and approach opposite phases of a two-cycle whose capital ratio is between 1.34682 and 1.34683. The conclusions hold for all nearby primitives, including open sets of strictly positive transition matrices. *Proved, computer-assisted: signs and bounds by exact rational or outward-rounded interval arithmetic, the rest by the proofs in the text.*
2. **Lemma 1.** The Euler inequalities, with equality at positive saving, are sufficient for optimality against every feasible deviation. *Proved.*
3. **Lemma 2.** In the four-stage spell studied here, the sign condition used for the local result requires depreciation above .95476 and a capital share below .04524. *Proved; identities also checked symbolically.*
4. **Consumption, inequality and welfare on the two paths** (table of Section 7). Relative to staying at the steady state, the ex ante gain is between .112 and .113 percent on one path and between -.364 and -.363 percent on the other; neither is a Pareto improvement. *Certified enclosures.*

## What is known and is used as such

The model is that of Aiyagari (1994). Walsh and Young (2024) compute self-fulfilling transitions between different steady states. Walsh (2026), Liu and Tian (2026) and Atashbar (2026, https://github.com/tatashbar/aiyagari-positive-return-multiplicity) concern the number of steady states. In the deterministic one-sector model with unequal discount factors and a no-borrowing constraint, a unique steady state (Becker, 1980) can occur together with a two-cycle (Becker and Foias, 1987), and Sorger (1994) studies cycles and indeterminacy. Calvet (2001) obtains a continuum of equilibria, including a two-cycle, together with a unique steady state in an exchange economy with endowment risk, and Angeletos and Calvet (2005) obtain indeterminacy and a limit cycle with idiosyncratic investment risk; Toda and Walsh (2024) survey such results. Auclert et al. (2025) give a related test for local determinacy, and Hagedorn (2026) gives a criterion for it in incomplete-markets models with government bonds. The five-state labor process comes from Paper 1 of the series. The proofs use standard tools: Euler inequalities and concavity, Rouché's theorem, contractions on spaces of sequences and Brouwer's theorem. Section 10 of the paper gives the comparisons.

## Limits

The example establishes possibility and is not a calibration. Depreciation is 99.9%, the capital share is about 0.315%, the gross return is 0.0234375, and earnings fall severely in one state. The neighborhood of primitives in Theorem 1 is open, but we give no bound on its size. It may be very small, because the cycle reacts strongly to small changes in the primitives. Lemma 2 concerns one sign condition in a four-stage spell and is not a necessary condition for multiplicity in general. The welfare figures refer to this example only.

## How to check

Python 3.9 or later, with assertions enabled (do not use `-O`). From the top folder:

    python3 code/verify.py

This runs all checks in a few seconds and stops at any failed check; it needs no package beyond the standard library. Compare with `outputs/verify.txt`. Each program can also be run alone; `code/README.md` gives the command, the run time and the statement each one supports. Two optional programs need the packages in `requirements.txt`. To rebuild the paper, run `pdflatex a_unique_steady_state_does_not_determine_the_future.tex` three times in `paper/`; the figure is drawn with TikZ.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of three AI systems, Astra 6.3 (OpenAI), Claude Fable 5.2 and Claude Opus 5.6 (Anthropic), along with his own AI modeling tool, Economic Modeling Studio ("The Studio"), https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance. The author chose the problem, directed the work at each stage, decided which results to pursue and set the standards of verification. Under that direction the results, their proofs, the programs and the first version of the text were obtained with Astra 6.3. The programs were run again and the proofs and the text were checked separately with the Claude systems. These checks led to an exact statement of the primitives that may vary in Section 8, a warning on the size of the neighborhood, and a fuller account of earlier work; no number and no step of a proof needed a correction. The author is responsible for the content and for any errors. The results have not yet been peer reviewed.

See the section of that name in the paper.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *A Unique Steady State Does Not Determine the Future in the Aiyagari Model.* Version 1.0, 26 December 2026. Zenodo. https://doi.org/10.5281/zenodo.25672812 (all versions); https://github.com/tatashbar/aiyagari-unique-steady-state-dynamic-multiplicity.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
