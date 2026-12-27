# A Unique Steady State Does Not Determine the Future in the Aiyagari Model

Tohid Atashbar. Version 1.1, 26 December 2026. Not yet peer reviewed.
DOI: https://doi.org/10.5281/zenodo.25672812 (all versions). Version 1.1: https://doi.org/10.5281/zenodo.25674306

**Work in progress.** This text is still being revised. The latest version is always in this repository: check here for updates.

Uniqueness and Dynamics in the Aiyagari Model — Research Series, Paper 2. The series has three papers, all work in progress; for the most recent version of each, check its GitHub repository:

- Paper 1: [A Unique Steady State Does Not Guarantee Convergence in the Aiyagari Model](https://github.com/tatashbar/aiyagari-unique-steady-state-no-convergence), https://doi.org/10.5281/zenodo.25672721
- Paper 2 (this repository): [A Unique Steady State Does Not Determine the Future in the Aiyagari Model](https://github.com/tatashbar/aiyagari-unique-steady-state-dynamic-multiplicity), https://doi.org/10.5281/zenodo.25672812
- Paper 3: [Stationary Uniqueness, Dynamic Determinacy, and Global Convergence in the Aiyagari Model](https://github.com/tatashbar/aiyagari-uniqueness-determinacy-convergence), https://doi.org/10.5281/zenodo.25672814

## What this is

A paper (`paper/a_unique_steady_state_does_not_determine_the_future.pdf`, with its LaTeX source, one file with the reference list and the figure inside), the programs behind its computer-assisted steps with the tables of proposed bounds that they verify (`code/`), and their saved outputs (`outputs/`).

Version 1.1 adds Sections 10 to 15: uniqueness of the path from the stationary distribution in an annual two-state economy (Theorem 7), general tests for uniqueness of paths, a tax that is ranked oppositely on the two transitions of Theorem 1, and a comparison of two economies with the same three earnings moments. Theorem 1 did not change.

## The question

Can an economy leave its unique steady state without an aggregate shock? We obtain opposite answers in two Aiyagari economies. In a five-state example, the stationary distribution admits a continuum of paths returning to it and two paths approaching opposite phases of a cycle. The latter paths reverse the welfare ranking of a one-time tax. This example uses extreme technology: depreciation is 99.9%, the capital share is about 0.3% and the stationary net return is negative. It establishes possibility and is not a calibration. In a persistent two-state annual benchmark, the only perfect-foresight equilibrium from the stationary distribution is to stay there. This exclusion covers departures of any size and persists under small changes in primitives. It concerns paths from that distribution; other initial distributions and the rest of the annual parameter range remain open. Matching earnings dispersion and persistence alone fails to identify even the number of stationary wealth distributions. The proofs combine analytical arguments with exact or outward-rounded computer arithmetic. This is Paper 2 of the series "Uniqueness and Dynamics in the Aiyagari Model", which has three papers; the footnote on page 1 lists them with their repositories. The paper has not yet been peer reviewed.

## Results and their status

1. **Theorem 1.** One five-state Aiyagari economy (discount factor .96, relative risk aversion 2, no aggregate shocks) has exactly one stationary equilibrium, with capital K* and joint law mu*. From mu*, every date-1 capital in an open interval around K* occurs on an equilibrium path that returns to the stationary equilibrium. From the same mu*, two further paths have date-1 capital between .85447 and .85448 and between 1.15426 and 1.15427 times K*, and approach opposite phases of a two-cycle whose capital ratio is between 1.34682 and 1.34683. The conclusions hold for all nearby primitives, including open sets of strictly positive transition matrices. *Proved, computer-assisted: signs and bounds by exact rational or outward-rounded interval arithmetic, the rest by the proofs in the text.*
2. **Theorem 2.** A test for local uniqueness of equilibrium paths from a stationary law under general labor risk, stated in two moments of the steady state. It allows households to change their borrowing status. *Proved.*
3. **Theorem 3.** With log utility and strictly positive transition probabilities the stationary equilibrium is unique, with explicit bounds on its return; Light (2020) proves uniqueness for relative risk aversion at most one. *Proved.*
4. **Theorem 4.** In a two-state economy at annual parameters (discount factor .96, log utility, capital share .36, depreciation .08) the stationary equilibrium is unique, its net return is between 4.044 and 4.049 percent, and no other equilibrium path from it stays near it. *Proved, computer-assisted (integer and rational arithmetic on whole intervals of wealth).*
5. **Theorem 5.** A related test for local uniqueness when saving spells are deterministic and have bounded length. *Proved.* A companion argument in Section 12.2 excludes an alternating linear mode at nonnegative net returns. *Proved.*
6. **Theorem 6.** In the economy of Theorem 1, a one-time tax on date-zero earnings raises ex ante welfare on one of the two transitions and lowers it on the other, at every rate up to two percent. The effects are below .003 percent of consumption. *Proved, computer-assisted.*
7. **Theorem 7.** In the annual economy of Theorem 4 the stationary path is the only equilibrium path from the stationary distribution, with no restriction on the size or duration of a departure. This persists for nearby primitives. *Proved, computer-assisted.*
8. **Theorems 8 and 9.** Two sufficient conditions for global uniqueness of the path from a stationary law, obtained from present values; the second covers a narrow range of productivity with arbitrary transition probabilities. Versions for risk aversion above one follow them. *Proved.*
9. **Proposition 1.** A second economy has the same mean productivity, log standard deviation and log autocorrelation as the annual benchmark, and a continuum of stationary wealth distributions at one gross return. From each of those constructed, the only equilibrium path is the stationary one. *Proved, computer-assisted.*
10. **Lemma 1.** For relative risk aversion above one, and with bounded assets and marginal utilities, the Euler inequalities, with equality at positive saving, are sufficient for optimality against every feasible deviation. *Proved.*
11. **Lemma 2.** In the four-stage spell studied here, the sign condition used for the local result requires depreciation above .95476 and a capital share below .04524. *Proved; identities also checked symbolically.*
12. **Consumption, inequality and welfare on the two paths** (table of Section 7). Relative to staying at the steady state, the ex ante gain is between .112 and .113 percent on one path and between -.364 and -.363 percent on the other; neither is a Pareto improvement. *Certified enclosures.*
13. **Numerical search (Section 12.3).** In 230 economies with persistent earnings risk and a positive net return, a linear response calculation shows no candidate for a cycle. *Computed in floating point, not proved.*

## What is known and is used as such

The model is that of Aiyagari (1994). Walsh and Young (2024) compute self-fulfilling transitions between different steady states. Walsh (2026), Liu and Tian (2026) and Atashbar (2026, https://github.com/tatashbar/aiyagari-positive-return-multiplicity) concern the number of steady states. In the deterministic one-sector model with unequal discount factors and a no-borrowing constraint, a unique steady state (Becker, 1980) can occur together with a two-cycle (Becker and Foias, 1987), and Sorger (1994, Theorem 1), as described by Becker and Mitra (2012, Section 5.3), has the stationary equilibrium and a periodic equilibrium from the same initial distribution of capital. Calvet (2001) obtains a continuum of equilibria, including a two-cycle, together with a unique steady state in an exchange economy with endowment risk, and Angeletos and Calvet (2005) obtain indeterminacy and a limit cycle with idiosyncratic investment risk; Toda and Walsh (2024) survey such results. Auclert et al. (2025) give a related test for local determinacy, and Hagedorn (2026) gives a criterion for it in incomplete-markets models with government bonds. Ndiaye (2026) studies uniqueness of transitions in a continuous-time Huggett economy. The stationary argument of Section 11 is related to the uniqueness result of Light (2020). The five-state labor process comes from Paper 1 of the series, and the earnings process of Proposition 1 adapts a construction of Paper 3. The proofs use standard tools: Euler inequalities and concavity, Rouché's theorem, contractions on spaces of sequences and Brouwer's theorem. Section 16 of the paper gives the comparisons. The results here concern the Aiyagari model.

## Limits

The five-state example establishes possibility and is not a calibration. Depreciation is 99.9%, the capital share is about 0.315%, the gross return is 0.0234375, and earnings fall severely in one state. The neighborhood of primitives in Theorem 1 is open, but we give no bound on its size. It may be very small, because the cycle reacts strongly to small changes in the primitives. The annual benchmark is a stylized two-state process and not an estimated earnings model. Theorem 7 concerns deterministic price paths that start from its stationary distribution; the neighborhoods in Theorems 4 and 7 have no stated size either and may be very small. Lemma 2 concerns one sign condition in a four-stage spell and is not a necessary condition for multiplicity in general. The present-value tests of Section 15 are sufficient conditions, and they do not cover the annual benchmark. Proposition 1 compares two earnings processes and gives no example of several paths from one distribution. The welfare figures refer to the five-state example only, and the effects of the tax are below .003% of consumption.

## How to check

Python 3.9 or later, with assertions enabled (do not use `-O`). From the top folder:

    python3 code/verify.py

This runs all checks in about five minutes and stops at any failed check; it needs no package beyond the standard library. Compare with `outputs/verify.txt`. Each program can also be run alone; `code/README.md` gives the command, the run time and the statement each one supports. The optional programs need the packages in `requirements.txt`. To rebuild the paper, run `pdflatex a_unique_steady_state_does_not_determine_the_future.tex` three times in `paper/`; the figure is drawn with TikZ.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of three AI systems, Astra 6.3 (OpenAI), Claude Fable 5.2 and Claude Opus 5.6 (Anthropic), along with his own AI modeling tool, Economic Modeling Studio ("The Studio"), https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance. The author chose the problem, directed the work at each stage, decided which results to pursue and set the standards of verification. Under that direction the results, their proofs, the programs and the first version of the text were obtained with Astra 6.3. The programs, including those added in Version 1.1, were run again with the Claude systems, and the numbers in the text were compared with their outputs. The proofs and the text were checked separately with the Claude systems. These checks led to an exact statement of the primitives that may vary in Sections 8 and 14, a warning on the size of the neighborhoods, the hypothesis of Lemma 1, the restriction of the abstract's statement on Theorem 7 to perfect-foresight equilibria, and a fuller account of earlier work; no number needed a correction. The author is responsible for the content and for any errors. The results have not yet been peer reviewed.

See the section of that name in the paper.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *A Unique Steady State Does Not Determine the Future in the Aiyagari Model.* Version 1.1, 26 December 2026. Zenodo. https://doi.org/10.5281/zenodo.25672812 (all versions); https://github.com/tatashbar/aiyagari-unique-steady-state-dynamic-multiplicity.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
