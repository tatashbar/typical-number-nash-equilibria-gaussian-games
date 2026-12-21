# The Typical Number of Nash Equilibria in Gaussian Bimatrix Games

**Work in progress.** This text is still being revised. The latest version is always in this repository: check here for updates.

Tohid Atashbar. Version 1.5, 18 December 2026. Not yet peer reviewed.
DOI: https://doi.org/10.5281/zenodo.25341317 (all versions). Version 1.5: https://doi.org/10.5281/zenodo.25400956 . Version 1.4: https://doi.org/10.5281/zenodo.25370589 . Version 1.3: https://doi.org/10.5281/zenodo.25365414 . Version 1.2: https://doi.org/10.5281/zenodo.25363378 . Version 1.1: https://doi.org/10.5281/zenodo.25344063 . Version 1.0: https://doi.org/10.5281/zenodo.25341318

Changes in version 1.5: the abstract, the introduction and the reference list name a fifth related text by the author, "The Dimension Limit for the Number of Nash Equilibria in Gaussian Bimatrix Games", and cite the current versions of the other four related texts. There is no change in the mathematics, the programs or the results.

Changes in version 1.4: the abstract, the introduction and the reference list name a fourth related text by the author, "The Typical Number of Nash Equilibria in Gaussian Bimatrix Games at Correlation -9/20", and cite version 1.1 of "Finite-Variance Universality for the Typical Number of Nash Equilibria" and version 1.3 of "Payoff Correlation and the Typical Number of Nash Equilibria". There is no change in the mathematics, the programs or the results.

Changes in version 1.3: the abstract, the introduction and the reference list name a third related text by the author, "Concentration of the Number of Nash Equilibria in Gaussian Bimatrix Games Across the Full Correlation Range", and cite version 1.1 of "Payoff Correlation and the Typical Number of Nash Equilibria". There is no change in the mathematics, the programs or the results.

Changes in version 1.2: the abstract and one sentence of the introduction name two related texts by the author, and the section on how the work was carried out names the author's modeling tool, Economic Modeling Studio. There is no change in the mathematics, the programs or the results.

Changes from version 1.0: the paper now has the same layout as the author's other papers; the abstract says "We give a computer-assisted proof" instead of "We propose a computer-assisted proof", and the six sentences in the text that called the proof "proposed" are reworded to match. There is no change in the mathematics, the programs or the results.

**A typical n x n game with independent Gaussian payoffs has e^{(0.277249... + o(1)) n} Nash equilibria, fewer than the mean number e^{0.281644... n}.**

## What this is

A paper (`paper/gaussian_nash_equilibria.pdf`, with its LaTeX source `paper/gaussian_nash_equilibria.tex`), the programs behind its computer-assisted steps, and their saved outputs.

- `paper/`: the paper and its source (one file; the reference list and the figure are inside).
- `code/`: the programs (C++17 with GNU MPFR, and Python 3 with the standard library only).
- `results/`: the saved output of each program from the recorded run, and the plot points `curve.tex`.
- `run_all.sh`: compiles and runs every program and writes the new outputs to `results_rerun/`, for comparison with `results/`.

## The question

Let N_n be the number of Nash equilibria, mixed ones included, of a two-player game with n actions per player whose 2n^2 payoffs are independent standard normal. McLennan and Berg (2005) showed that the mean number grows like e^{beta n} with beta = 0.2816443825... . They also reported earlier statistical-mechanics predictions that a typical game has fewer equilibria, about e^{0.2773 n}, and that a typical equilibrium uses about 30.35% of the actions, and asked for a rigorous analysis. How many equilibria does a typical game have?

## Results and their status

The paper gives a computer-assisted proof of the following statements. Statement numbers are those of version 1.5 (the same as in versions 1.0 to 1.4).

1. **Theorem 1 (typical count).** (1/n) log N_n converges to a constant s_* with 0.27724911574 < s_* < 0.27724911592, in probability, in every L^p (p >= 1), and almost surely under any coupling of the games across sizes. The constant is given by the solution of three Gaussian integral equations, the independent-payoff case of Berg's replica-symmetric equations. *Status: computer-assisted* (it rests on Lemma 4, Theorem 5, Lemmas 10 and 11 and the exterior comparisons below; the deduction is in the text).
2. **Theorem 2 (equilibrium selection).** If a game is drawn and then one of its equilibria uniformly, then with high probability all but an exponentially small fraction of the equilibria have support fraction near p_* = 0.30350612..., n times the squared norm of each strategy near q_1 = 5.20492091... and sqrt(n) times each payoff near nu_m = 1.89503035... . The mean count instead is dominated by the support fraction 0.315916... . *Status: computer-assisted.*
3. **Theorem 12 (empirical distribution).** The empirical law of the weights and scores of a uniformly chosen equilibrium converges to an explicit two-ray law. *Status: computer-assisted.*
4. **Theorem 6 (one-way transfer)**, with Lemma 7 (determinant estimate): events of high probability in an auxiliary Gaussian law with two prescribed projections of each payoff matrix also have high probability for the ordinary game. *Status: proved in the text.*
5. **Theorem 8 (lower bound under the scalar conditions)** and **Lemma 3 (analytic approximation under Gaussian rotation).** *Status: proved in the text.*
6. **Theorem 9 (a four-variable sufficient condition for the upper bound).** *Status: proved in the text.*
7. **Theorem 13 (moments of the logarithm):** E|log N_n - E log N_n|^{2p} <= C_p n^p for every integer p >= 1, so Var(log N_n) = O(n). **Theorem 15 (smoothing)** and **Corollary 16 (upgrading subexponential probabilities).** *Status: proved in the text; they use the lower bound of Theorem 1 and, through it, the same computations.*
8. **Proposition 17 (relative entropy of the pooled law).** *Status: proved given the conditional-mean result of Atashbar (2026a), which is taken as a hypothesis.*

The computer-assisted steps are Lemma 4 (existence and enclosure of the scalar solution, its stability factor and the enclosure of s_*), Theorem 5 (the pair inequalities), Lemma 10 (curvature on a cube around the stationary point), Lemma 11 (cover of the remaining domain), the support, score and direction comparisons of Sections 3 and 7, and the Gauss-Legendre nodes and weights used by the C++ programs. The error bounds the programs use are proved in the text, not by the programs.

## Programs

Run every command from the top folder of the repository. Times: the Python programs were timed on one core of a Windows desktop computer. For the C++ programs no separate times were recorded on the reference run: all programs and the typesetting together took 2 min 9 s on six threads of an x86-64 Linux computer. On the Windows rerun described below (stand-in for MPFR, machine shared with other work) verify.cpp took 51 s on 14 threads and local.cpp about 14 min.

| Program | Command | Time | What it checks | Statement it supports |
|---|---|---|---|---|
| `code/gauss_check.py` | `python3 -I -B code/gauss_check.py` | 7 s | the Gauss-Legendre roots and weights in `code/gl.hpp` (orders 8 to 64) by exact integer sign brackets and rational weight bounds | quadrature in Lemmas 4, 10, 11 and Theorem 5 |
| `code/exterior.py` | `python3 -I -B code/exterior.py` | 3 s | support, threshold, mean-strategy and direction bounds in rational arithmetic; exponents below 0.27701, 0.27692 and 0.27627 | Sections 3.2 and 7.2 (exterior count below e^{0.2771 n}) |
| `code/rs_root.cpp` | `g++ -O3 -std=c++17 -fno-fast-math -ffp-contract=off -fopenmp -DVERIFY code/rs_root.cpp -lmpfr -o rs_root && ./rs_root` | see above | a zero of the scalar equations by a contraction on a cube of radius 5e-13; stability factor in [0.5757946787, 0.5757946793]; s_* in [0.27724911574, 0.27724911592] | Lemma 4, Theorem 1 |
| `code/scalar.cpp` | `g++ -O3 -std=c++17 -fno-fast-math -ffp-contract=off -fopenmp -DVERIFY code/scalar.cpp -lmpfr -o scalar && ./scalar` | see above | the pair inequalities for all correlations 0 <= r < 1, by interpolation and endpoint estimates; largest ratios -0.0322 and -0.0099 against the threshold -0.005 | Theorem 5 |
| `code/local.cpp` | `g++ -O3 -std=c++17 -fno-fast-math -ffp-contract=off -fopenmp -DVERIFY code/local.cpp -lmpfr -o local && ./local` | see above | negative definiteness of the Hessian on the cube of radius 0.005; largest pivot below -0.035 | Lemma 10 |
| `code/verify.cpp` | `g++ -O3 -std=c++17 -fno-fast-math -ffp-contract=off -fopenmp -DVERIFY code/verify.cpp -lmpfr -o verify && ./verify` | see above | cover of the box off the local cube: 13,483 vertices, 4,301 boxes accepted, 984 exterior, 62 local, 0 unresolved, largest upper bound 0.138624510279716 below 0.13862455786 | Lemma 11, Theorems 1, 2, 12 |
| `code/figure.py` | `mkdir -p build && python3 -I -B code/figure.py` | 3 s | the points of Figure 1, written to `build/curve.tex` (compare with `results/curve.tex`) | Figure 1 (illustration only) |

`verify.cpp` includes `upperquad.hpp` (certified Gaussian integrals, Section 7.6) and `field.hpp` (sample fields); `rs_root.cpp`, `scalar.cpp`, `local.cpp` and `upperquad.hpp` include `gl.hpp`. A build of `verify.cpp` without `-DVERIFY` is exploratory only.

To rerun everything: `bash run_all.sh`. It writes the outputs and the run time of each program to `results_rerun/` and compares each output with the saved one in `results/`. Set `OMP_NUM_THREADS` to change the default of six threads, `CXX` and `PYTHON` if `g++` and `python3` are not the right commands, and `MPFR_LIBS` if MPFR is not found by `-lmpfr` (for example `MPFR_LIBS=-l:libmpfr.so.6` on a Linux system that has the library but not the header).

## Environment

- Recorded run: Debian 13 on x86-64, glibc 2.41, g++ 14.2.0, GNU MPFR 4.2.2, Python 3.12, OpenMP with six threads. The three Python programs were also run on Windows 11 with Python 3.11 and gave the same outputs.
- The programs require IEEE-754 binary64 arithmetic with rounding to nearest, correctly rounded square roots, gradual underflow and no reassociation of floating-point operations (hence `-fno-fast-math -ffp-contract=off`; do not add `-ffast-math` or `-Ofast`). The quadrature table setup requires `long double` with at least 64 significand bits (true for g++ on x86-64). Do not disable assertions.
- Use the official MPFR and GMP development headers and libraries. If `mpfr.h` is not found, the C++ programs fall back to their own declarations of the MPFR functions, which are written for the 64-bit Linux MPFR 4 interface (eight-byte `long` and pointers); do not rely on this fallback on other systems.
- The certificate is the recorded Linux run with GNU MPFR; its outputs are the files in `results/`.
- Windows: the simplest route is WSL (for example Debian or Ubuntu: `sudo apt install g++ libmpfr-dev python3`, then `bash run_all.sh` inside WSL). The Python programs also run directly, with any Python 3.8 or later, for example `py -3 -I -B code\exterior.py` in a Windows command prompt; Python writes CRLF line ends there, so compare with `results/` ignoring line ends (`run_all.sh` does this). Points to know for a native Windows build of the C++ programs: (1) `long` has four bytes, so the fallback MPFR declarations stop at a `static_assert` and an `mpfr.h` must be on the include path (official MPFR, for example through MSYS2 `mingw-w64-ucrt-x86_64-mpfr` or vcpkg); (2) with Microsoft Visual C++, `verify.cpp` needs `/openmp:llvm` (plain `/openmp` refuses `#pragma omp atomic update`), suggested flags `/O2 /std:c++17 /fp:strict /openmp:llvm /EHsc /DVERIFY`; (3) Microsoft Visual C++ has no `long double` with 64 significand bits, so the assertion in `upperquad.hpp` fails, and the error account of Section 7.6 assumes 64 bits; (4) with binary64 `erfc` and `exp` the function J(x) underflows to NaN below about x = -37, while the tables run to -512 (MPFR has no such underflow).
- A rerun on Windows 11 with Microsoft Visual C++ 2022 and a stand-in for MPFR reproduced every PASS line and printed number of `results/`; the C runtime carries no accuracy guarantee, so this shows reproducibility, not a certificate.
- To build the paper: run `pdflatex gaussian_nash_equilibria.tex` three times in `paper/`. It needs only standard packages (amsmath, amssymb, amsthm, booktabs, array, xcolor, TikZ, geometry, hyperref, lmodern); no bibliography program is needed.

## Limits

- Two players, n actions each, independent standard Gaussian payoffs. Non-Gaussian and correlated payoffs are not covered.
- The computer-assisted steps are interval computations with directed rounding (MPFR), rational arithmetic and error bounds proved in the text; they are not formal proofs. The programs establish the stated inequalities under their arithmetic and analytic assumptions; they do not check the probabilistic arguments, the symbolic reductions or the error proofs. The proof is not machine-checked in full.
- The margin of the global cover is small: the largest bound is below 0.138624511, against 0.13862455787 (half the lower end of the interval for s_*).
- The two most delicate analytic points are the uniform determinant estimate along the deformation (Section 5), including its last point, and the uniformity of the conditional pair estimates (Section 6) as the two copies of the Gaussian noise become identical.
- Global uniqueness of the solution of the scalar equations is not proved (the proof does not need it).
- The order of the variance of log N_n, a limit law of the centered logarithm, and the joint law of two equilibria of the same game are open.
- Proposition 17 takes the conditional-mean result of the earlier paper as a hypothesis.
- The results have not yet been peer reviewed.

## How to cite

Atashbar, T. (2026). *The Typical Number of Nash Equilibria in Gaussian Bimatrix Games.* Version 1.5, 18 December 2026. https://doi.org/10.5281/zenodo.25341317 (all versions); https://github.com/tatashbar/typical-number-nash-equilibria-gaussian-games. See `CITATION.cff`.

Earlier papers by the author on the same model: "The Typical Random Game Has Fewer Nash Equilibria Than the Average" (https://doi.org/10.5281/zenodo.25111642, all versions) and "The Second-Moment Exponent of the Number of Nash Equilibria in Random Bimatrix Games Is Attained at a Symmetric Point" (https://doi.org/10.5281/zenodo.25253441, all versions). The present proof uses no certificate from them.

Related texts by the author: "Finite-Variance Universality for the Typical Number of Nash Equilibria" (https://github.com/tatashbar/finite-variance-universality-nash-equilibria , https://doi.org/10.5281/zenodo.25362771, all versions), "Payoff Correlation and the Typical Number of Nash Equilibria" (https://github.com/tatashbar/payoff-correlation-typical-number-nash-equilibria , https://doi.org/10.5281/zenodo.25363143, all versions), "Concentration of the Number of Nash Equilibria in Gaussian Bimatrix Games Across the Full Correlation Range" (https://github.com/tatashbar/concentration-number-nash-equilibria-gaussian-games , https://doi.org/10.5281/zenodo.25365353, all versions), "The Typical Number of Nash Equilibria in Gaussian Bimatrix Games at Correlation -9/20" (https://github.com/tatashbar/typical-number-nash-equilibria-correlation-minus-9-20 , https://doi.org/10.5281/zenodo.25370097, all versions) and "The Dimension Limit for the Number of Nash Equilibria in Gaussian Bimatrix Games" (https://github.com/tatashbar/dimension-limit-nash-equilibria-gaussian-games , https://doi.org/10.5281/zenodo.25400153, all versions).

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Astra 6.3 (OpenAI) and Claude Fable 5.2 (Anthropic), along with his own AI modeling tool, Economic Modeling Studio ("The Studio"), https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance. See the section of that name in the paper. The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line verification was delegated to a second AI system, Claude Fable 5.2, which checked the arguments separately and corrected them where needed. The author is responsible for the content and for any errors.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
