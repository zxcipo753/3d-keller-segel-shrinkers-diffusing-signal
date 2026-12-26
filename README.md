# Three-dimensional Keller–Segel shrinkers with a diffusing signal

Peiwei Wu and Qian Peng  
December 27, 2026 · Version 1.1.0

This version adds a Lean 4 companion to the [paper](main.pdf). The statements and proofs are unchanged from the [original paper on Zenodo (v1.0.0)](https://doi.org/10.5281/zenodo.25666909).

The paper studies linear population diffusion in three dimensions. PE denotes an elliptic signal and PP a diffusing signal with relaxation time $\tau>0$. The main system has no signal degradation. The sources are the density $u$ and $w=-\Delta v$, where $v$ is the signal.

## Reading the paper

| Result | Scope | Proof |
| --- | --- | --- |
| A | On each $[0,\tau_*]$ with finite positive upper endpoint, all sufficiently high branches continue from PE. The central-density ratio tends to $\exp(4\pi/\sqrt7)$ per half-turn. At fixed positive $\tau$ the ratio of the two tail deviations tends to a number strictly between zero and one. | Sections 1–3 |
| B | For small positive $\tau$ the fundamental profile is locally unique and stable under nonradial perturbations after adjusting time and center. Its basin includes zero signal. | Sections 4–7 |
| C | In PE and for small positive $\tau$ with zero initial signal, a global solution and a Type I solution can have any prescribed positive common mass, any sufficiently large common strong $L^{3/2}$ norm and a common concentration in an open interval. The supremum includes all balls. | Sections 8–9, using Sections 1–4 and 6–7 |
| D | Every profile from A is attainable from smooth compact nonnegative data, including nonradial data, on a finite-codimensional strong stable manifold. In PP the signal is chosen. | Sections 8 and 10 |
| E | For a bounded, nonnegative, nonzero exact shrinker density with bounded field, the spherical mean has an inverse-square tail and the angular measures converge weakly with an error of order $1/r$ against Lipschitz tests. | Section 11 |

Proposition 3.1 enumerates matches in a specified neighborhood. Taking every second match gives the full-turn ratio $\exp(8\pi/\sqrt7)$. Theorem B gives estimate (3) from time zero for the stated Sobolev neighborhoods. For critical traces the condition is $\mathcal K(u_0-P)+\tau^{1/4}\mathcal K(w_0)<\epsilon$ in PP. Estimate (3) starts at a fixed positive time, and uniqueness is in the local mild class of Section 7.1.

Corollary 10.1 treats linear signal degradation and sufficiently small prescribed blow-up times. Corollary 10.2 returns to the undamped system and matches signal, density mass and strong norm at any positive relaxation time. Equality of the concentrations is asserted in Theorem C only.

The spectral input for Theorem B is [Li and Zhou, Proposition 2.16 and (2.69)](https://arxiv.org/abs/2501.07073). Section 12 is conditional on the profile and spectral results of [Li, Sun and Zhang](https://arxiv.org/abs/2609.06479). It identifies the two indexings up to a fixed shift. The interval for the spectral count may depend on the index. Theorems A–E are independent of that count.

## What Lean proves

**The formalization is partial.** Each of Theorems A–E and the conditional spectral count in Section 12 requires arguments outside Lean.

For Theorem E, Lean starts with a positive bounded continuous mean, bounded continuous weighted drift and the scalar divergence laws with regular flux at the origin. It proves that $r^2u(r)$ tends to a strictly positive limit. For $\tau>0$, it also derives the Gaussian formula for $b$ from the averaged signal equation with a regular center and quadratically bounded flux. The paper derives the scalar equations from the PDE and proves weak convergence of the angular measures.

For Theorem A, Lean derives the radial Euler system from the scalar equations and proves the formal pairing identity at every order. The distinction between two further results matters for the matching argument.

* `exterior_slope` proves $0<-P<Q$ for the full weighted pairings of two prescribed exterior columns with the adjoint solution. Identifying $-P/Q$ with the slope of the matched branches requires an additional analytic argument.
* `slope_limit` converts a normalized residual limit into a ratio limit. Under its nonvanishing hypotheses the two limits are equivalent. The paper supplies the estimates for the actual branches.

For the remaining results, Lean covers selected scaling, operator and flow identities. Profile construction, nonlinear matching, stability and realization by compact data rely on the analytic proofs.

## Checking the archive

From a fresh copy of this directory, verify the package before rebuilding the PDF.

```sh
shasum -a 256 -c SHA256SUMS.txt
tar -xJf keller-segel-3d-diffusing-lean4-l102.tar.xz
(cd LEAN_BUNDLE && shasum -a 256 -c SHA256SUMS)
```

Start with `LEAN_BUNDLE/SCOPE.md` for the hypotheses and their connection to the paper. The library contains 109 theorems across 19 modules including the import entry point. The archived `verification.json` and `logs/nanoda.log` record the remote check of 50,077 declarations including dependencies. The files under `companion/` are the original manuscript and Python inputs used for that check. The revised manuscript is at the top level.

## Building the paper and checking finite identities

`main.tex` contains the bibliography. `main.pdf` is the typeset paper. Build and check the files from this directory with Tectonic and Python 3.8 or later.

```sh
tectonic -X compile main.tex
OMP_NUM_THREADS=1 python3 -I -B -W error verify.py
```

The verifier uses the standard library, runs in one process and needs no network connection. It reports 173 exact checks on success. A failed identity raises an exception with the name of the check.

| Routine | Finite checks |
| --- | --- |
| `radial` | Radial flux algebra, coefficient matrices, indicial polynomial, adjoint equations, explicit PE density and leading tail balances |
| `paired_series` | Polynomial recurrences and cancellations in the column–row pairing through order 18 with symbolic $\tau$ |
| `matching_and_trace` | Adjoint primitives, half-turn exponent, rescaled columns, angular flux algebra, shell scaling, fast heat exponent and signal degradation |
| `dynamics` | Source transformation, heat multiplier identities, symmetry and scaling exponents, convolution powers and cutoff algebra |
| `spherical_mean` | Integrated flux and rational moment bounds |
| `trace_and_signal` | Integrability powers for two singular traces, heat norm scaling, Gaussian flux and tail coefficients |

The Python checks are independent of the Lean proofs. No numerical root or finite truncation is a premise of the paper.

## Citation and license

See [CITATION.cff](CITATION.cff) for the citation and [LICENSE](LICENSE) for the Creative Commons Attribution 4.0 International terms.
