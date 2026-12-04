# Sampler benchmark: emcee vs Nautilus (2026-12-03)

Question: should `halogal.inference` use the Nautilus importance nested
sampler (Lange 2023, v1.0.6) instead of, or next to, emcee? dynesty was
dropped from the comparison (more than 42 min on problem A against 6 min for
Nautilus) and removed from the package.

**Bottom line.**

- Nautilus is better on all three problems.
- It converged on every problem. emcee converged on none within budgets that
  were as large or larger.
- On the 20-parameter production fit, emcee also gave the wrong answer.
- Nautilus also returns the evidence log Z.

Recommendation: add a `NautilusSampler` backend and make it the default for
production fits. Keep `EmceeSampler` as a cross-check.

## Setup

Problems A and B use the stellar mass function model, which lives on the
`feature/extensions` branch. Problem C and the real-data check need only this
branch.

All runs: 10 worker processes on a 12-core Mac, `OMP_NUM_THREADS=1`, seed 0,
and the same `GaussianLikelihood` objects, built from a frozen snapshot of
the smf-audit worktree.

| Problem | Data | Free params | Cost per call |
|---|---|---|---|
| **A** | Bouwens+21 z5 UVLF + COSMOS-Web SMF 4.5<z<5.5 (σ_obs = 0.2), fixed z | 7 | ~40 ms |
| **B** | production `examples/fit_uvlf_smf_evolution.py` (UVLF + SMF, evolution mode) | 20 | 40–80 ms |
| **C** | `examples/fit_shuntov25.py` Hα z=5.4: UVLF + w(θ<60″) | 8 | ~0.57 s (halomod) |

Sampler settings and caps:

- **Nautilus.** Settings: `n_live` = 2000 for A and B, 1000 for C;
  `n_eff` = 10k for A and B, 5k for C; `discard_exploration=True`.
  Caps: 2 h for A and B; 60k likelihood calls or 1.5 h for C.
- **emcee.** `EmceeSampler.run(convergence=True)`, which stops at
  50 τ with τ stable to 1 %. Walkers: 32 for A, 64 for B, 32 for C.
  Step caps: 40k for A, 8k for B, 1875 for C (60k calls, the same budget as
  Nautilus).

## Results

![cost](fig1_cost.png)

| Problem | Sampler | Wall time | Likelihood calls | Converged | Notes |
|---|---|---|---|---|---|
| A | Nautilus | **6.1 min** | **85k** | yes | log Z = 203.89; a second seed gives 203.90 in 5.6 min |
| A | emcee | 42.9 min | 1.28M | no (cap) | 45 τ (τ_max = 886 steps) |
| B | Nautilus | 110 min | 452k | yes | log Z = 1171.2; χ² = 143 for 139 points at the posterior median |
| B | emcee | 52 min | 512k | no (cap) | **7.5 τ**; χ² = 354 for 139 points at the posterior median |
| C | Nautilus | **56 min** | **39k** | yes | log Z = 89.1 |
| C | emcee | 66 min* | 60k | no (cap) | 12.9 τ (τ_max = 146 steps) |

\* Excludes a 5-minute pause.

![agreement](fig2_posterior_agreement.png)

**A (7D).**

- Both samplers give the same posterior: all medians agree to within 0.05 σ.
- The two Nautilus seeds also agree with each other (× markers).
- Nautilus used 15× fewer calls and 7× less wall time, and it reached its
  stopping criterion. emcee did not.

**B (20D, production).**

- The two samplers disagree by up to 21 σ, for example on `C_asat` and
  `d_Msat_dz`.
- The likelihood settles which one is right. At the Nautilus median the fit
  has χ² = 143 for 139 points; at the emcee median, χ² = 354.
- So at a budget equal to Nautilus's, the emcee walkers had not yet found the
  best-fit region.
- Reaching 50 τ would take about 54k steps × 64 walkers, roughly 3.4M calls or
  6 h at this cost per call. Even then, convergence of the ensemble in 20D
  with these degeneracies is not guaranteed.
- This is the case where the sampler choice changes the science result.

![corner](fig3_corner_clustering.png)

**C (clustering).**

- At equal budget both samplers give consistent posteriors: medians within
  0.3 σ, the largest difference in `asat`, which is prior-dominated.
- The corner plot shows matching contours. That includes the strongly
  degenerate eps0–σ_UV and a–logMc directions, and the hard prior edges in
  `b`, `logMcut` and `asat`.
- Nautilus reached its stopping criterion with 35 % fewer calls.
- Its time per call is higher, about 86 ms per call against 66 ms for emcee.
  The likely cause is that its neural-network training runs serially between
  batches of calls.
- At ~0.5 s per call this overhead is small, and it does not grow with
  likelihood cost.

## Caveats

- One seed per sampler for B and C. Two seeds for Nautilus on A.
- emcee's stopping rule (50 τ) is strict. Many published chains stop at 20–30
  τ, and at that level the A and C posteriors would be usable. The B
  posterior would not.
- The emcee "converged: no" verdicts come from the package's own criterion.
  Nautilus's "converged" is its own `n_eff` / `f_live` stopping rule.
- Nautilus was installed into a side directory, not into the halogal env. It
  needs `numpy`, `scipy`, `scikit-learn` and `threadpoolctl`; h5py is optional,
  for checkpoints. All of these work with the env's numpy<2 stack.
- No benchmark covered the joint clustering-evolution fit (3 bins, 8 params).
  It would cost about 3× problem C per sampler.

## Real-data check: Shuntov+25 z = 4.3 with `NautilusSampler`

`examples/fit_shuntov25.py --mode fixed_z --bin ha-z4.3` (now the default
sampler): Bouwens+21 UVLF + Hα-emitter w(θ < 60″), 8 free parameters,
`n_live=1000`, 10 processes. The run met Nautilus's own stopping rule
(`converged=True`). Cost: 42.8k likelihood calls, 80 min. Diagnostics:
N_eff = 10,044, η = 0.78, log Z = 72.86. At the posterior median the fit has
χ² = 20.9 for 18 points.

![corner](fit_z4.3_corner.png)

The yellow lines are the published Shuntov+25 evolution relations evaluated at
z = 4.3. Most parameters agree to about 1σ. The exception is `a`: this fit gives
0.40 (+0.09/−0.07) against 0.66 published. The fit uses Bouwens+21 instead of
the paper's emitter UVLF, which is not in the public data. `logMcut` and
`asat` are prior-dominated.

![best fit](fit_z4.3_bestfit.png)

The 68 % bands come from 60 posterior draws. Above 60″ the paper's w(θ) model
turns over, and ours does not. The paper's model includes an
integral-constraint correction; this one does not, which is why those
scales are excluded from the fit. The z = 7.3 and joint-evolution fits were
stopped to free the cores.

## Package tests after removing dynesty

- `tests/test_inference.py`: 51 passed (44 fast + 7 slow).
- `tests/test_stellar_mass.py` and `tests/test_smf_benchmarks.py`: 52 passed
  and 4 expected failures. The expected failures are the strict O2 checks at
  z = 4/5/6/8, recorded as physics tension in `docs/smf_audit.md`.

## How to reproduce

The scripts are in the session scratchpad, so copy them if needed:
`bench.py`, `bench_fns.py`, `setup_problem.py` (A), `setup_evo.py` (B),
`setup_clu.py` (C) and `make_figs.py`. Raw quantiles are in `results.json`
next to this file.
