# Arithmetry / Spacetime Foundry — RC1

A research release candidate for continuous, factorized physical-field construction. This release is an integration of the preceding Arithmetry research prototypes, not a claim of unrestricted numerical relativity or a demonstration of vacuum confinement.

## Quick start

Open `Arithmetry_Spacetime_Foundry_RC1.html` in a desktop browser (Chromium tested). It requires no network, backend, or installation. Four workspaces share one observer and model register: Observatory, Construction, Equations, Verification. The browser can compile adaptive Electrogowdy solutions and discover exact polynomial differential identities. The native TT constraint solver and local 3+1 compiler run in Python; import their generated JSON into the observatory. Imported native and 3+1 data are explicitly unverified until checked. Imported adaptive models are rechecked on sampled events. All calculations use G=c=1 and Gaussian electromagnetic conventions.

## What is new

1. **Native low-rank nonlinear solution**, not post-solve compression. For time-symmetric electrovacuum initial data, gamma_ij=psi^4 delta_ij, K=E=0 and B^i=psi^-6 curl(A)^i. The Hamiltonian constraint is Laplacian(psi)=-|curl(A)|²/(4 psi³). Solve for u=psi-1 on a finite Dirichlet cube [-2,2]^3. The input A is a sum of separable Gaussian vector lobes. Its analytic curl and quadratic source are computed in tensor-train arithmetic. Apply the inverse sine spectral Laplacian as a separated exponential-sum kernel: 1/(lambda_i+lambda_j+lambda_k)=integral_0^infty exp[-s(lambda_i+lambda_j+lambda_k)] ds. A finite log-transformed quadrature gives a CP representation which is rounded into TT. The nonlinear factor (1+u)^-3 is calculated from a binomial series with a conservative entrywise bound. Iteration uses core addition, Hadamard products, one-dimensional basis transformations and QR/SVD rank reduction. There is no expanded unknown field array in the native iteration; the separate comparison solver does expand the field. Some intermediate ranks and buffers can exceed the final dense coefficient count. The solver deliberately rejects an unsupported binomial regime or nonconvergence. This is a finite-domain initial constraint problem, not an asymptotically flat solution or an evolution.
2. **Adaptive four-dimensional construction.** Polarized Electrogowdy p,q,lambda are solved with global Chebyshev-time/cosine-space collocation on each accepted interval. The full nonlinear solve is checked at off-node events and against the general 4D tensor evaluator. Rejected intervals are bisected; endpoint values and first derivatives provide initial data for the next interval. Continuity is checked across seams. Fixed spatial bandwidth; no automatic spatial adaptation in this module. Independent DOP853 Fourier time integration provides a comparison. Two spatial Killing symmetries; not general 3+1.
3. **Local 3+1 electrovacuum** from research build 0.4: arbitrary spatial dependence, time-symmetric initial data, synchronous gauge, finite domain, local even-time Taylor coefficients, compressed after dense spectral compilation. The old compiler, data and independent tensor residual tests are retained. See `arithmetry_3plus1/README.md` for its derivation and options. It is not a strongly hyperbolic long-time evolution algorithm.
4. **One observation interface.** Direct sections, axis-aligned exact coordinate projections, rotatable 3D point observations (temporary display samples only), residual heatmaps, local physical tensor queries, lockable quantitative scale, JSON import/export and image export. Projections are coordinate integrals, not optical ray tracing or embeddings. The native model displays spatial Ricci scalar and initial geometry only; the two dynamical models display spacetime curvature. Coordinate null speeds use the specified chart, not a measured change of local c. The coupled full-interval residual map uses the reduced field equations; the local probe independently checks full tensors.
5. **Exact polynomial equation discovery.** Enter residual equations, variable names and an observation operator. The candidate nullspace is determined through rational jet arithmetic and substitution. It is a bounded candidate search; a negative result does not prove absence of an invariant. The original tensor-symbolic engine remains included, but the RC1 UI exposes the general equation mode.

## Recorded results (see JSON for data)

- Native n=39, amplitude 0.22: 22,425 TT coefficients vs 59,319 dense coefficients (62.2% fewer). Independent dense DST solve agrees to relative L2 error 4.33e-10 in u=psi-1; 1,200 off-node observations give normalized max Hamiltonian defect 5.01e-7. Native n=15 and n=23 fail the default sampled target; n=39 passes. A separate amplitude 0.4 solve has off-node maximum 1.44e-6 and relative dense error 2.34e-10.
- Native compile 5.61 s vs dense reference 0.011 s on the measured host; native time includes source and operator setup while dense timing starts from the already calculated source. **Native compilation is not faster in this case.** The 4,096-point benchmark compares equivalent spectral functions (median of five trials, same precomputed basis arguments, one BLAS thread): 0.344 s TT vs 0.978 s dense contraction, 2.84x speedup, max absolute discrepancy 5.03e-17. Not a comparison against every possible dense evaluation method. The result is an observation/storage advantage, not a general solver speedup or a measured peak-memory advantage.
- Adaptive: full interval [1,3.4] rejected at 9.22e-7; three accepted intervals at tolerance 2e-7. Maximum sampled accepted error 1.10e-7; seam max 3.43e-11. Independent Fourier reference at 6,528 events, max absolute discrepancy among p,q,lambda,p_t,q_t 6.66e-11. 97 accepted DOP853 time steps vs zero time-marching steps inside the slab solve (sequential slabs still exist).
- Local 3+1 baseline: independently sampled maximum Einstein defect 2.05e-7 and Maxwell defect 8.07e-8 over 96 events. Other locations may have larger errors; no global error certificate. Zero field control Einstein residual 7.65e-14.

## Reproduce

Python 3.13, NumPy 2.3.5, SciPy 1.17.0, Node.js 22.16.0, optional Playwright 1.57.0 with Chromium. The Python dependencies are pinned to the environment used here. Run from the extracted source directory:

```sh
python -m pip install -r requirements.txt
python verify_release.py
python verify_release.py --recompute
# Optional browser test: install playwright and chromium; adjust executable_path if needed.
python -m pip install -r requirements-browser.txt
python verify_release.py --browser
```

Full native refinement, higher-amplitude test, query benchmark and rebuild:

```sh
export OPENBLAS_NUM_THREADS=1
python native/solve.py --n 15 23 39 63 --out native/native.json
python native/solve.py --n 39 --amp .4 --out native/strong.json
python native/benchmark.py
node adaptive_test.js
python reference.py
python build_release.py
```

`build_release.py` writes the standalone application to the parent directory. To compile a custom native source, export the lobe JSON from the Construction workspace and run `python native/solve.py --source source.json --out custom.json`. To skip the independently expanded dense benchmark and keep only the native solver and sampled off-node validation, add `--native-only`. Resolution candidates and error target can be changed with `--n` and `--target`. A failed sampled target is returned as `accepted:false`, not represented as a successful solve. To compile a custom 3+1 model, use `arithmetry_3plus1/compile.py` as documented in its README; import the resulting JSON. Local solver is limited to time-symmetric data. To recompute original local 3+1 dense construction use that module's README instructions.

### File register

- `native/tt.py`, `native/solve.py`, `native/benchmark.py`: native construction, independent dense reference and measurement.
- `native/native.json`, `native/strong.json`: reproducible fitted models and numerical records.
- `adaptive.js`, `adaptive_test.js`, `reference.py`, `adaptive.json`: adaptive construction and reference tests.
- `arithmetry_3plus1/`: prior local solver, tensor engine, retained solutions, source examples and validation. The embedded legacy browser programs are omitted from the RC1 build; the previous application remains a separate research artifact.
- `symbolic.js`, `native_observer.js`, `app.js`, `ui.html`: shared browser execution and user interface.
- `verify_release.py`, `browser_test.py`, `browser_test.json`, `verify_run.log`: tests and recorded runs.

## Release boundaries

This is RC1, not version 1.0. Sampled residuals are not certified bounds. Native factorized solving is implemented for the nonlinear initial constraint, not general dynamical Einstein–Maxwell. Adaptive time slabs are implemented for a symmetry-reduced system. The local unrestricted-spatial 3+1 solution still uses synchronous ADM and temporary dense collocation. No general gauge drivers, arbitrary driven matter, isolated asymptotic boundary, electromagnetic collapse benchmark, trapped-surface search, or vacuum-supercavitation result. These are explicit remaining research gates. The present code should not be used for safety-critical engineering. No evidence of gravitational confinement or propulsion is claimed.

The reference archive is supplied to the requester for review. A public redistribution license has not been selected; choose a license and confirm authorship/attribution before public repository publication. References for the equations: Nungesser & Rendall, arXiv:0901.4000 (Electrogowdy); Baumgarte & Shapiro, arXiv:gr-qc/9810065 (ADM context). The five Arithmetry manuscripts constitute the research background; the numerical contributions here are deliberately narrower than their general architecture.
