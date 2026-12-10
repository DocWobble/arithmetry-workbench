# Arithmetry / Spacetime Foundry 3+1 (research build 0.4)

Open `Arithmetry_3plus1_Spacetime_Foundry.html` in a desktop browser; it is standalone and offline. The previous coupled Foundry is embedded. The new browser module is an **observer of compiled solutions**, not a browser-native nonlinear compiler. `compile.py` is the source compiler. The default data are an asymmetric sum of Gaussian vector-potential lobes. `--source example_source.json` permits user-defined Gaussian lobes with independent widths, centers and polynomial coefficients for each potential component. Use `--amp`, `--n`, `--order`, `--time` to change the construction. The observation interval and spatial domain are not extrapolation guarantees. Independent validation is needed for every new model.

## Mathematics
G=c=1, Gaussian EM conventions; signature (-+++), synchronous gauge (unit lapse, zero shift), temporal electromagnetic gauge A_t=0. Six independent spatial metric components gamma_ij, their extrinsic curvature K_ij, and three spatial vector-potential components A_i and densitized rates P^i=sqrt(gamma) gamma^ij A_j,t. No spatial symmetry reduction. The initial family is time symmetric: K=P=0 and gamma=psi^4 delta. The conformal Hamiltonian equation is Δpsi=-|curl A|²/(4 psi³) with psi=1 on the finite cube [-1,1]^3; momentum and electric Gauss constraints are initially zero, magnetic divergence follows from curl A. This is a finite-domain initial-data construction, NOT asymptotically flat or a model of a closed-lens drive.

Use the ADM equations gamma_t=-2K, K_t=Ric^(3)+tr(K)K-2K gamma^-1 K-8π S, and Maxwell P_t=∂j(sqrt(gamma) gamma^ja gamma^ib F_ab), A_t=gamma P/sqrt(gamma). Here S_ij=(gamma_ij(E²+B²)/2-E_iE_j-B_iB_j)/(4π), since the EM stress is traceless. Curvature is computed by metric derivative arithmetic, no assumed metric solution. See Baumgarte & Shapiro, https://arxiv.org/abs/gr-qc/9810065, for ADM context. The raw ADM synchronous formulation is not a robust strongly hyperbolic long-duration evolution system. It is used here only for a local formal time-Taylor calculation about analytic initial data, not as a claim of numerical stability or convergence for general initial data.

For tau=t/T expand each unknown as Σ a_m tau^m. Each RHS coefficient is computed from lower/equal already known coefficients by series convolution, derivative, tensor inversion recurrence, and determinant recurrence. Integrating the formal coefficient equations divides by m+1. There are no time-marching steps, but coefficient orders are determined sequentially, and the finite truncated series is numerical approximation. Spatial arithmetic uses temporary Chebyshev collocation tensors. The stored model retains even-time coefficients for gamma and A (time-reflection symmetry for these initial conditions), with spatial Chebyshev coefficients compressed per field/order by a tensor train (TT-SVD). Not a general nonlinear PDE discovery engine. The spatial decomposition retains x,y,z variation; no arbitrary lapse/shift, material coupling, electric initial data, nonzero initial K, global radiative boundary, rotating external source or horizon search is implemented.

`--freeze` is the test-field control: same initial A and curved spatial metric, K=0 fixed, solve Maxwell only. It is NOT an Einstein solution and its Einstein residual should not vanish. Differences in F components are coordinate-component comparisons in the common chart, not a gauge-independent amplification metric. `--coupling 0` is an additional flat metric control. The primary example's source and curvature scales are normalized, not hardware predictions.

## Reproduction
Python 3 with NumPy/SciPy, Node.js >=18; browser test needs Playwright + Chromium. From this directory:

```
export OPENBLAS_NUM_THREADS=1
python compile.py --n 13 --order 4 --time .1 --output r13-4.json
python compile.py --n 17 --order 6 --time .1 --output r17-6.json
python compile.py --n 21 --order 8 --time .1 --output r21-8.json
python compile.py --n 25 --order 8 --time .1 --output r25-8.json
python compile.py --n 25 --order 10 --time .1 --output r25-10.json
python compile.py --n 29 --order 8 --time .1 --output r29-8.json
node validate.js r13-4.json r17-6.json r21-8.json r25-8.json r25-10.json r29-8.json
cp validation.json refinement.json
python compile.py --n 25 --order 8 --time .1 --freeze --output frozen.json
python compile.py --n 21 --order 8 --time .1 --amp .5 --output strong.json
python compile.py --n 13 --order 4 --time .1 --amp 0 --output zero.json
python compress.py r25-8.json demo.json 2e-11
python compress.py frozen.json demo_frozen.json 2e-11
python compress.py strong.json demo_strong.json 2e-11
python compress.py zero.json demo_zero.json 2e-11
node validate.js demo.json demo_strong.json demo_zero.json demo_frozen.json
node compare.js
python build.py
python browser.py
```

The build expects the previous standalone `Arithmetry_Coupled_Spacetime_Foundry.html` in the parent directory. For custom data, generate `custom.json` with `compile.py`, optionally compress it, then import in the browser. Example polynomial coefficient order: 1,x,y,z,xy,xz,yz,x²,y²,z². The three rows give A_x,A_y,A_z. Width is Gaussian e-fold radius along each axis. No spatial lattice hypothesis is imposed.

## Validation and limits
The independent 4D tensor evaluator calculates all Einstein and Maxwell components directly from metric/potential jets (not the ADM residual used to compile). `validate.js` evaluates 96 seeded off-node events per model (16 at t=0; one at t=T; rest interior), central cube |x_i|≤.6. Reported maxima are on these points only, not certified global error bounds. Browser probe can exceed the sampled maximum (default selected event is ~8.2e-7 Einstein residual). Higher spatial/time orders eventually amplify derivative/interpolation error (see refinement.json). The 25^3/order 8 solution was selected on observed convergence; increasing order is not automatically beneficial. For the factorized baseline, max Einstein residual 2.05e-7, max Maxwell residual 8.07e-8 on sampled events. The zero-field negative control is flat to floating-point error. The comparison checks TT vs dense jets, all three plane axes, and dynamic vs frozen geometry. The projection is the exact real-arithmetic average of the retained polynomial gamma_xy along a selected axis over [-.6,.6]; color scale per view. The cube diagram is a coordinate diagram, not an isometric embedding. Local null characteristic coordinate speed is computed from gamma inverse; not a horizon diagnostic. No evidence of rotational gravitational confinement is asserted.
