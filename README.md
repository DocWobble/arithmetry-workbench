---
title: Arithmetry Workbench
sdk: static
app_file: index.html
---

# Arithmetry Workbench

Two browser-based scientific computing applications for constructing and observing factorized geometry and physical fields. Explore the working software first, then inspect the mathematical derivations, implementation and reproducible tests.

**[Launch the interactive workbench](https://huggingface.co/spaces/DocWobble/arithmetry-workbench)** — no installation, account, GPU or backend required for the browser demos.

## Geometry Without Geometry v1.0

Interactive FCC geometry with Fourier projections, cross-sections and microscopic inspection. The depth-30 tetrahedral example represents exactly 4^30 (1,152,921,504,606,846,976) implicit sphere centers using 30 factors, without enumerating those centers during projection. The recorded 256 × 256 detector projection took 138 ms (engine-only, single run). The test suite records 2,268 checks, including comparisons against explicitly expanded small geometries.

[Application and source](geometry_without_geometry/) · [Mathematics and API](geometry_without_geometry/README.md) · [Test results](geometry_without_geometry/test-results.json)

## Spacetime Foundry RC1

Construct, visualize and verify factorized Einstein–Maxwell models through four workspaces: Observatory, Construction, Equations and Verification. Includes native tensor-train nonlinear initial-constraint solving, adaptive symmetry-reduced spacetime construction, local 3+1 electrovacuum models and exact polynomial identity discovery.

Recorded native benchmark: 22,425 versus 59,319 dense coefficients (62.2% fewer), 2.84× faster sampled spectral observation and 4.33e-10 relative agreement with the dense reference for the tested case. Native compilation is slower than the dense reference in this benchmark. These are measured results for the documented configuration, not general performance guarantees.

[Application and source](spacetime_foundry/) · [Release notes and reproduction](spacetime_foundry/foundry_release/README.md) · [Verification log](spacetime_foundry/foundry_release/verify_run.log)

## Run locally

Open `index.html` in a desktop browser, or open either standalone application directly. For Geometry Without Geometry, run `node test.js` from its directory (Node 18+). For Foundry's native solver, install its pinned Python dependencies and run `python verify_release.py --recompute` from `spacetime_foundry/foundry_release/`; the release notes document environment and optional browser tests.

## Scope

GWG demonstrates a supported family of factorized FCC objects and finite-detector observations, not arbitrary unstructured geometry. Foundry RC1 is a research release candidate, not a general long-time numerical relativity solver or a demonstration of gravitational confinement. See the individual release notes for numerical and physical boundaries.

Source is publicly viewable; a redistribution license has not yet been selected.
