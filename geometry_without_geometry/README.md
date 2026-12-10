# Geometry Without Geometry — GWG v1.0

A dependency-free reference demonstrator of factorized FCC geometry. Open `geometry_without_geometry.html` in a modern browser with JavaScript enabled. No server, external libraries, GPU, login or network connection is required. On iOS, a file preview may not execute scripts; use a browser or serve the file from a local/static web server if necessary.

## Try this

1. Open X-ray mode and rotate the tetrahedral object by dragging. Increase depth to 30. The object has exactly 4^30 = 1,152,921,504,606,846,976 distinct implicit tangent spheres. The renderer enumerates zero sphere centers.
2. Click Microscope. It selects an occupied digit path and intersects the same object with a plane through it, at a magnification exceeding 100 million on the default tetrahedron. Use the offset slider or pan to move the plane or viewport. `Next anchor` changes the path; orientation controls work in all views.
3. Section mode gives a global cut. Amber marks are *conservative subpixel bounding rectangles*, not actual material density or guaranteed occupied intersections. Disable them for leaf-only traversal, which may hit the 160,000-node budget. The UI explicitly reports incomplete traversal. Cyan shapes are analytic sphere/ellipsoid cross-sections (floating-point evaluation).
4. Stretch and shear apply the affine map `(x,y,z) -> (x + shear*z, y, stretch*z)` to the entire object, including spheres. Switch among tetrahedral, solid FCC, octahedral and cuboctahedral shell presets. Depth is capped by a coordinate-precision guard.
5. Export JSON to reproduce the model and camera, Metrics JSON for timings and work counts, or PNG for the current detector image. Import accepts the same object format.

## Machine-readable representation

`object.schema.json` is JSON Schema 2020-12. `engine.validate` additionally verifies FCC parity, distinct digit residues in the primitive FCC basis modulo radix, and numerical coordinate range. The JSON does not contain an expanded mesh or point cloud. `example-object.json` is the 30-level reference object. Other `example-*.json` files are the presets. `view` is optional and has no effect on the underlying geometry.

Let D be the integer digit set, b the radix, n the depth, and R the sphere radius. The centers are all sums `Σ b^j d_j`, with `d_j ∈ D`, `j=0..n-1`. The FCC basis is `(0,1,1),(1,0,1),(1,1,0)`. Unique residues modulo b in this basis guarantee unique expansions by induction, so the center count is exactly `|D|^n` (BigInt). All centers are FCC sites, so R ≤ 1/√2 ensures disjoint interiors. For display, subtract the digit bounding-box midpoint at each level and normalize by twice a conservative bounding radius. Centering and normalization do not change the stored digits.

## Mathematics

The unexpanded occupancy expression is `∏_j Σ_d X^(b^j d)`. Its normalized continuous Fourier transform, for centered digits, is `S_R(k) ∏_j [Σ_d exp(-i b^j k·d)/|D|]`, where `S_R(k)=3(sin z - z cos z)/z^3`, `z=R|k|`, and `S_R(0)=1`. The Fourier slice theorem gives the projection by sampling the transform on the viewing plane. An affine map acts on Fourier coordinates by its transpose; normalization by total material volume removes its determinant prefactor. The 2D inverse FFT gives the finite periodic detector image with Gaussian smoothing. Brightness is rescaled per frame; it is not a calibrated absolute density image. The analytic Fourier values are exact mathematically, evaluated in floating point; the displayed projection is a finite-resolution reconstruction, not exact pointwise geometry.

Projection work is O(n |D| P + P log P) for P detector pixels; the object count is |D|^n. No expansion occurs in this path. Section work uses a recursive AABB in the rotated detector coordinates with exact analytic ellipsoid-plane intersections at leaves. It can be extremely sparse at microscopic scales but is not uniformly bounded in n for arbitrary cuts. It may enumerate relevant leaves and is not claimed to have the same complexity as projection. The tree is generated on demand, not stored.

## Programmatic API

Node >=18 (no npm packages):

```js
const G = require('./engine.js');
const m = G.model(G.spec('tetra', 30));
const c = G.camera(246, -41, 1, 0);
const frame = G.projection(m, c, 256, 1.2);
console.log(m.count.toString(), frame.total); // exact count, approximate normalized mass
const cut = G.section(m,c,{N:512,zoom:m.extent/8,focus:'anchor',collapse:false});
console.log(cut.visited, cut.ell.length, cut.truncated);
```

CLI (machine-readable detector values and section ellipses):

```sh
node cli.js example-object.json projection projection.json
node cli.js example-object.json micro microscope.json
node test.js
```

`projection.data` is a Float64Array (row-major, top-left origin). `section.ell` uses pixel coordinates, ellipse semi-axes, and clockwise angle in radians in the y-down image; `section.bounds` is a list of conservative rectangles. Browser API: `GWGDemo.getObject()`, `GWGDemo.getMetrics()`, `GWGDemo.setObject(spec)`, `GWGDemo.setMode('projection'|'section'|'micro')`, `GWGDemo.render()`, `GWGDemo.engine`. Render scheduling is asynchronous to the next animation frame in the UI; call `render()` for an immediate render. The engine is synchronous. `ui.html` is the source template; `geometry_without_geometry.html` has the engine embedded and is the actual standalone application.

## Reproducibility and interpretation

`test.js` verifies factorized Fourier values and analytic section centers/counts against independently expanded small geometries, tests exact counts and unique centers, validates inputs, verifies normalization and deep local inspection, and records machine-readable engine timings in `test-results.json`. `browser-results.json` records an actual headless Chromium run including JSON round trip. `browser-test.py` repeats the browser checks (requires Python Playwright and Chromium; not required to use the demo). PNG screenshots are actual outputs. Timings are engine-only, exclude canvas drawing, and are machine-specific; single-run figures are not comparative benchmarks. BigInt counts are exact, numerical phase/slice coordinates use Float64. Coordinate guard is conservative but deep microscopic calculations can lose precision through cancellation.

The demonstration establishes exponential geometry representation and a finite-detector computational advantage over explicit enumeration for the supported digit families. It does not establish novelty over all procedural/fractal, Fourier, or hierarchical rendering literature; arbitrary unstructured objects do not necessarily admit this representation. The section bounds and smoothing are explicitly labeled. No claim of rendering all individual spheres at detector resolution is made.
