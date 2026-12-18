# Periodic trajectories in convex Riemannian billiards: analytic rigidity and Gevrey examples

**Qian Peng** (corresponding author, `qianpeng@student.unimelb.edu.au`) and **Peiwei Wu**  
December 19, 2026 · **Version 1.1.0**

The preprint studies regular periodic states in the open unit coball bundle of the boundary, with canonical symplectic volume. Convexity refers to the second fundamental form with the outward normal. Nontrapping refers to geodesics before reflection.

## Results and scope

- **Theorem A (Section 2).** With both metric and boundary real analytic, the periodic set has measure zero under strict convexity, without a curvature sign restriction, or under weak convexity in nonpositive sectional curvature. Neither statement requires nontrapping. The direct proof includes totally geodesic walls. The flow statement is separate, in Corollary 2.3.
- **Theorem B (Sections 3–6).** For every fixed dimension `d ≥ 2`, prescribed Gevrey order `s > 1` and all sufficiently large `N`, a strictly convex nontrapping ball has a nonempty open set of least period `2N`. Its ambient metric is analytic with nonconstant sectional curvature uniformly within `O_d(N⁻²)` of `−1`. Its boundary is smooth and Gevrey, **not analytic**.
- **Theorem C (Section 7).** For `d ≥ 3`, the induced metric of the specified reflecting cap has no isometric embedding into a closed real-analytic Riemannian manifold of dimension `d − 1`. This concerns the particular cap, not every possible construction.

The metric varies with `N`, the tables shrink, and there is no claim of a uniform lower bound on the volume of the periodic set. The examples do not give a fully analytic negatively curved counterexample. The nonconvex fully analytic problem in dimensions at least three is not decided here.

Section 1 compares two preprints, neither needed for the proofs. For analytic Riemannian data, Novitskii and Safarov (`arXiv:math/0110134v1`, Theorem 4.5 and Corollary 4.6) already cover connected weakly convex tables with nonempty boundary and second fundamental form not identically zero. Peng and Wu's surface construction already uses two walls, Liouville separation and Abel inversion to synchronize one oscillator. Theorem B changes the profiles and closes the caps by a strictly convex Gevrey boundary. In higher dimensions the same transform synchronizes several oscillators and matches the hyperbolic metric through second order.

## Reading and reproducing

`main.pdf` is the typeset paper. `main.tex` contains the proofs, the finite-parameter appendix and the bibliography; there are no external figures or bibliography files. Build from this directory with:

```sh
tectonic main.tex
```

Tectonic may need network access to populate its TeX package cache on first use. The verifier is independent of TeX and reads no data or network resources. With Python 3.8 or later and compatible NumPy and SciPy installations, run:

```sh
python3 verify.py
```

The reference run used Tectonic 0.17.0, Python 3.8.10, NumPy 1.24.4 and SciPy 1.10.1. A successful run prints `PASS` and exits with status zero. A failed numerical or rational inequality raises an exception. Floating-point results can vary slightly across platforms.

## What the checks establish

The paper proves the theorems without computation. The script checks the construction in Theorem B with the exponential cutoff of Gevrey order two.

| Routine | Method | Scope |
| --- | --- | --- |
| `certify_box` | Exact rational inequalities from Appendix A | Whole-table curvature, convexity and escape bounds for `d = 2, 3, 4` and `N = 128, 256, 512`; a confined open root box for `d = 3` |
| `audit_cutoff` | Independently scaled quadrature of the cutoff | At `z = 1.01`, `χ ≈ 3.51 × 10⁻⁵²` is resolved but `1 − χ` rounds to 1. The sampled boundary height cannot resolve that loss. |
| `audit_geometry` | Metric derivatives, curvature matrices, escape Hessian and principal curvatures | Samples on the axis, slices, caps, seam, transition, equator and interior. All spectra must be complete and finite before reduction; empty samples and nonfinite extrema fail. |
| `audit_actions` | Regularized action and gradient quadratures at three parameter choices per table | Compares the implemented transverse clocks with the prescribed rates at the quadrature nodes. The winding solve reuses the gradient matrix; it is not an independent observation of turns. |
| `audit_returns` | Hamiltonian integration at unit speed (`2H = 1`) | 19 launches in dimension three at `N = 128`, each with 256 cap impacts. Only the first launch is repeated with smaller steps and separately with a 1% rate increase. |

The event locates the opposite cap at `u = ±S`, not the entire boundary. The radial maximum and unwrapped phases of `vᵢ − i pᵢ` are sampled at solver nodes. At every hit the script compares both integrated transverse positions with fresh signed-coordinate integrals. It measures distance to the launch in the redundant nine-variable state at every impact and in the independent lower-wall coordinates `(x₁, x₂, p₁, p₂)` at even impacts only.

At `d = 3`, `N = 128`, the rational upper bound on `sup |K+1|` is `0.03273594` rounded upwards. Across the 19 nominal runs the sampled turn counts differed from `(1, 2)` by at most `5.07 × 10⁻¹⁴`, and the largest position mismatch at a hit was below `4.73 × 10⁻¹⁷`. The maximum final distance was about `1.26 × 10⁻¹³` in all nine variables and `1.30 × 10⁻¹⁴` on the lower section. The minimum distance at earlier positive even hits on that section exceeded `1.70 × 10⁻⁴`. Sampling does not certify confinement, openness or least period; Section 6 proves them.

## Citation

**This preprint:** Qian Peng and Peiwei Wu (2026), *Periodic trajectories in convex Riemannian billiards: analytic rigidity and Gevrey examples*, version `1.1.0`. The preferred citation in `CITATION.cff` uses the Zenodo **concept DOI** `10.5281/zenodo.25393941` (all versions). DOI `10.5281/zenodo.25393942` identifies **only the previous release**, `1.0.0`, linked as `isNewVersionOf` in `.zenodo.json`.

**Deposit step:** Once the depositor confirms the version DOI for `1.1.0`, use it in `preferred-citation.doi` and update the accompanying note and this citation. Neither the concept DOI nor the previous release DOI identifies this revision alone.

**Related surface preprint [PW]:** Qian Peng and Peiwei Wu (2026), *Open sets of periodic billiard trajectories on negatively curved surfaces*, version `1.1.0`, DOI `10.5281/zenodo.25392937` (concept DOI `10.5281/zenodo.25391226`). These identifiers belong to the surface paper, not to this preprint.
