# Periodic trajectories in convex Riemannian billiards: analytic rigidity and Gevrey examples

**Qian Peng** (corresponding author, `qianpeng@student.unimelb.edu.au`) and **Peiwei Wu**  
December 19, 2026

The preprint studies regular periodic states in the open unit coball bundle of the boundary, with canonical symplectic volume. Convexity refers to the second fundamental form with the outward normal. Nontrapping refers to geodesics before reflection.

## Results and scope

- **Theorem A (Section 2).** With both metric and boundary real analytic, the periodic set has measure zero under strict convexity, without a curvature sign restriction, or under weak convexity in nonpositive sectional curvature. Neither statement requires nontrapping. The paper relates the first case and part of the second to Novitskii and Safarov, then gives a direct proof that includes totally geodesic walls. The flow statement is separate, in Corollary 2.3.
- **Theorem B (Sections 3–6).** For every fixed dimension `d ≥ 2`, prescribed Gevrey order `s > 1` and all sufficiently large `N`, a strictly convex nontrapping ball has a nonempty open set of least period `2N`. Its ambient metric is analytic with nonconstant sectional curvature uniformly within `O_d(N⁻²)` of `−1`. Its boundary is smooth and Gevrey, **not analytic**.
- **Theorem C (Section 7).** For `d ≥ 3`, the induced metric of the specified reflecting cap has no isometric embedding into a closed real-analytic Riemannian manifold of dimension `d − 1`. This concerns the particular cap, not every possible construction.

The examples do not give a fully analytic negatively curved counterexample. The nonconvex fully analytic problem in dimensions at least three is not decided here.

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
| `audit_geometry` | Floating-point metric derivatives, curvature matrix and restricted boundary Hessian | Samples on the axis, slices, caps, seam, transition, equator and interior; comparison with the hyperbolic metric at matched spectral values |
| `audit_actions` | Regularized quadrature and a linear solve | Action, coefficient gradient and lifted winding checks at three parameter choices for each of the nine tables |
| `audit_returns` | Event-driven Hamiltonian integration | 19 launches in dimension three, `N = 128`, with all 256 impacts per launch, a refined run and a detuned control |

For example, at `d = 3`, `N = 128`, the rational upper bound on `sup |K+1|` is `0.03273594` rounded upwards. The reference integration gave a maximum final state discrepancy of approximately `1.26 × 10⁻¹³`; the smallest discrepancy at an earlier impact exceeded `1.70 × 10⁻⁴`. These numerical returns do not certify openness or the least period. Section 6 proves both using the full period lattice.

## Citation

`CITATION.cff` provides the preferred preprint citation and `.zenodo.json` supplies deposit metadata. The related surface paper is Qian Peng and Peiwei Wu, *Open sets of periodic billiard trajectories on negatively curved surfaces* (2026), Zenodo Concept DOI `10.5281/zenodo.25391226`. That identifier belongs to the surface paper, not to this preprint.
