# Periodic trajectories in convex Riemannian billiards: analytic rigidity and Gevrey examples

Qian Peng (corresponding author, [qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au)) and Peiwei Wu  
December 19, 2026; expanded December 26, 2026

[Paper](main.pdf) · [LaTeX source](main.tex) · [Companion script](verify.py) · [License](LICENSE)

[Zenodo archive of the original text](https://doi.org/10.5281/zenodo.25395041). The expanded results below are in the accompanying manuscript.

## Results

The collision space is the open unit coball bundle of the boundary. A regular flight has positive finite length, lies in the interior between impacts and ends transversely. The period counts flights. Strict convexity means positivity of the second fundamental form for the outward normal.

- **Theorem A, Section 2.** For an analytic ambient metric and a quasianalytic wall in the stated Roumieu scale, each regular fixed set is covered by countably many smooth hypersurfaces under the convexity and curvature hypotheses on page 2. Its Hausdorff dimension is at most 2d − 3. The Euclidean ball attains the bound. Trapped geodesics are allowed. Corollary 2.3 treats the interior flow.
- **Theorem B, Sections 3–6.** For every dimension d ≥ 2, even period q = 2N ≥ 2d and length L > 0, strictly convex nontrapping balls carry an open set of least period q and length L. All sectional curvatures can be kept arbitrarily close to −1 at fixed q and L. One may choose any exact Gevrey order s > 1 or membership in any nonquasianalytic class of the specified scale. Together with A this characterizes the classes with universal nullity for strictly convex tables.
- **Theorems C and D, Section 7.** For d ≥ 3 even a neighborhood of the center of either cap in B has no local isometry into a complete boundaryless analytic manifold of dimension d − 1. In the specified separated model a return identity near the axial orbit is equivalent to the transverse width law (7.1). It determines the difference of the two inverse branches and allows asymmetric wells.
- **Theorem E, Section 8.** Under strict negative curvature the realizable even least periods on open sets in these classes of balls are exactly 4, 6, 8, … in every dimension. A different longitudinal profile permits equal winding numbers. For q < 2d this construction gives no arbitrary pinching estimate.
- **Theorem F, Section 8.1.** For a local return identity in the separated model, the curvature signs and ratio bound (8.5) force distinct windings and q ≥ 2d. The period bound is sharp. The ratio bound is sufficient. The general problem outside this model and the odd periods lie beyond these results.

The examples use variable curvature. The open periodic regions can shrink as the tables narrow. All six theorems have proofs independent of the script.

## Build and run

The source includes its bibliography and requires no external figures. Tectonic may fetch TeX packages on its first run. The Python script needs NumPy and SciPy and uses no input files or network services.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 RAYON_NUM_THREADS=1
tectonic main.tex
python3 -I -B verify.py
~~~

The reference environment used Tectonic 0.17.0, Python 3.9.7, NumPy 2.0.2 and SciPy 1.13.1. Success prints `PASS` and returns exit status zero. Numerical results may differ slightly across platforms.

## Verification scope

| Routine | Scope |
| --- | --- |
| `certify_box` | Exact rational inequalities of Appendix A for the short family (5.3), d = 2, 3, 4 and N = 128, 256, 512. Checks the nine curvature ceilings in Table 1, bounds for convexity and escape, and a confined parameter box when d = 3. The derivation of the geometric bounds is in the paper. |
| `audit_cutoff` and `audit_geometry` | Scaled cutoff quadrature, sampled curvature operators, principal curvatures and escape Hessians. At z = 1.01 the loss in height is below double precision near 1. |
| `audit_actions` | Regularized quadrature for the action and its derivatives. The winding calculation reuses the gradient matrix. |
| `audit_thin_tubes` | At N = d = 2, 3, 4 and S = 0.42, 0.72, compares two transverse scales in (5.2), checks the two Hessians and tests the actions. |
| `audit_equal_rates` | Compares (8.3)–(8.4) with direct curvature tensors at five axial parameters for d = 2, 3, 4, 6 and N = 2, 3. |
| `audit_returns` | Integrates 19 launches in dimension three for N = 128 through 256 cap hits. Repeats the first with smaller steps and separately with a 1% change to one rate. |

Only the rational checks and their comparison with the printed ceilings are exact. The trajectory event locates the opposite cap. Radii and phases are sampled at solver nodes. The report distinguishes the full nine variables from the four independent lower-section coordinates at even hits. Section 6 proves confinement, openness and least period.

## License

The manuscript and companion script are distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
