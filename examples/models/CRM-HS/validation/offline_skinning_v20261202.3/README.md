# v20261202.3 — Source-derived offline Skinning comparison

This is a research validation of explicit derivative C0 intervals, not a replacement for the OpenVSP native API. No upstream C++ code was changed. The optional `tools/crm_hs/research/section_curve.cpp` compiles against the original Code-Eli/Eigen archives bundled with the user's OpenVSP 3.50.5 source. The Python research evaluator implements the source rotation sequence, GetScale, two levels of periodic spline interpolation and cubic Hermite skinning. It supports the reviewed CRM curve types and default curve modifications only. Caps, free derivatives, WING geometry and global CSG are excluded. The production builder does not import these tools.

## Reproduce (Linux, g++ C++17, numpy/scipy/VTK)

From the repository root:

```sh
python tools/crm_hs/research/offline_skinning.py \
  --openvsp-source /path/to/OpenVSP-OpenVSP_3.50.5.zip \
  --baseline-zip /path/to/CRM_HS_v20261201.1_resume_20261201_230808_633.zip \
  --output /path/to/new/offline_results
```

The evaluator compiles the original library headers in a temporary directory. No OpenVSP installation, native API, source patch or optimization loop is needed. It checks the source archive and baseline VSP3/NPZ hashes, and stops if the reconstructed baseline differs by >= 1e-9 m. Do not use on arbitrary VSP3 or with other XSec modifiers. `results.json` is the actual run output; `execution.log` records the numerical experiment.

## Manual design decisions

- Fuselage: retain v20261202.1 intent. Rear two intervals reproduce the baseline exactly at sampled positions; adjusted candidate reduces rear bulge, but residual error remains. Other body intervals were not reconstructed. No new fuselage controls are invented.
- Fairing: preserve separate FUSELAGE and finite, buried ends. A seven-rib tangent-only trial improved the lobe at 45 deg but worsened other regions. Reject that trial. Fix the Right/Left ring landmarks to physical barrel-centre height Z=5.616956 m instead of the maximum-width location. Keep CAD contour and four equal-count quadrants. The lobe's W coordinate becomes consistent across the five interior ribs. The seven-rib aligned design improves accuracy without adding ribs. Two independently measured plateau stations at x=28 and 34 m further reduce errors. Those two cuts were independently re-extracted in this turn from the official STEP (61 faces; coordinate differences vs cached extraction exactly zero). The 9-aligned design is the current manual candidate, NOT a formally accepted model.
- Nacelle: retain the 14-ring design. Endpoint tangent reconstruction gives RMS 12.048 deg/max 13.888 deg, tangent-plane RMS 11.809 deg/max 13.878 deg. The latter uses the dense W difference for the circumferential derivative. No blind enforcement of G1; the CAD boundary is not known to be G1.
- Wing, tail, pylon, automatic CAD seed, and production builder/validator are unchanged.

`candidates/` holds the exact trial designs, including the old seven-rib intent. `cad_sections/` contains CAD intersection samples underlying the manual radial ring placement. The 9-aligned candidate and active intent have identical section values; notes/representation differ. Section proxy distances use 20,001 samples of the reconstructed section, not exact curve projection. Body and fairing surface distances use the independent existing CAD reference samples with original weights; no optimization or selection of validation points. All candidates are assessed at the same mesh resolution (120 steps per rib interval, 521 points in W), with selected candidate also checked at 240/1041. The rear-body metric is deliberately limited to Face 29, X>=53 m, and is not the whole-body RMS. The radial union applies only to an analytic cylinder and star-shaped fairing; it does not include wing or other geometries. Intersection angles are dense-grid diagnostics, not exact Boolean contact or official CAD edge-to-edge normal errors. Formal acceptance remains NOT_VERIFIED.
