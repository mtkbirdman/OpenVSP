# v20261202.4 — source-derived Design Intent comparison

Status: NOT_VERIFIED. Original automatic CAD seed and official placeholder VSP3 are unchanged. No iterative optimizer, no native VSP3 regeneration. New candidates B3 (body, 11 ribs), F7 (fairing, 9 ribs), N2 (nacelle, 14 rings). Wing, tail, pylon unchanged.

## Evidence
- `body_results.json`: corrected GetScale-aware body comparisons. Earlier uncorrected B1/B2 experiments in `trial_results.json` are rejected because untouched neighboring derivative lengths changed. B3 forward 16.165/31.303/138.994 mm; Face33 is retained as an error source, not an independently modeled seal.
- `fairing_trial_results.json`: fixed 45-degree lobe landmark including finite hidden end profiles. F7 direct 21.349/49.520/123.735 mm; barrel-fairing radial envelope 20.504/46.357/123.723 mm; no wing clipping.
- `nacelle_trials.json` and `nacelle_reverse.json`: N2 midpoint condition, strength only, 14 rings, forward 3.040/6.455/11.171 mm; reverse 3.189/7.853/11.376 mm (500 area-weighted samples to exact trimmed CAD). N3 adds one ring with negligible distance improvement, rejected.
- `pylon_linear_evidence.json`: holdout comparison of unblended linear loft at 131 native W values; arbitrary new FileAirfoil curves and caps not reproduced. No pylon change.
- `cad_sections/`: extra physical-X cuts in metres; original CAD SHA and face identity inherited from checked STEP.
- `candidates/`: full compared definitions, including rejected trials.

## Reproduce
Run in environment with NumPy, SciPy, VTK, a C++17 compiler, and the original supplied archives:

```bash
python tools/crm_hs/research/review_c0.py --openvsp-source /path/OpenVSP-OpenVSP_3.50.5.zip --baseline-zip /path/CRM_HS_v20261201.1_resume_20261201_230808_633.zip --output /new/result
```

This compiles the bundled Code-Eli/Eigen research harness and rechecks native baseline grids, then compares stored design candidates and fine-grid selected candidates. Reverse evidence was obtained using the existing `validate_geometry.exact_distances` against the matched trimmed STEP faces; no claim that full Boolean-exposed reverse validation is complete. The original v20261202.3 replay reads its archived intent snapshot.

## Limits
Native build, end caps, arbitrary nonzero curvature and general C1/C2, exact intersections, self-intersection, full flowpath, CompGeom, CFD/VSPAERO remain unverified. Reference samples were used repeatedly in design decisions and must not be treated as a fresh holdout for final acceptance. No tolerance relaxation.

## Actual rerun and unfinished work
The new research CLI was rerun with freshly compiled bundled Code-Eli/Eigen and reproduced all forward comparisons, including finer-grid selected candidates. Baseline candidate VSP3 and NPZ hashes were checked for fuselage, fairing, nacelle, pylon and integrated model. Baseline result archive SHA256: `980d407bd43048a9dbaac52593235668ab0303657ae2ef4d3a2e0b22c1b88f17`.
The barrel+fairing reverse OCCT run was stopped during F7 after the F5 diagnostic completed (slow; no wing clipping), so no F7 reverse result is claimed. F5 reverse 97.455/76.785/729.356 mm is a trimmed-CAD diagnostic with wing-hidden regions unresolved, not the acceptance metric.
Offline pytest: 185 passed, 47 deselected in 23.22 s. Intent materialization succeeded.
