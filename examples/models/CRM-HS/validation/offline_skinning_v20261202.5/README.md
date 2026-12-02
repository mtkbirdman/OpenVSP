# v20261202.5 — source-derived manual shape review

Status: NOT_VERIFIED. Selected next-test candidates: B7 (13 body ribs), F11 (13 independent fairing ribs), N2 (14 nacelle rings, unchanged), P9 (9 pylon ribs, blending OFF). Total 86 ribs across six Geoms. The CAD automatic seed, existing formal VSP3, main wing, horizontal tail, N2, and generic API are unchanged. No independent optimizer.

## Source-derived wing reconstruction
`file_airfoil.cpp` reproduces the reviewed default FileAirfoil::MakeCurve/UpdateCurve and VspCurve::Decompose/Compose, XSecCurve::CloseTE/CloseLE and ToBinaryCubic using the bundled Code-Eli. Thickness multiplier=1; no trim, shift, inversion, deflection or other modifiers; flat leading/trailing closure. `review_wing.py` applies the pylon builder's rigid transformations and unit-interval linear SkinRibs (WingGeom::UpdateSurf with blending OFF). Original native side grid: 5895 points, maximum error 2.8643e-14 m, RMS 6.3827e-15 m; excludes two end-cap intervals. The prior 4585-point linear holdout check is a different comparison. Not a general WING implementation.

## Manual choices and evidence
- Body B3 to B7: replace moving maximum-width landmarks by normalized heights 0, 0.5, 1 at x53,57,61.8; set local CAD derivatives from +/-0.05 m cuts. Add x49 (cylinder departure) and x59 (aft change) and preserve untouched physical derivatives with GetScale compensation. Original points 16.165/31.303/138.994 -> 8.409/17.566/96.959 mm (RMS/P95/max). Residual cockpit error remains; Face33 seal not independently modeled. B4/B5/B6 comparisons retained.
- Fairing F7 to F11: explicit radial-lobe transitions at x24,26,36.5,41.6. Retain 45-degree correspondence and finite buried ends. Direct 21.349/49.520/123.735 -> 8.592/17.610/60.164 mm. Radial union of analytical barrel and fairing, not wing-clipped: 20.504/46.357/123.723 -> 7.672/17.204/59.144 mm. Contact angle RMS 12.380 deg, not matched CAD normal correspondence. No G1 or Boolean claim.
- Pylon P0 to P9: z4.0 resolves curved upper leading edge; trial stations z3.6,3.85 improve lower and upper transition. Limit recovered forward continuation at z3.6 and 3.7 to observed trim min minus 0.1 m. Do not trim upper leading edge indiscriminately (P5-P7 rejected). Forward side distance 47.458/110.177/169.320 -> 26.479/62.149/160.497 mm. Reverse 500 samples to exact trimmed CAD, diagnostic exclusion of hidden points: 85.201/252.660/404.192 -> 40.501/85.437/306.419 mm. No guarantee of hidden completion, material intersection, caps or flowpath. Blend seeds recalculated for consistency but not evaluated; use OFF only.
- N2: previous accepted diagnostic distance candidate retained; native confirmation still required.
- Original CAD cuts and all explicit trial designs are stored in cad_sections and candidates. `source_curves` in pylon retains original seed evidence; new cut paths are listed separately. The additional JSON metadata and recalculated inactive blend seed do not alter the evaluated OFF shape.

## Fresh sample check and restricted reverse
`fresh_reference.npz` uses original STEP, matched face identities, seed 528791 and density 15; sampled after trial designs were chosen, not used for parameter selection. Fresh RMS B3/B7 15.050/8.012, F7/F11 19.775/8.011, P0/P9 45.937/30.682, N2 3.100 mm. Sampling procedure is related to original, not proof of independent exact whole-surface acceptance.
`reverse_body_fair.json`: restricted diagnostic, 400 area-stratified points on each entire side mesh before right-half and region selection. Body outside x21.7..42.16 only; fairing outside analytical barrel only; sampled wing/tail hidden points excluded; exact OCCT distance to body+fairing trimmed CAD. B3 131 points RMS 17.764 -> B7 120 points RMS 9.908 mm. F7 116 points RMS 23.333 -> F11 73 points RMS 18.557 mm; P95 and max worsen. Do not compare as a fixed-point paired test or full external-union reverse gate. Reverse points and labels preserved. Pylon reverse has its own 500-point samples and sampled closed wing/N2 shell exposure classification. No certification of sampled shells as valid smooth solids.

## Replay
In a research environment with NumPy, SciPy, VTK, C++17 and the original supplied archives:

```bash
python tools/crm_hs/research/review_manual_v5.py --openvsp-source /path/OpenVSP-OpenVSP_3.50.5.zip --baseline-zip /path/CRM_HS_v20261201.1_resume_20261201_230808_633.zip --output /new/result
```

This compiles the two independent C++ curve harnesses, validates archived native samples and hashes, replays recorded forward candidates on original and fresh samples and checks that the current applied intent reproduces selected distances. No optimizer. The older v20261202.4 replay uses its frozen intent snapshot. Reverse evidence uses existing validate_geometry.exact_distances; provenance.json specifies sampling. For native generation, materialize the explicit intent and run existing pipeline with no --pylon-blend; never overwrite the official VSP3 until accepted.

## Unverified
Native candidate generation/reload and all-component integration; caps, general C1/C2/nonzero curvature, general WING, Wing Blending ON, exact union exposure and intersections, self-intersection, full flowpath, CompGeom, CFD Mesh, VSPAERO. No tolerances relaxed. B7 and P9 still exceed sample max gates; F11 direct and restricted reverse also exceed gates. Retain as next-test candidates only.

## Actual replay and tests
Recompiled both research harnesses from the supplied source libraries, verified original native candidate VSP3/NPZ SHA256 for four components, reproduced all 21 recorded forward comparisons and verified the current selected intent geometry. See replay_results.json. Offline pytest: 186 passed, 48 deselected, 21.47 s. Intent materialization succeeded.
