# v20261202.6 — source-derived Design Intent review

Status: NOT_VERIFIED. Selected next-test candidates: B8 (14 body ribs), F14 (15 independent fairing ribs), N2 (14 nacelle rings, unchanged), P14 (13 pylon ribs, blending OFF). Total 93 ribs across six Geoms. Original CAD seed, existing formal VSP3, wing, tail, N2 and generic API are unchanged. No independent optimizer. This revision reuses the validated C0 and FILE_AIRFOIL harnesses; no new OpenVSP implementation is claimed.

## Candidate selection

- Body: X=4.05 and 4.10 cockpit ribs were compared, using measured CAD cuts, local cardinal derivatives from cuts at +/-0.05 m, and GetScale compensation. Choose X=4.05: B7 8.409/17.566/96.959 -> B8 7.949/17.263/65.820 mm (RMS/P95/max, original CAD samples). Face 7/11 RMS 66.331/44.859 -> 7.745/4.512 mm. Rear Face29 and tail seal remain unchanged. The source curves at 4.05 are from faces 5,11,16,61. Another attempted rear CAD cut at X=55.55 returned no curves; that exploration was abandoned, not used in the design.
- Fairing: add measured x22.2 and x40.9 transitions, chosen from previous forward and reverse residuals. Fixed 45-degree correspondence, inner completion, finite ends. Direct 8.592/17.610/60.164 -> 6.402/14.289/33.147 mm. Analytical barrel + fairing radial union (not wing-clipped): 7.672/17.204/59.144 -> 6.238/13.926/31.476 mm. Contact-plane angle RMS 12.380 -> 12.670 deg; no claim of exact CAD seam correspondence. F12 and F13 single-transition trials retained.
- Pylon: new trimmed CAD cuts at z3.17/3.20/3.24/3.28 establish the lower contour branch. Face 1 is on the higher-Y branch of those horizontal sections; fixed global side attribution lost the junction contour. Use trim-only for those ribs; gap closure remains provisional, particularly near 3.24/3.28. P10 corrects branch at old stations; P11 adds 3.20/3.28. P12 adds a core-only upper rib at z4.38 (faces 9/32/27/35) and uses a short continuation at 4.454, instead of retaining the forward lobe from z4.3. P13 independently tests the upper core with P10. P14 adds the previously measured z4.15 transition. Original side distance P9 26.479/62.149/160.497 -> P14 6.677/15.289/54.044 mm. Prior alternate sample set 30.682/65.736/187.901 -> 8.138/17.879/70.286 mm. Core and lower completion are not certified as hidden, valid material, or sufficiently connected. No separate auxiliary Geom added because these design corrections materially improve the single-WING case; exact split-model comparison remains open.
- N2 unchanged, prior reverse metric retained. No change to wing or horizontal tail.

## Reverse and terminal diagnostics

Reverse sampling is not paired at identical physical points. See provenance.json for conditions. Body B8: 120 retained points, RMS/P95/max 7.953/16.993/34.214 mm. Fairing F14: 77 retained points, 8.291/20.154/38.647 mm. Body restriction outside the central fairing, fairing restriction outside analytical barrel, sampled wing/tail exclusion; not full external-union acceptance. P14: 389 retained from 500 (344 exposed, 45 junction); 37.554/39.368/306.655 mm; exposed-only 6.967/13.394/65.452 mm. P12 39.366/36.305/320.000 mm, exposed-only 11.784/32.186/49.769 mm. P14 improves most measures but not all, and fails both directions. Retain junction in reported main diagnostic, never suppress errors for acceptance.

Endpoint rim check using 129 points, sampled wing and denser N2 shell (129 x 259). P14 upper rim: 94 internal, 35 junction; no exposed. P9 upper rim: 97 internal, 12 junction, 20 exposed. Both lower rims: 129 exposed. This is a sampled surface classification, not cap evaluation, connectivity or proof of solid material intersection. The lowest CAD point is near z3.1581, below the modeled 3.17 section. The lower cap and junction need dedicated study. Actual builder LE sweep max 87.258 deg, within the source WingSect Sweep limit +/-89 deg; still no native parameter-readback assurance.

## Replay and checks

```
python tools/crm_hs/research/review_manual_v6.py --openvsp-source /path/OpenVSP-OpenVSP_3.50.5.zip --baseline-zip /path/CRM_HS_v20261201.1_resume_20261201_230808_633.zip --output /new/result
```

Recompiled both independent harnesses and matched the saved v20261201.1 VSP3/NPZ hashes; side-grid max coordinate differences fuselage 4.272e-14, fairing 2.167e-13, nacelle 1.124e-14, pylon 2.864e-14 m. Replayed 13 explicit body/fairing/pylon candidates plus N2 on both fixed CAD sets, checked applied JSON distances. The second evaluation set is the v5 fresh set reused here, not a newly independent final holdout. See replay_results.json and candidate-specific metrics and NPZ. CAD cut records and selected/cancelled trial designs retained. v5 replay now uses its frozen intent snapshot, not current intent. Offline pytest 187 passed, 48 deselected in 24.58 s; Design Intent materialization succeeded.

## Unverified

New native VSP3 generation and readback, actual material overlap, exposed seam positions/normals, caps, self-intersections, general C1/C2/nonzero curvature, Wing Blending ON, full external-union reverse, CompGeom, CFD Mesh, VSPAERO. Do not change acceptance thresholds or promote the formal model. Recommended next step: native confirmation of the 93-rib candidate and targeted cap/contact geometry diagnosis, not indefinite additional ribs.
