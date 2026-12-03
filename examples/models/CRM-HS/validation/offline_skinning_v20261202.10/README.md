# v20261202.10 P28 evidence

Only the pylon upper Design Intent is changed. `previous_intent/` contains the v9 snapshot. `RESEARCH_README.md`, `research_manifest.json`, and the research subdirectories preserve the original provisional evidence, including absolute Linux paths in research scripts. The source cuts at 4.26, 4.32, 4.338, 4.343 m are referenced by the formal intent.

The dense upper 94,752-point screen reports P27/P28 proxy RMS 7.698/4.980 mm and STEP direct subset maxima 39.900/27.961 mm. The direct subset is not a certified continuous maximum. The 3,119 new CAD points contain three lower-region sampled exceedances, unchanged by design. Native holdout checks both the original v9 point set and the new pylon set. External envelope and dimensional acceptance remain open.

Equal tess is a post-validation output operation: Main Wing reference Tess_W=33, all six Geoms, existing equalize_vspaero_tessellation API. The dense validation VSP3 is retained. The output is saved/reloaded, checked at fixed continuous UV coordinates and subjected to separate CompGeom measurements. No solver or CFD Mesh. No automatic sample promotion.
