# Self-occupancy adapter validation

Reference commit: `12e51e1778b6aa0387a200ba4b0f57964aca322e`. These are geometry/software checks, not validation against physical walls or global localization.

- **PASS** — Correct link dimensions and root positions for 3, 8 and 40 links
- **PASS** — Repository footprint geometry is SE(2)-equivariant
- **PASS** — Stable-half registration preserves an unchanged curved posture
- **PASS** — Accumulation is monotonic; alpha accounting closes; union retains holes
- **PASS** — Deleting truth poses and commands leaves reconstruction identical
- **PASS** — Uploaded JSON and supplied roots work for a 3-link robot
- **PASS** — Uploaded XLSX degree angles convert correctly
- **PASS** — CSV and XLSX upload geometry agree
- **PASS** — Invalid inputs and collinear StableCurve degeneracy fail clearly without hanging
- **PASS** — Actual notebook action copies all eight exports to requested folder (a check of the original app's export button; the app is not part of this repository)

Default replay: 181 selected simulator observations, exact sampled footprint union 4.239854539812867 m².

Source functions are pinned and unmodified. The raster intentionally uses regular metric spacing; no legacy-raster bitwise parity is claimed. The adapter rejects collinear postures before entering the upstream PCA routine, whose iteration was unbounded at `12e51e1` and could hang. Current `geometry/pca.py` caps the iteration and raises `DegenerateInputError` (PR #27).
