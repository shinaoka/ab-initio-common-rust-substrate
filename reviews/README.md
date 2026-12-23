# Review records

Records of clean-room reviews (see `src/process/clean-room.md`).

The reviews dated 2026-11-05 (groups A-C) were performed on the **Japanese** version of the LCAO (OpenMX-style)
chapters, before the repository was reorganized and translated into English (2026-11-10). They are kept in
Japanese as historical records. File paths in them refer to the old layout (`src/modules/...`, now
`src/methods/lcao-openmx/modules/...`).

The reviews dated 2026-11-10 (groups R1-R6, in English) re-reviewed the **English** translation of all LCAO
chapters, design pages and source indexes against the same reference (GPU version, commit 3871b1f) and manual 4.0,
and checked translation fidelity against the Japanese originals (commit c7a6451). Points left to the maintainer
are listed at the end of each record.

The review dated 2026-11-10 (group R7) covered the new GPU chapters (`design/gpu-strategy.md`,
`modules/gpu-mixed-precision.md`) and the related licensing rows, against the GPU version at commit 08d0521, including
factual accuracy of all numbers and thresholds.

The review of 2026-12-23 covered the quadrature and interpolation section of the neutral-atom chapter (Section 1.5) and the
related sentences of the energy and two-center chapters, against the GPU version at commit 3871b1f, by an AI reviewer session
separate from the writer. No leakage was found; its factual corrections were applied. Not verified by the review: the measured
differences, and the step that samples the basis transform (checked only through the agreement with the fixtures).
