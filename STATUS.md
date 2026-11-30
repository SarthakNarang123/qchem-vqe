# STATUS: qchem-vqe (end of phase 2, 2026-11-30)

## Deliverables
- Technical report: `report/qchem-vqe-report.pdf` (29 pages). Typst source is `report/*.typ`;
  every number comes from `report/numbers.typ`, which `report/make_numbers.py` generates from
  `results/*.json`.
- One-pager: `onepager/qchem-vqe-onepager.pdf` (source `onepager/onepager.typ`, same numbers file).
- Rebuild both: `python report/make_numbers.py`, then `..\_tools\.venv\Scripts\python report\compile.py`.

## What works
- `src/qvqe/`: Pauli algebra; fermion operators and molecular Hamiltonians (H₂, LiH, linear H₄);
  JW / parity / BK as binary encodings; parity tapering of Hamiltonians *and* circuits;
  sector-restricted exact diagonalization; a statevector simulator; HEA and UCCSD (selectable
  excitation ordering); parameter-shift gradients; COBYLA / L-BFGS-B / SPSA; QWC-grouped shot
  sampling from statevectors and density matrices; native compilation with a peephole pass;
  a depolarizing density-matrix simulator; ZNE.
- 33 pytest tests pass (~1 min), including cross-checks against OpenFermion and PySCF.

## Headline results (all simulated)
- UCCSD is exact (≤ 5.8e-10 Ha) on the H₂ and LiH curves, which is expected with 2 electrons.
  On H₄ (4 electrons) it gets 7/11 spacings within 1.6 mHa, with a worst error of 3.54 mHa.
  Excitation ordering changes it by up to 1.02 mHa (`results/ansatz_ablation.json`).
- HEA within chemical accuracy: H₂ 24/25; LiH-6q 7/20 with cold starts and 9/20 warm-started
  (`results/pes.json`, `results/ansatz_warm.json`). On LiH-6q, depth L=4 reaches chemical
  accuracy in 4/5 starts and L=1 in 0/5, an expressibility limit (`results/ansatz_depth.json`).
- Mapping ablation (`results/mapping_ablation.json`): under depolarizing noise the error tracks
  the CNOT count. Tapered parity is best: H₂ goes from 52 to 10 CNOTs with 4.2× less error at
  p2 = 1e-3. BK is worst on LiH-6q. Shot efficiency is not monotone across molecules.
- ZNE with shots (`results/noise_phase2.json`): bias 40.7 → 0.17 mHa, spread ×2.68
  (Richardson) and ×1.68 (linear). SPSA under shots reaches chemical accuracy in 20/20 seeds
  at ≥ 1000 shots per group and 3/20 at 100.

## Fixed in phase 2
- The LiH grids contained 2.2 Å twice, so the phase-1 "7/21" is really 7/20. Grids now use
  `np.unique`, and the analysis deduplicates. See `docs/notes.md`.

## Possible phase 3 / future work
- Excitation-specific CNOT-efficient circuits, then a rerun of the noise studies.
- ADAPT-VQE on H₄ and larger active spaces.
- Readout error and a calibrated device noise model.
- Website content.

## Repo
https://github.com/SarthakNarang123/qchem-vqe
