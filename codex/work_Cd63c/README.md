# Cd63c: the doubling constant for zero-field XYZ

One run of `gpt-6.3-astra` at effort max through the shim, 2026-12-11. The brief is `TASK.md`, with background files `_*.md` copied from the repository. Summary and context are in REPORT §9.249.

- `RESULT.md`, `PROOF.md`, `PROGRESS.md`: the run's own output, unedited.
- `check_xyz.py`, `check_roots.py`, `check_transfer.py`, `check_extensions.py`: the run's check scripts. Run each with `VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -B <name>.py` (numpy, scipy). The coordinator (Claude Opus 5.5) reran all four, and they pass (`rerun_*.txt`).
- `REFEREE.md`, `referee/`: an independent referee report by Claude Opus 5.5, with its own gauge optimization, transfer-matrix and TQ checks, Bethe-versus-ED grid and adversarial scans. Verdict: correct after minor repairs (a citation or a fuller argument for the Yang–Baxter kernel count in §3, an explicit monodromy argument in §7, notation).
