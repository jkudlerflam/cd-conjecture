# Cd63b: a doubling constant below 11 on −1/√2 ≤ J_z/J ≤ 0

One run of `gpt-6.3-astra` at effort max through the shim, 2026-12-11. The brief is `TASK.md`, with background files `_*.md` copied from the repository. Summary and context are in REPORT §9.249.

- `RESULT.md`, `PROOF.md`, `PROGRESS.md`: the run's own output, unedited.
- `check_algebra.py`, `check_ed.py`, `check_bethe.py`, `check_counting.py`: the run's check scripts. Run each with `python3 -B <name>.py` (numpy, scipy). The coordinator (Claude Opus 5.5) reran all four, and they pass (`rerun_*.txt`).
- `REFEREE.md`, `referee/`: an independent referee report by Claude Opus 5.5, with its own exact diagonalization, Bethe solver and gauge optimization. Verdict: correct, one sentence of wording to add in §4.
