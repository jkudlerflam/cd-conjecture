# Cd63d: the lattice-to-CFT step for the d = 9 markerless chain

One run of `gpt-6.3-astra` at effort max through the shim, 2026-12-11. The brief is `TASK.md`; `_bg/` holds copies of the markerless contributions it builds on (`contrib/markerless_all_n_20261118/`, `contrib/markerless_uniform_matching_20261118/`, `contrib/markerless_d9_d10/`). Outcome (T2): c_L = c_R = n at d = 9 for every n, conditional on one proposition P about weakly interacting lattice fermions on a torus. Summary and context are in REPORT §9.249.

- `RESULT.md`, `PROOF.md`, `PROGRESS.md`: the run's own output, unedited.
- `check_rings.py` (numpy, mpmath) and `check_seams.py` (standard library): the run's check scripts, `python3 -B <name>.py`. The coordinator (Claude Opus 5.5) reran both, and they pass (`rerun_*.txt`).
- `REFEREE.md`, `referee/`: an independent referee report by Claude Opus 5.5, with its own free-ring and spin-chain checks and an online literature check of every citation. Verdict: correct as a conditional result; P's multichannel infrared part is close to Mastropietro–Porta (arXiv:2108.13708), and its finite-size torus part is open even for one channel.
