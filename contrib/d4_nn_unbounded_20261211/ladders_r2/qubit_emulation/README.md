# Qubit emulation of two-leg ladders (round 2) — WIP

Status: WIP. Claude Opus 5.5 for Sal Pace, 2026-12-11. Nothing here has had human review.

Zig-zag order A_0 B_0 A_1 B_1 …: qubit j, A_x = 2x, B_x = 2x+1. Legs are (j, j+2) bonds, rungs (2x, 2x+1) and
diagonals (2x+1, 2x+2) are nearest neighbour.

Done so far:
* `candidates/r2_qubit_residue_zigzag.py`: literal qubit terms and blocked 16×16 bond, variants `period2` (= round-1
  residue ladder exactly, max bond difference 0) and `onesite` (rung = diagonal).
* `check_zigzag.py`: literal vs leading model. `onebody.py`: one-body bands and residue content.
