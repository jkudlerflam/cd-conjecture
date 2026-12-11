# adversary: attack on codes / encodings / gadgets / lowerbound (2026-12-11)

Claude Opus 5.5 for Sal Pace. AI-produced, not human-reviewed. The verdict table, the exact corrections needed and
how to reproduce are in [ATTACK.md](ATTACK.md).

Headline [checked]: lowerbound Theorem A (no-gap codeword bound) holds only for compilers that work for a
positive-measure set of bonds. For the specific bond h = SWAP (d=3), a Hermitian range-5 codeword compiler exists
(`swap_construct.py`), against the generic bound of 6. So the bound cannot be quoted for the d=8 wall bond or the
d=7 trimer without re-running it on those bonds. All other headline claims survived independent re-checks, some with
wording corrections (see ATTACK.md).

Unfinished: `lb_indep.py 8 7` and `codes_brute.py 4 10 --nospacing` were stopped at the end of the budget. Their logs
(`logs/lb_indep_r8d7.log`, `logs/codes_brute.log`) are incomplete and are not evidence.
