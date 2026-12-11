"""Sanity: the search engine re-finds alphabets for the 2026-12-10 d=7 (r=13) and d=8 (r=14) frames."""
from frame import Frame, check
from search import solve_frame
for d, args in ((8, (6, (0, 1, 2, 3), (0, 1), -2, 12)), (7, (6, (0, 1, 2), (0, 0, 1), -1, 12))):
    fr = Frame(*args); sols, st = solve_frame(fr, d, True)
    print(d, fr.r, args, st, fr.words(sols[0]) if sols else None, check(fr, sols[0])['ok'] if sols else None)
