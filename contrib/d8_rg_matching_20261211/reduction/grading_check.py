"""Exhaustive check of Lemma C (no local fermionic grading with odd payload).

Enumerates all 2^8 letter-diagonal Z2 gradings p of the eight-state alphabet
and tests whether every off-diagonal transition of the literal physical bond
(contrib/d8_wall_band_20261204/bond.py, plus the chiral data exchange
10 <-> 01) is parity even.  A spin chain is the Jordan-Wigner image of a
local fermion chain with this grading iff every local term is even.
Also checks that, when 1 is odd, the walk signs sigma_s(b) equal the
fermionic exchange signs (-1)^{p(s)p(b)} exactly for p(A)=p(XA)=1,
p(B)=p(XB)=0.  Standard library + the repo's bond.py; runs in < 1 s.
"""
import itertools, json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "d8_wall_band_20261204"))
from bond import LETTERS, CHARGE, rules  # noqa: E402

trans = [(src, dst) for src, dst, _, _ in rules(0.5)]
trans.append((("1", "0"), ("0", "1")))          # chiral data exchange
walks = [(src, amp) for src, dst, amp, fam in rules(1.0)
         if fam == "base" and src[1] in ("0", "1")]

def even(p):
    return all((p[a] + p[b]) % 2 == (p[c] + p[d]) % 2 for (a, b), (c, d) in trans)

sols = []
for bits in itertools.product((0, 1), repeat=len(LETTERS)):
    p = dict(zip(LETTERS, bits))
    if even(p):
        sols.append(p)
odd_payload = [p for p in sols if (p["1"] - p["0"]) % 2 == 1]
charge_parity = {x: CHARGE[x] % 2 for x in LETTERS}

# gradings with 1 odd that reproduce walk signs as fermionic exchange signs
stat = []
for bits in itertools.product((0, 1), repeat=4):
    p = dict(zip(("A", "B", "XA", "XB"), bits)); p.update({"0": 0, "1": 1})
    ok = all((-1) ** (p[s] * p[b]) == (1 if amp < 0 else -1)  # amp = -speed*sigma
             for (s, b), amp in walks)
    if ok:
        stat.append(p)

out = {
    "n_even_gradings": len(sols),
    "even_gradings": sols,
    "payload_parity_p1_minus_p0": [(p["1"] - p["0"]) % 2 for p in sols],
    "even_gradings_with_payload_odd": odd_payload,
    "charge_parity_is_even_grading": charge_parity in sols,
    "statistics_gradings_payload_odd": stat,
}
print(json.dumps(out, indent=1))
assert not odd_payload, "Lemma C fails"
assert charge_parity in sols
print(file=sys.stderr); print("Lemma C confirmed: no letter-diagonal even grading has the payload letter 1 odd relative to 0.", file=sys.stderr)
