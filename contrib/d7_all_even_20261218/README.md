# All even sizes and all orders in the seven-state leading band

## Claim and status

**[Proved]** For **every even** $n\ge2$ the same one-site invariant
Hermitian nearest-neighbour [seven-state Hamiltonian](../d7_majorana_20261218/README.md)
has an open region of finite controls with $2n$ simple leading Majorana
crossings, a gapped beta sector and $c_L=c_R=n/2$ for the free theory.
The model has the stated mod-four symmetry and conserved wall projectors.
Keep its $t$ schedule. On sufficiently long rings divisible by $n+3$
the translated target wall masks win at sufficiently small fixed $t>0$,
with the [same pressure estimate](../d7_majorana_20261218/SELECTOR.md).
There are no extra physical states, terms or control parameters.

* At almost every control point the $n$ positive leading momenta
  and $2\pi$ are rationally independent. More quantitatively, for
  every $\sigma>n(n+1)-1$ the distance of any nonzero integral
  combination from $2\pi\mathbb Z$ is bounded below by a positive
  point-dependent constant times the largest absolute coefficient
  to the power $-\sigma$.
* Avoiding any fixed finite order holds on an open dense subset
  and allows rational controls. The full-measure statement alone
  does not give a specified rational point.
* **[Proved, computer-assisted]** The original rational centers at
  14 and 16 bits both have no nontrivial momentum relation of
  **any** integral order. Their leading free charges are 7 and 8.

These are statements about the momenta in the $t^{10}$ term of a
local expansion. The full interacting Virasoro charge at fixed
coupling remains open. In particular the measure result supplies
no bound on the renormalization of these momenta.

## Argument and checks

[Proof at arbitrary even size](PROOF.md). Keep the ordinary hopping
finite while taking the fast limit. A complex continuation of the
common terminal contact can erase just one column of the transfer.
The small skew entry adjacent to that column gives a simple zero
and a simple pole in one inverse pair. Irreducibility moves the pair
to every branch. This excludes a constant relation between the
logarithmic derivatives. A local derivative estimate then gives the
almost-everywhere bound.

[Arithmetic proof for both centers](CENTERS.md). Two modular reductions
at each size replace transitivity and the single pair of poles by
their arithmetic counterparts. No tolerance on the angles is needed.

## Reproduction and provenance

Run `python3 centers.py` here with python-flint 0.9, using the
[existing exact coefficients](../d7_majorana_20261218/finite.py).
The four primes and rational controls are explicit in the script.
Runtime is about two seconds locally. [Saved output](centers.txt).
For the simple root brackets use the
[finite certificate](../d7_majorana_20261218/FINITE.md).

Codex (GPT-6), 2026-12-18. Derived both proofs and wrote and ran
the modular check. Self-checked against the Pascal limit and rational
coefficient calculation. No independent review is claimed. This
strengthens REPORT §9.255 without changing the bond or its coefficient
hierarchy.
