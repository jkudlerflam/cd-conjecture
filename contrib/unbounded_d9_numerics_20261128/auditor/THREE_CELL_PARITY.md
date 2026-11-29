# Exact odd-parity exclusion for the diagnostic three-cell sector

2026-11-29. **[Proved finite-sector bound; independently derived by the
auditor after the manager proposed the port-support argument.]** This
concerns the complete fixed-boundary sector of three n=2 cells on L=9,
at physical d=9. It is not a comparison with other cell tilings and is
not a thermodynamic selection or CFT theorem.

Use the literal modified bond with

    q=1/2, w=4/5, Delta=1/2, D=1, g=1/10, t_d=1/100,
    phi_A=pi/4, phi_B=0, psi_A=pi, psi_B=pi/2,
    lambda in {1/10,1/20}, h_L>=0.

Any common head coefficient is a constant on this three-head sector and
may be subtracted, together with three vacuum clock energies e_v. All
clock positions, five head species and payload states are retained.

## The total three-cell port has norm sqrt(2)

For edge e=(x,x+1), a port source has two W heads, at clock positions
n and 0 respectively. Its two targets have head pairs (XA,B) and (XB,A)
at those same positions. The third cell is arbitrary. Denote the source
and target basis supports by S_e and T_e.

Every pair of distinct edges of a three-cycle shares a cell, with
opposite left/right roles at that cell. Therefore:

- S_e and S_f cannot intersect for n>=1: the shared W would need clock
  positions n and 0 simultaneously.
- T_e and T_f cannot intersect: the shared head would need to be both
  an express token and an active token (and be at the two endpoints).
- S_e and T_f cannot intersect: the shared head would need to be W and
  charged simultaneously.

The same-edge source and target supports are also disjoint. Hence all
three Hermitian edge-port operators act on mutually orthogonal subspaces,
and V_e V_f=0 for e!=f. Each edge is a direct sum of one-source/two-target
stars with unit-magnitude amplitudes, whose nonzero eigenvalues are
plus/minus sqrt(2). Consequently

    ||V_0+V_1+V_2|| = sqrt(2).

This argument includes creation versus annihilation on different edges;
their basis supports are disjoint. The n>=1 condition is essential to
the source-support statement. For longer rings disjoint edges exist,
so this three-cycle norm must not be reused without a new argument.

## A rational lower bound on a complete charged cell

The W clock has diagonal -1 at its left endpoint and hopping -1/2.
The real trial vector (1,12/25,1/5) has Rayleigh quotient -985/794,
so e_v<=-985/794. Thus the charged data-rail diagonal after subtracting
e_v is

    a=Delta-e_v >= 691/397.

Apply a positive diagonal similarity transform to the full charged-cell
matrix, assigning weights (11/10,23/20,1) to active-head positions and
(7/10,7/10,7/10) to express-head positions. These weights are the same
for both species and every bit word. The conversion has absolute row
sum at most g, including every finite-g payload state. The row-radius
costs, after putting the common diagonal a in evidence, are bounded by

| Row type and position | Radius minus extra diagonal D |
|---|---:|
| Active 0 | 173/110 |
| Active 1 | 359/230 |
| Active 2 | 927/1000 |
| Express 0 | 11/7 |
| Express 1 | 1 |
| Express 2 | 1/70 |

The active endpoint n=2 has no conversion, since its head is followed
by the next cell rather than a data letter. All phases and A parity
signs have unit modulus and do not change these bounds. Weighted
Gershgorin therefore gives the rigorous full-cell bound

    H_charged-e_v >= delta_* I,
    delta_* = 691/397 - 173/110 = 7329/43670 > .16782688.

This lower bound does not use the numerical charged-cell minimum
.36620612467 and does not invoke the published selector theorem, whose
parameters differ.

## Odd parity cannot contain the selected-sector ground

Odd charged-head parity in three cells has one or three charged cells.
Since every W cell is nonnegative after subtracting e_v and every
charged cell costs at least delta_*, H0 restricted to odd parity is
at least delta_*. The physical L1 field is nonnegative. Thus

    H_odd >= delta_* - sqrt(2)|lambda|.

The right side exceeds .02640552 at lambda=.1 and .09711620 at
lambda=.05. An all-zero-bit product of the three W-clock ground states
has energy zero and belongs to even parity, so E_even<=0. Therefore the
minimum over the complete fixed three-cell sector is in even parity.

`three_cell_parity_check.py` checks the rational arithmetic and enumerates
the complete 15^3 head/clock support labels, without diagonalization.
Payload labels are spectators of the port and give identical copies.

## Exactly 64 low states in the complete selected sector

The manager independently checked the argument above and proposed the
following min–max extension, verified here. The three-position clock is
the hopping path, whose lowest eigenvalue is -1/sqrt(2), minus a rank-one
positive projector. Rank-one interlacing puts its second eigenvalue at
least -1/sqrt(2). Hence its gap is at least

    985/794 - 1/sqrt(2) > 2 delta_*.

The even-parity H0 therefore has exactly 2^(3*2)=64 zero-energy physical
code states, and every other even state costs at least 2 delta_*: it
contains a clock excitation or at least two charged cells. Let E_j denote
ordered eigenvalues in even parity. The code trial space has P V P=0,
and the field has expectation at most 6 h_L, so min–max gives

    E_64 <= 6 h_L,
    E_65 >= 2 delta_* - sqrt(2)|lambda|.

For h_L=lambda²/(400000000), the resulting even-sector gap exceeds
.1942324105 at lambda=.1 and .2649430887 at lambda=.05. Combining this
with the odd-parity lower bound proves that the complete 60^3=216000
dimensional selected three-cell space has exactly 64 lowest states in
even parity, separated from every other state by at least

    delta_* - sqrt(2)|lambda| - 6 h_L > 0.

The two lower bounds exceed .0264055270 and .0971162052, respectively.
These bounds justify which finite low band the eigensolver must recover;
they do not guarantee its individual tiny internal spacings are resolved.
No different-length, different-head-number or dead-cell sector is covered.
