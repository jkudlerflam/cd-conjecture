# Exact zero-port selection for the seven-state background-control family

**[Proved in this contribution; independent audit requested.]** This result
concerns the literal seven-state single-rail family with an antisymmetric
pair port, one right-hand conversion, and physical LL/RR bit swaps and
L1/R1 fields. Here the port is set to zero. It is not a nonzero-port
ground-sector theorem or a CFT statement. The backgrounds may be held
fixed when turning off the port as an auxiliary comparison.

## Hypotheses and exact token comparison

The physical basis is `L0,L1,R0,R1,W,A,B`. Every head follows
`H R_a <-> L_a H`, with magnitude-one walks, A's sign `(-1)^a`, and
the ordinary sign for W and B. A and B have equal positive onsite cost
Delta above W. The only conversion is
`g |B R0><A R1| + h.c.`. The zero-port head chemical potential is nu.
The illegal-pair penalty is `K Pi_LR`, with K>=0.

Allow arbitrary complex LL and RR swaps and arbitrary real L1/R1 fields:

```
H_bg = t_bg [sum_i (u_L P_L1(i) + u_R P_R1(i))
       + sum_i (kappa_L |L1 L0><L0 L1|
              + kappa_R |R1 R0><R0 R1| + h.c.)_i].
```

All these terms preserve each frozen boundary projector
`B_i = [x_i is not L] [x_(i+1) is not R]` and the illegal-pair count.
At zero port they act independently within the boundary intervals.

In a length-b one-head cell, multiply the A-state with head position j
and payload a by `(-1)^(sum_(i<j) a_i)`. This removes A's walk signs.
The same gauge leaves H_bg unchanged: an LL swap permutes two already
crossed bits, an RR swap permutes two uncrossed bits, and fields are
diagonal. Therefore at g=0 each active-head Hamiltonian is exactly a
copy of the W-cell Hamiltonian plus Delta, including the backgrounds.
The conversion matrix is a disjoint matching on physical words, so its
norm is at most |g| on a one-head cell. Consequently

```
E_active(b) >= E_W(b) + Delta - |g|                 (1)
```

for every b and every background above. In particular, Delta>|g|
excludes active heads from the global zero-port ground sector uniformly
over all cell lengths. This does not rely on a comparison whose error
grows with the cell length.

## Cell length selection and a robust background allowance

With backgrounds and conversion absent, a W cell of physical length b
has ground energy `nu - 2 cos(pi/(b+1))`. Write

```
a_b = 2[1-cos(pi/(b+1))],
delta_b = (b+1)a_b - b a_(b+1),
nu_* = 2 - (delta_(b_*) + delta_(b_*-1))/2,
e_b = (nu_* - 2 + a_b)/b.
```

For b_*>1, this selects b_* uniquely among positive integer lengths.
Indeed a(x)=2[1-cos(pi/(x+1))] is strictly convex for x>=1, so
`delta_b-delta_(b+1)=(b+1)(a_b-2a_(b+1)+a_(b+2))>0`, while

```
e_(b+1)-e_b = [(2-nu_*)-delta_b]/[b(b+1)].          (2)
```

The densities strictly decrease before b_* and strictly increase after
it. Moreover e_(b_*)<0, since delta_(b_*)>a_(b_*). Define the positive
gap against every other length and the headless baseline by

```
gamma = min(e_(b_*-1)-e_(b_*),
            e_(b_*+1)-e_(b_*), -e_(b_*)).
```

Let

```
epsilon_bg = |t_bg| [max(|u_L|,|u_R|)
                        + max(|kappa_L|,|kappa_R|)].
```

On a cell of length b the background norm is <=b epsilon_bg, so its
ground energy density differs from e_b by at most epsilon_bg. Thus
`2 epsilon_bg < gamma` preserves the unique minimizing cell length.
This also beats headless words, whose background energy density is at
least -epsilon_bg. Illegal headless boundary intervals have the same
lower bound plus their nonnegative K penalty. Any boundary interval
with a head is exactly L* H R*; a headless interval has only L/R data.
This exhausts the full physical Hilbert space, including the uniform
all-L and all-R rings without any boundary.

On rings whose length is a multiple of b_*, equations (1)–(2),
Delta>|g| and `2 epsilon_bg<gamma` therefore force every global
zero-port ground state into an all-W, equal-length-b_* sector. Payload
states and the translated boundary patterns may still be degenerate.
Incompatible ring lengths require a defect comparison and are not
covered by this exact statement.

## Application to the finite two-flavour seed

Here b_*=3 and Delta=2-sqrt(2). Its exact-specified background uses
u_L=mu+eta, u_R=mu, and equal complex swaps. The supplied calculation
`selection_budget.py` computes nu_*, gamma and the above sufficient
background allowance from the algebraic seed. It does not set g, lambda
or t_bg to a purported finite CFT point.

The next essential gap is nonzero-port selection. The port connects
neighbouring cell clocks and changes two W heads into A/B heads. A
global extensive norm bound alone cannot compare a dilute wrong-length
defect with the correct interacting bulk. That connected comparison
and uniform infrared matching remain open.

The independent-complex-swap n=3 seed also satisfies these exact
hypotheses: it adds no WR1 projector and keeps the same head-independent
background form. Its b_*=4, Delta=2−2cos(pi/5) and its separate scalar
budget are recorded in selection_budget.json. Both kappa_L and kappa_R
are included in the maximum defining epsilon_bg. The four-control
matched-swap n=2 tuple and six-control n=3 tuple are not conflated.
