# Same-length sector comparisons

These formulas compare actual repeated bonds with identical couplings on
physical L=6. Set family index n=2 even when another sector has a different
number of data letters per cell. In particular phi_A=pi/4 must remain fixed.

Let e_m be the ground eigenvalue of the (m+1)-position W clock with
diagonal -1 at position zero and hopping -q. Use one common physical
head coefficient

    nu = 1+q^2 - 4(e_2+1+q^2).

The exact invariant-sector scripts subtract M e_m and set nu=0 because
head number M is fixed. Restore the actual extensive energy by

    E_physical(m,M) = E_reported(m,M) + M(e_m+nu).

Thus the selected two-cell candidate is (m,M)=(2,2), and the same-length
wrong-cell/head-number competitor is (1,3). Both have 6 physical sites.
The latter's printed local-m=1 selector diagnostic is not the family's
selector and must not be used to set nu. The JSON override fixes phases
to the family-n=2 values.

The physical field is h_L=lambda^2 chi with chi=2.5e-9 in both sectors.
All q,w,D,Delta,g,t_d,lambda and phases agree. The two lambdas .1 and .05
are two distinct Hamiltonians; comparisons across cell counts must pair
identical lambda.

A one-cell length-six competitor has m=5, M=1. Its port vanishes
identically because there is only one head. Its all-zero-bit vacuum
energy is nu+e_5. This is an upper bound on that sector's true minimum
until the charged head blocks are checked. The charged blocks include
all four token species, all six clock positions and all 32 payloads;
they must not be replaced by a one-particle carrier alone at finite g.

The no-boundary all-R0 state has exact energy zero. Other headless
sectors with K>=0 and h_L>=0 have nonnegative energy. Comparing these
specific competitors is not an exhaustive all-sector selection theorem.

The two-cell selected calculation retains even charged-head parity.
In its complementary odd sector exactly one cell is charged, so no port
can act. Its minimum is therefore the sum of a full one-cell charged
minimum and a W-cell minimum, with the same nu and h_L. This check can
close the omitted-parity qualification for this finite selected sector.
For the three-cell wrong-length competitor, odd parity can contain one
or three charged cells and ports act; its omission must remain explicit.
