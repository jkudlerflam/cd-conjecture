# From an eight-state bond to the shifted transfer

## The microscopic Hamiltonian

Use six bulk levels \(0,1,A,B,X_A,X_B\) and two wall levels \(P,Q\).
The following real transitions and their Hermitian adjoints act on every
nearest-neighbour bond. Set \(\sigma_A(b)=(-1)^b,\ \sigma_B(b)=1\).

| Input | Output | Amplitude |
|---|---|---:|
| \(s\,b\) | \(b\,s\) | \(-w\sigma_s(b)\) |
| \(X_s\,b\) | \(b\,X_s\) | \(-\sigma_s(b)\) |
| \(P\,s\) | \(P\,X_s\) | \(-1\) |
| \(A\,1\) | \(B\,0\) | \(g\) |
| \(0\,P\) | \(X_A\,Q\) | \(\sqrt{\lambda U}\) |
| \(X_B\,P\) | \(0\,Q\) | \(-\sqrt{\lambda U}\) |
| \(P\,0\) | \(Q\,A\) | \(\sqrt{\lambda U}\) |
| \(P\,B\) | \(Q\,0\) | \(\sqrt{\lambda U}\) |

Here \(s=A,B\) and \(b=0,1\). The on-site energies in the displayed
alphabet order are \(0,-e\lambda^2g^2,a,a,a+D,a+D,2\lambda,U+2\lambda\),
with \(a=4,\ 0<w\le1/2,\ D\ge1\). Assign half an on-site term to each
incident bond. Every coefficient is a property of the repeated physical
bond. Wall positions are exact local integrals because every transition
preserves the bulk or wall status of each site. The additive charges are
\(0,2,-1,1,-1,1,0,1\). For a target \(n\), take the sector with one
wall per \(n+3\) physical sites. Every interval between walls contains
\(n+2\) bulk sites. Work on rings with at least three complete cells.
[Literal bond](bond.py)

## Eliminating the wall and fixing the two endpoints

For clarity one may use a single parameter \(t>0\) with
\[
g=t,\qquad \lambda=t^5,\qquad U=t^{-30}.
\]
The leading nonscalar code coefficient has size \(t^{12}=\lambda^2g^2\).
The statements about error orders below are on each fixed finite cluster
or compatible finite ring. Its size can enter the error constant. The
coefficient of the leading local interaction will be the same at every
junction and at every such ring size.

For a wall with two bulk neighbours let \(C=L\otimes I+I\otimes R\)
act on those neighbours when \(P\) changes to \(Q\), where
\[
L=|X_A\rangle\langle0|-|0\rangle\langle X_B|,\qquad
R=|A\rangle\langle0|+|0\rangle\langle B|.
\]
Eliminating the \(Q\)'s gives \(-\lambda\sum C^\dagger C\) on the
all-\(P\) sector, in addition to its original Hamiltonian. Two wall
flips that return to this sector must use the same wall. To bound the
error, take the Schur complement against \(U N_Q\), whose inverse on
its excited space has norm at most \(1/U\). The remaining diagonal
blocks there have norm \(O(1+\sqrt{\lambda U})\) on a fixed ring.
The resolvent identity, at bounded spectral parameter, bounds the error
by \(O(\lambda/U+\lambda^{3/2}/\sqrt U)=o(t^{12})\). This bound also
covers motion of an emitted carrier before the wall returns to \(P\).
All controls are finite at every positive \(t\).

On the subspace with no carriers the diagonal part of \(-C^\dagger C\)
is minus the number of zeros on the two flanks. With the \(2\lambda\)
wall energy, the order-\(\lambda\) energy counts occupied endpoints.
The minimizing code in the prescribed sector has bulk word
\(0\,b_0\cdots b_{n-1}\,0\) in every cell. Its other endpoint sectors
cost at least \(\lambda\) to this order. At a junction flanked by
two zero endpoints the full wall operator acts as
\[
-C^\dagger C|0,0\rangle
=-2|0,0\rangle-|X_A,B\rangle+|X_B,A\rangle .
\]
The two charged channels have equal magnitude. This equation also
accounts for the same-side returns and fixes their relative phase.

At zero port the ordinary walks, switch and conversion preserve the
number of carriers. Every nonzero-carrier sector has a gap of order one
above the data vacuum. For each carrier the absolute off-diagonal
row sum is at most \(2+1+|g|\), against a diagonal of at least four.
The bound permits multiple carriers in any interval. Eliminating
these sectors to second order in \(\lambda\) has error \(O(\lambda^3)\).
The mixing between different endpoint sectors in the resulting vacuum
Hamiltonian is at most \(O(\lambda^2)\), since its first-order term
is diagonal. The additional error in restricting to the zero endpoints
is \(O((\lambda^2)^2/\lambda)=O(\lambda^3)\). Both errors are
\(o(t^{12})\). The physical field acts as \(-e\lambda^2g^2\) per
occupied interior bit. Its virtual corrections are higher order.

## The quadratic coefficient on the entire code

One pair source creates one carrier in each of the two adjacent cells.
To return to the vacuum with a second port requires the same two cells
and hence the same wall. The remaining matrix elements of
\(-C^\dagger C\) on already occupied carrier states first enter at
higher port order. On an active cell the head exchanges with successive
data, preserving their relative order at \(g=0\). After creation there
are \(n+1\) ordered data and \(m=n+2\) possible positions for the head.
If \(j\) data precede an \(A\) or \(X_A\) head, multiply its basis
state by \((-1)^{\sum_{r<j} b_r}\). This removes the signs from all
walks and preserves the left switch. In either species the scalar tree
\(h\) has vertices \(D_0,\ldots,D_{m-1},X_0,\ldots,X_{m-1}\).
The two chains have diagonals \(a,a+D\) and hoppings \(-w,-1\);
the switch connects \(D_0\) and \(X_0\) with amplitude \(-1\).
Conversion at \(D_j\) acts on the datum immediately to the right,
when it exists.

On the left cell the source consumes the **right** zero and leaves
ordered data \((0,b_0,\ldots,b_{n-1})\). On the right it consumes
the **left** zero and leaves \((b_0,\ldots,b_{n-1},0)\).
Thus interior orbital \(i\) converts at \(D_{i+1}\) in the left cell,
and at \(D_i\) in the right. This one-site offset persists for every
cell length.

Write \(R_2=(h\otimes I+I\otimes h)^{-1}\),
\(x=R_2|X_{m-1},D_0\rangle\), and \(\Pi_j=|D_j\rangle\langle D_j|\).
Set \(u_i=(\Pi_{i+1}\otimes I)x,\ v_i=(I\otimes\Pi_i)x\).
The coefficient of \(\lambda^2g^0\) is scalar, and that of
\(\lambda^2g^1\) vanishes because one flip cannot connect two opposite
species pairs. At \(\lambda^2g^2\), up to a scalar, the answer is
\[
T_{ij}=-2 u_i^{\mathsf T}R_2v_j,\qquad
H_n(k)=e^{ik}T+e^{-ik}T^{\mathsf T}-e I .
\]

To see the Fock-space signs, in the gauged basis \(A\to B\) is the
annihilator \(c_j\) on the ordered data, with its usual prefix sign.
The reverse is \(c_j^\dagger\). The left \(X_A\) source additionally
carries the full parity of the left cell. For two flips in one cell,
the two source orientations have the same squared amplitude and give
the two complementary orderings \(c_i^\dagger c_j\) and
\(c_i c_j^\dagger\) with a real symmetric kernel. Their sum is scalar
by the anticommutation relations. For one flip on each cell the source
parity gives exactly the Jordan–Wigner string between the cells. The
relative minus sign of the two sources and the two insertion orders
give the displayed \(T\). Projecting the extra unconsumed endpoint bits
onto zero removes their intercell matrix elements. These operations
hold on all occupations. Periodic Jordan–Wigner boundary conditions
can depend on total parity and give the same Bloch symbol in the bulk.
The omitted conversion orders are \(O(\lambda^2 |g|^3)\) by a gapped
resolvent expansion. [Independent word calculation](check_words.py)

## Two finite choices of carrier parameters

Let \(A=aI-w\,\mathrm{Adj}(P_m)\) on the data chain, and let \(f_r(s)\)
be the convolution in time of the heat-kernel entries from 0 to \(r\)
and back. Put \(\Gamma_{rs}=\int_0^\infty f_r(t)f_s(t)\,dt\).
For fixed \(n,w\),
\[
\lim_{D\to\infty}(-D^{2m}T_{ij})=\Gamma_{i+1,j}.
\]
Indeed the two possible time orderings for one insertion on each leg
fill the product of the two insertion intervals at fixed total time.
This expresses \(-T\) as an integral of the two return convolutions
at the source endpoints. Their Laplace transforms are squared
one-particle resolvent entries. Eliminating the express chain gives
\[
G_{X_{m-1},D_r}(z)=G_{D_0,D_r}(z)/\det(z+C_D),\quad
C_D=(a+D)I-\mathrm{Adj}(P_m).
\]
The numerator follows from the unique path of unit express and switch
hops. At \(z=i\omega\), \(D^m/\det(i\omega+C_D)\) is uniformly
bounded and tends to one. The low block tends to \((i\omega+A)^{-1}\)
by the Schur complement. All these low resolvent entries are bounded
by \(C/(1+|\omega|)\), using the uniform positive gap of \(h\).
Parseval and dominated convergence yield the limit.
[Matched-rail derivation](../markerless_all_n_20261118/DERIVATION.md)

The unique shortest path to data position \(r\) has \(r\) hops.
Expanding the finite heat kernel at small \(w\) gives the leading loop
\(w^{2r}e^{-at}t^{2r+1}/(2r+1)!\). Termwise integration is valid in
a fixed small disk in \(w\), by the exponential bound for the heat
kernel and its derivatives. With \(E_{ii}=(w/(2a))^{2i}\),
\[
\big[\Gamma_{i+1,j}\big]_{ij}
=\frac{w^2}{(2a)^5}\,E(K+O_n(w^2))E,\qquad
K_{ij}=\frac{(2i+2j+4)!}{(2i+3)!(2j+1)!}.
\]
First choose a sufficiently small **finite** \(w\) for this limiting
form. Then choose a sufficiently large **finite** \(D\) to achieve the
same strict minor and inertia inequalities for the physical transfer.
The proof of these inequalities and the choice of a regular uniform
field \(e\) are in the [signature theorem](shift/SIGNATURE.md).
All choices depend only on \(n\). They may be searched with exact
rational tests since every finite carrier matrix is rational at rational
controls and the required inequalities are open.
