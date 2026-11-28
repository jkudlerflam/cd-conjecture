# The precise reflection obstruction, and an open counterexample

2026-11-28. **[Proved; checked by communicating agents.]** The algebra
below concerns a logical, number-conserving, nearest-neighbour symbol
with `n` orbitals. It does not prove that a particular microscopic
alphabet realizes the chosen matrices. The full zero-field rank formula
was derived independently by this researcher and the dedicated auditor.
The noncommuting field example was supplied by researcher 2 and checked
independently here.

Let `J=J^dagger=J^{-1}` be a reflection and `S=S^dagger>0`. Consider

\[
T=JS,\qquad h_f(k)=fI+T e^{ik}+T^\dagger e^{-ik}.
\tag{1}
\]

The phrase “reflection times a positive Gram matrix” by itself does
**not** imply that at most `n mod 2` flavours can be gapless, nor that
a uniform field cannot yield `n` gapless complex modes.

## Exact zero-field statement

Choose a constant orbital basis with

\[
J=\begin{pmatrix}I_p&0\\0&-I_m\end{pmatrix},\qquad
S=\begin{pmatrix}A&B\\B^\dagger&C\end{pmatrix}>0,
\qquad p+m=n.
\]

Then

\[
\frac{h_0(k)}2=
\begin{pmatrix}
A\cos k&iB\sin k\\
-iB^\dagger\sin k&-C\cos k
\end{pmatrix}.
\tag{2}
\]

If one parity is absent, `h_0=+/-2S cos k` directly gives `c=n`.
Otherwise, if `cos k != 0`, the Schur complement of the upper block is

\[
-\frac{1}{\cos k}
\left(C\cos^2 k+B^\dagger A^{-1}B\sin^2 k\right),
\]

which is invertible because `C>0`. Consequently the only possible
zero momenta are `k=+/-pi/2`. At either such point the kernel is

\[
\ker B^\dagger\oplus\ker B,
\qquad
M=\dim\ker h_0=n-2\operatorname{rank}B.
\tag{3}
\]

The derivative restricted to this kernel is a direct sum of a
negative and a positive definite compression of `2A,2C`, with signs
reversed at the other Fermi momentum. Thus all `M` branches are
linear and the exact free central charge is

\[
\boxed{c=M=n-2\operatorname{rank}B.}
\tag{4}
\]

For reversal of `n` flavours, `p=ceil(n/2)`, `m=floor(n/2)`. The
often-quoted result `c=n mod 2` therefore requires the **additional**
hypothesis `rank B=m`. Positivity of `S` does not imply this rank.
If `S` commutes with `J`, then `B=0` and the zero-field result is
instead `c=n`, with coincident but linear crossings.

## A robust two-orbital field counterexample

Take exact rational matrices

\[
J=\begin{pmatrix}0&1\\1&0\end{pmatrix},\quad
S=\begin{pmatrix}2&1\\1&1\end{pmatrix}>0,\quad
T=JS=\begin{pmatrix}1&1\\2&1\end{pmatrix}.
\tag{5}
\]

Here `det S=1`, `tr S=3`, and `[J,S] != 0`. In the reflection
parity basis `B=1/2`, so `(4)` correctly predicts a zero-field gap.
At nonzero scalar field, however, put `x=cos k`. Direct calculation
gives

\[
\det h_f(k)=f^2-1+4fx-4x^2,
\qquad
x_\pm=\frac{f\pm\sqrt{2f^2-1}}2.
\tag{6}
\]

For the entire interval

\[
\frac{1}{\sqrt2}<f<1,
\tag{7}
\]

both roots are distinct and lie strictly in `(0,1)`. Each gives
two distinct momenta `+/-acos x_+`, `+/-acos x_-`.
At those roots the other eigenvalue is the trace `2f+4x>0`, and

\[
\frac{d}{dk}\det h_f(k)=-(4f-8x)\sin k\ne0.
\]

All four Fermi crossings are simple. The lower eigenband has two
Fermi pockets; two physical orbitals need not mean one Fermi sea
per eigenband. The free theory has `c=2` throughout `(7)`.

For the rational point `f=4/5`, the roots are

\[
x_\pm=\frac25\pm\frac{\sqrt7}{10}
       =0.1354248688\ldots,\;0.6645751311\ldots.
\tag{8}
\]

Its least absolute Fermi velocity is approximately `0.3714086630`;
all roots are separated and bounded away from extrema. Therefore
small perturbations of the entries of `S` and of `f` preserve all
four roots and `S>0`. This is an open example, not a special
commuting-matrix coincidence. The entries of `T` are `1,2` and the
field is `4/5`; no severe hierarchy is required for this **logical**
counterexample. This observation is not a term-count or coefficient
simplicity claim about the seven-state microscopic Hamiltonian.

## The same algebra can have `c=n` for every `n`

In the `J`-eigenbasis take `S=diag(s_1,...,s_n)` with distinct
`1<s_j<2`, and set `f=1`. Each eigenband is

\[
1+2\eta_j s_j\cos k,\qquad \eta_j\in\{+1,-1\}.
\]

There are exactly `2n` distinct simple Fermi momenta: magnitudes
are distinct within each reflection parity and cosine signs
separate opposite parities. The free charge is `c=n`. For each
fixed `n`, sufficiently small generic off-parity entries in `S`
preserve positivity and all the simple roots, while making `B`
full rank. Thus even the full-rank zero-field obstruction supplies
no smaller-than-`n` bound once a suitable field is allowed.

This is a family with `n` logical orbitals, not fixed microscopic
dimension. If these orbitals were fundamental unconstrained fermions,
their physical on-site Fock dimension would be `2^n`. No smaller-d
construction is claimed by writing these matrices.

## Consequence for the actual seven-state audit

The original [seven-letter calculation](../../markerless_d9_d10/README.md)
tests a specific carrier-generated matrix at `n=2,3`, and its referee
also tested a uniform field. Those finite failures remain valid.
The present matrices have not been shown to lie in that carrier's
realizable Gram family. To extend its failure to a theorem one must
prove the necessary off-parity rank at zero field and then constrain
the available field-dependent pockets using additional properties of
the actual kernels. A failure to produce a positive Hermitian hopping
certificate is also not a physical instability theorem.

These facts leave the architectural compression problem open. A failed
seven-state scan is not evidence sufficient to exclude every `d<=8`
Hamiltonian, and even this exact reflection class admits all `n` free
modes at the level of abstract symbols.
