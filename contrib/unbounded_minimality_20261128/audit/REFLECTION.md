# Reflection-positive hopping: the exact obstruction and a field escape

2026-11-28. **[Proved; independently derived by the auditor and
`/root/restricted_obstructions`.]** The field counterexample was proposed
by `/root/alternate_routes` and independently verified by the other two
agents. The results are algebraic statements about logical free symbols.
No claim that the chosen matrices arise from the literal seven-state
carrier is made.

## Zero-field rank criterion

Let J be an n-dimensional Hermitian involution, with + and − eigenspace
dimensions p and q. Let S be positive definite Hermitian, T=JS, and

    h(k)=T exp(ik)+T† exp(−ik).

In a J-parity basis write

    J=diag(I_p,−I_q),        S=[[A,B],[B†,C]],
    h(k)/2=[[A cos k, i B sin k],
            [−i B† sin k, −C cos k]].

Both A and C are positive definite. If x=cos k is nonzero, the Schur
complement of xA is

    −x C−(sin²k/x) B†A⁻¹B
      =−(1/x)[x² C+sin²k B†A⁻¹B].

The bracket is positive definite, so h(k) is invertible. At
k=±π/2 its kernel is exactly

    ker B† ⊕ ker B,
    m=dim ker h=n−2 rank B.

The derivative restricted to this kernel is the direct sum of
`∓2 A|ker B†` and `±2 C|ker B`. Both restrictions are definite, so
every zero branch is linear with nonzero velocity. The two momenta have
opposite slope lists. Standard complex free-fermion counting therefore
gives total nonchiral `c=m`. This conclusion includes multiplicities:
coincident roots at one momentum still count as distinct linear modes.

For the ordinary flavour reversal, `{p,q}={ceil(n/2),floor(n/2)}`.
Consequently c=n mod 2 holds **if and only if**
`rank B=min(p,q)`. Positivity of S does not imply that rank hypothesis.
For example S=2I+J is positive definite and commutes with J, so B=0
and c=n. This is an exact counterexample to inferring the parity bound
from reflection positivity alone.

The linear zero-field n=2 counterexample used in discussion is

    J=[[0,1],[1,0]], S=[[2,1],[1,2]], T=[[1,2],[2,1]].

T has eigenvalues 3 and −1. At zero field there are two linear branches
at each of ±π/2. Adding the identity field gives eigenvalues
`1+6 cos k` and `1−2 cos k`, hence four distinct simple roots.

## A robust field escape with noncommuting S and J

The previous example is not needed to rely on B=0. Choose instead

    J=[[0,1],[1,0]], S=[[2,1],[1,1]], T=[[1,1],[2,1]],
    h_f(k)=f I+T exp(ik)+Tᵀ exp(−ik).

S has eigenvalues `(3±sqrt(5))/2>0` and does not commute with J.
Thus B has maximal rank and the zero-field model is gapped. Direct
diagonalization, with x=cos k, gives

    E±(k)=f+2x ± sqrt(1+8x²),
    det h_f=f²−1+4fx−4x².

For every `1/sqrt(2)<f<1`, both

    x±=(f±sqrt(2f²−1))/2

are distinct and lie strictly in (0,1). Each gives two momenta, so there
are four simple Fermi points. The nonzero determinant derivative with
respect to x is `∓4sqrt(2f²−1)`, and sin k is nonzero there. The other
eigenvalue is positive, so the zero eigenvalue has nonzero slope.
There are two positive and two negative slopes and total free c=2.
The result persists in a neighborhood of each interior (S,f), by
continuity of isolated simple roots. At f=4/5 the two cosines are
`(4±sqrt(7))/10`.

The reflection-positive seven-state scan therefore cannot be extended
to a no-go using only Gram positivity and an allowed uniform field.
Its carrier may impose further constraints on S and the onsite block;
those must be derived from the literal rules. The candidate above retains
opposite-pair momentum resonances, so it also does not pass a strict
all-pair-sum certificate. Exact free criticality does not require that
sufficient interacting-stability certificate.

## Relation to the existing seven-state record

The original README labels its zero-field n=2,3 failures as numerical
and explicitly disclaims a no-go. Its referee already notes that a field
opens two roots at the tested n=2 point. The theorem here sharpens the
missing algebraic hypothesis and supplies a four-root counterexample
outside the currently characterized microscopic Gram image. It does not
contradict the saved numerical outputs, establish a literal d=7 member,
or establish an arbitrary-n interacting CFT.
