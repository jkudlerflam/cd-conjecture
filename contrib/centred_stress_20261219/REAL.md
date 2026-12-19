# A real basis for every momentum block

**[Proved.]** For the [four-term qubit ring](RING.md)
the two energy columns and [four current probes](CURRENTS.md)
admit a common real representation at **each** momentum.
An additional antiunitary relates different momenta on
even rings. Together these reduce the cost of the full
sector search and give exact checks on inverse moments.

## Reflection and complex conjugation

Use bit one for down spin, $T:j\mapsto j+1$, reflection
$P:j\mapsto-j$, conjugation $K$ in the bit basis and
$U=\bigotimes_j\operatorname{diag}(1,i)$. Set
$\Theta=PUK$. The one-site action of $UK$ exchanges $X,Y$
and fixes $Z$. Reflection reverses the orientation of
each $XY,YX$ contribution, undoing that exchange, and
negates its centre, undoing conjugation of the Fourier
phase. The same holds for the oriented differences
$D_{jk}$, the symmetric $K_{jk}$ and every diagonal term
at its own centre. The incident-bond averages supply only
a real cosine factor. Thus $\Theta$ fixes the Hamiltonian
and each signed mode of each column. Since
$\Theta T\Theta^{-1}=T^{-1}$ and $\Theta$ is antilinear,
it preserves the translation eigenvalue.

In the [orbit convention](../d2_xy_yx_chirality_imps_20261118/scripts/ring/ring_ed.py)
let $x_i$ have period $p_i$ and $N_i$ down spins. In the
block with $k=2\pi m/L$ include $i$ if $e^{ikp_i}=1$, with
$$
 |i;m\rangle=p_i^{-1/2}\sum_{s=0}^{p_i-1}
                       e^{-iks}T^s |x_i\rangle .
$$
If $Px_i=T^a x_j$, changing summation variable to
$a-s$ gives $\Theta |i;m\rangle=d_i |j;m\rangle$
with $d_i=i^{N_i}e^{ika}$. Here the $i$ in the power
denotes the imaginary unit. Since $\Theta^2=1$,
the partner phase is the same. For fixed orbits take
$\sqrt{d_i}|i;m\rangle$. For a pair use the columns
$$
 \sqrt{d_i/2}\,(|i;m\rangle+|j;m\rangle),\qquad
 i\sqrt{d_i/2}\,(|i;m\rangle-|j;m\rangle)
$$
with one choice of square root. These orthonormal
vectors are fixed by $\Theta$. Consequently all the
stated rectangular maps between such bases are real,
as are inverse responses with a real ground vector.
The calculation checks the discarded imaginary parts
before any real solve. It requires a simple minimum
within each minimizing block.

## Staggered conjugation

For even $L$, $\Xi=(\prod_{j\ {\rm odd}}Z_j)K$ fixes
$H$ too. The two-spin terms containing one $Y$ pick up
two minus signs. Translating the odd sublattice exchanges
it with its complement, so
$T\Xi T^{-1}=(\prod_j Z_j)\Xi$. In parity $(-1)^p$
this sends $m$ to $\bar m=pL/2-m\bmod L$. This identity
halves the search up to fixed points. Solve again in
**every** minimizing block for the response.

For $B,n,D_1,K_1,D_2$ in this order the Fourier columns
transform to the opposite modes with signs
$S=\operatorname{diag}(1,1,1,-1,-1)$. In particular
the sign of $D_2$ comes from the single $Y$ while the
two endpoints have the same sublattice. For a simple
ground in its block the phases of the two ground
vectors cancel out of the Gram matrices. Hence
$$
 G_{p,\bar m}(-n)=S\,\overline{G_{p,m}(n)}\, S .
$$
This gives another check and forces the sign- and
ground-averaged Gram matrix to have two real blocks.
The identity does not interchange projecting and averaging.

## Implementation

**[Numerical.]** The [real solver](ring_real.py)
reuses the orbit and Fourier source constructions from
the complex run. It diagonalizes or deflates the lowest
part of each target and solves all five columns by real
conjugate gradients on the complement when necessary.
Residuals use the full target Hamiltonian. The stress
cutoffs and norms are as in the [original run](RING.md).
Ground blocks, signed modes and both fields are retained
in separate rows.

Run `python3 real_test.py` here with NumPy and SciPy
or supply `--files DIR` containing fresh real outputs
for all even lengths 8 through 20. The [test](real_test.py)
checks unitarity, the full block intertwiner and both
partner spectra in every block at 8, 10 and 12, and
compares ground labels, energies, available windows,
counts and all responses with the complex calculation
through 20 at both fields. Tolerances for response
comparisons are $10^{-7}$ absolute and relative.
See [output](real_test.txt). The comparison omits the
edge of the deflation space and checks inverse residuals
separately. An example for six workers is the
[24-site recipe](real_24.job.json).

Codex GPT-6, 2026-12-19. No independent review.
