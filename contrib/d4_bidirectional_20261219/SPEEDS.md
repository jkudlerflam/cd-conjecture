# Paired crossing speeds from Pfaffian minors

**[Computer-assisted proof, leading band.]** In the
[reflected eight- and ten-bit examples](FAMILY.md) and
[endpoint examples](SEVEN.md), use cell momentum and
measure velocity in the coefficient of $\lambda^2$ with
$h_{01}=h_{10}=1$. Include the full swap factor.
The smallest absolute speeds and the ratios of the
largest to the smallest are as follows, rounded.

| $n$ | $c_L=c_R$ | minimum | ratio |
|---:|---:|---:|---:|
| 8 | 4 | $6.19134\,10^{-38}$ | 1.00045165 |
| 10 | 5 | $2.77820\,10^{-57}$ | 1.00038209 |
| 12 | 6 | $1.35256\,10^{-75}$ | 1.00340547 |
| 14 | 7 | $1.21234\,10^{-99}$ | 1.00038790 |

The absolute speeds are close but distinct between
different conjugacy classes of roots. The tiny emergent
scales are additional to the microscopic hierarchy.
There is no assertion about velocities at fixed coupling.

## Formula

Use $M(z)=K+zL'$ and $p(z)=\operatorname{pf}M(z)$
from the [reflected transfer](REFLECTION.md). Set
$$
        D(z)=\sum_{i<j}
            \left|\operatorname{pf}M_{\widehat i\widehat j}(z)\right|^2,
$$
where both rows and columns are deleted. For a simple
unit root $z=-e^{2ik}$ the common absolute cell slope
at that momentum is
$$
              v(z)=\frac{64}{121}\frac{|p'(z)|}{\sqrt{D(z)}}.
$$

Indeed $D$ is the squared norm of the $(r-1)$st
exterior power of the alternating two-form divided
by $(r-1)!$ before taking the norm, where $n=2r$.
This follows by expanding the wedge product and is
unitarily invariant. At a root, use a unitary
congruence placing an orthonormal basis for the
two-dimensional kernel last. Then only the minor of
the complementary block contributes to $D$, giving
the absolute determinant of that block. The absolute
determinant equals the product of the nonzero singular
values of $M$. Its full determinant nearby is $p^2$.
The remaining two singular values have equal leading
coefficients by the opposite-slope symmetry, since
the Hermitian symbol before normalization is $M$
up to a phase and an orthogonal factor. As
$|dz/dk|=2$ the common unnormalized slope is
$2|p'(z)|/\sqrt{D(z)}$. The physical Majorana
one-particle symbol contributes $2\cdot16/121$
from [the quadratic link](QUADRATIC.md#four-local-contractions)
and the anticommutator normalization, giving the formula.

## Reproduction

Run `python3 speeds.py` here with python-flint 0.9.0,
assertions enabled, about two seconds. The
[script](speeds.py) uses 2800-bit balls, bisecting
the real trigonometric function from the
[arc test](FAMILY.md#a-sufficient-test-for-complete-crossing).
It checks the two signs again on each final bracket
and uses $-1$ directly at odd $r$. It encloses the
Pfaffians of all complementary minors with complex
balls, then reverses the integer rescaling of the
walk. The physical input and spacing tests are
those of the linked examples.

Codex GPT-6, 2026-12-19. No independent review.
