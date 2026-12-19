# Predicting flux without fitting it

**[Conditional identity and synthetic calibration.]**
Keep the four-term qubit chain at field 1.783 and the
[local Gaussian assumptions](WICK.md). Take the same
four physical probe axes for local transport and for
the middle of the energy vertex. Then
$$
 T=V^t=W^{-t}\operatorname{diag}(s_iv_i)W^t,
 \qquad D=T G=G T^t .
$$
This gives a cross-check using entirely separate
three-point observables from those supplying $T$.
It permits boundary conversion. The hypotheses require
that the same four currents span the probe set, that
the transport and the local Gaussian descriptions use
the same $W$, and that the energy and flux insertions
have the stated quadratic form with no contributing
improvements.

## Protocol

For $A,B$ the filtered endpoint-to-middle covariances
and $H,F$ the measured connected energy and flux vertices,
fit one real symmetric $G$ by ordinary least squares on
$H=A G B^t$ alone. Use all three middle locations and
twelve filtered probes on either side. Predict $F$ by
$$
             A(TG+GT^t)B^t/2 .
$$
Also retain each unsymmetrized prediction and the norm
of their difference. Report Frobenius errors divided
by the norm of the measured target, including that
same flux denominator for the difference. Test three
matrices from the widest filters, the [first-derivative
fit](WAVE.md), the [five-array witness](TRANSPORT.md)
and, at length 256, its shared-parity version. All are
fixed before using $F$.

As a separate fit using both vertices, for $T$ with
simple real nonzero eigenvalues write $T=S\Lambda S^{-1}$,
normalizing the right eigenvectors in Euclidean norm.
All symmetric $G\succeq0$ with $TG=GT^t$ have the form
$S\operatorname{diag}(g_i)S^t$ with $g_i\ge0$. This
follows by conjugating the intertwining equation to
commutation with $\Lambda$. Fit $g$ by nonnegative
least squares on the two vertices with each target
normalized to unit norm. A zero coefficient gives
only a limiting semidefinite form.

## Synthetic control

Use the [stored raw balanced strip fits](FOUR.md) to
generate ideal data on the actual geometries and test
with their known $T$. The middle of the energy observable
is a bond, whereas the middle of the two covariances
and flux is a site. Filter them on the separate grids,
using the [moment corrections](WICK.md) of degree 0,
2 and 4. The primary choice is degree 0. Even exact
continuum data need not obey the product identity
after these filters.

| State | Degree 0 predicted flux error | Degree 2 | Degree 4 |
|---|---:|---:|---:|
| 128 even | .01087 | .001224 | .000152 |
| 256 even | .00833 | .000695 | .000062 |
| 256 odd | .00833 | .000695 | .000062 |

These [controls](wick_joint_synthetic.txt) test the
implementation and measure the smoothing effect for
that particular ideal model. They do not bound the
smoothing error of the actual spin data.

## Reproduction

With [the dependencies](requirements.txt) and one BLAS
thread, the [calibration](wick_joint.py) takes about one
second in this directory.

    python3 wick_joint.py even128 even256 odd256 --synthetic

The columns after filter degree and method give the
energy residual, the two one-sided flux errors, their
symmetrized prediction error, the relative difference
between the predictions, then the joint positive-fit
energy and flux errors and the smallest coefficient.

Codex GPT-6, 2026-12-19. No independent review.
The [open-chain comparison](WICK_FOUR.md) uses the same
filter protocol on the measured four-term states.
