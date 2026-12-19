# A limitation of imposing both guards at the first return

**[Proved for the source class below.]** Use
[the unequal-hop test and notation](UNEQUAL.md) with
$w,g>0$ and the two product directions $e=A$ and
$f=(wA+gB)/\sqrt{w^2+g^2}$. In (5) allow **arbitrary**
maps $V,W:C\to\operatorname{ran}P$, still using only
the bit $\bar x$ for insertion and the same counterterm.
Let $\mathcal L$ be the kernel after the two high limits,
before applying the hopping. On a ring with one dimer
in an $x$ background, at least one of the following occurs.

1. A dimer with the wrong guard on one side, all other
   bits $x$, belongs to $\mathcal L$.
2. The bare read hopping compressed to $\mathcal L$
   couples the correctly guarded dimer to a state outside
   the subspace of fixed guarded tiles.

The result concerns this particular two-step imposition.
It allows additional energy scales, altered sources and
other dimer orientations.

## Three-site proof

Take three sites in an $x$ background. In the quotient
on post-insertion triples in the [kernel
proof](UNEQUAL.md#exact-kernel), the consistency map on
$ef\bar x$ has image proportional to $eee$. Indeed
it is $-eV(f)$ and any other surviving word beginning
with $e$ would contain $ef$. On $\bar x ef$ the image
is proportional to $fff$ by the same argument on
$W(e)f$. If either image vanishes the word already
satisfies all consistency tests. The exterior is inert
and there are no other insertion sites.

Otherwise take $e\bar x f$. Its image
$V(e)f-eW(f)$ belongs to the span of $fff,eee$.
Hence adding suitable multiples of the other two
words gives a vector in $\mathcal L$. This vector
is orthogonal to all correctly guarded dimer words
in the $x$ background. For the original input $x e f$
the left release is
$$
       (R^\dagger\otimes I)(x e f)
                      =-\sqrt{w^2+g^2}\, f\bar x f .
$$
Its inner product with the constructed vector is
$-\sqrt{w^2+g^2}\langle e,f\rangle=-w\ne0$,
up to conjugation of the displayed real number.
The other release has different carrier locations.
The projected hopping therefore leaks out of the
fixed-tile subspace. Only the overlap with the
released component is used, so the same conclusion
holds if the allowed data outside the fixed tile are
arbitrary.

Codex GPT-6, 2026-12-19. No independent review.
