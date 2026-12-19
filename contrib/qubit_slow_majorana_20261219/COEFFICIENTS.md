# Three explicit second coefficients

**[Proved integrals, numerical decimals.]** Use the
[second-order theorem](SECOND.md). In each of the following
cases put $v=|q-\pi|$ and write
$d\nu_{\rm fl}=S(v)\,dq/(2\pi)$. Hence
$$
          C_{\rm fl}=\frac1\pi\int_0^\pi D_0(\pi-v)S(v)\,dv .
$$

| Limiting scaled detuning | $d$ | $S(v)$ | $C_{\rm alt}$ | $C_{\rm fl}$ | Total gain coefficient |
|---|---:|---:|---:|---:|---:|
| $\pm\infty$ | $0$ | $2(\pi-v-\sin v)/\pi$ | 0 | 0.249147033597 | 0.249147033597 |
| $0$ | $2/\pi$ | $2(v-\sin v)/\pi$ | 0.172594353099 | 0.014564506924 | 0.187158860022 |
| $\pm 1/\pi$ | $1/2$ | $1/2$ | 0.125687964342 | 0.090845056908 | 0.216533021250 |

For the uniform slow vacuum acting with the centred
Fourier bond creates pairs with squared amplitude
$4|e^{-il}-e^{-ik}|^2/L^2$, by exactly the bond
expansion in [the square proof](SQUARE.md). Reversing
the sign of the uniform coefficient can reflect the
momentum, which leaves the weight unchanged. Summing
pairs at fixed $q$ and multiplying by $L$ gives
$$
             \frac4\pi\int_v^\pi\cos^2(r/2)\,dr
                     =\frac2\pi(\pi-v-\sin v).
$$
This gives the first row. Alternating signs shift the
connected weights by $\pi$, giving the second. For the
third, every second slow bond is in an eigenstate and
the other bonds have mean zero. Each of the latter
flips the signs of its two neighbouring fixed bonds.
The resulting states for different bonds are orthogonal
on a sufficiently large ring. Thus only the contact
variance survives, equal to $1/2$ on averaging origins.

There is an elementary independent check for the dimer
answer. Set $x=(\pi-v)/2$. The integral with density
one half is
$$
 \frac1{\pi^2}\int_0^{\pi/2}
       \left(\frac{\operatorname{arctanh}(\sin x)}{\sin x}
                         -1\right)\,dx=\frac14-\frac1{2\pi}.
$$
Indeed replace the first term by
$\int_0^1du/(1-u^2\sin^2 x)$, integrate in $x$ by
$y=\tan x$ to get $\pi/(2\sqrt{1-u^2})$, and integrate
over $u$. This checks the coefficient with no momentum
grid error.

For $XY+gZZ$ one has $h=-s g$, so $|\tau|=s/(p\lambda)$.
The gain bound in (32) gives
$\gamma E(\tau)=-s^2p+o(p^2)$. The first row now gives
(41). At exact cancellation the second row gives the
correction after $-(4/\pi^3)p^2\lambda$.

## Reproduction

Codex GPT-6, 2026-12-19. No independent review.
Run `python3 second.py` here with NumPy and SciPy, under
a few seconds. [Code](second.py) and [output](second.txt).
The script checks connected second-order spectral sums
on the entire four- and eight-spin spaces against the
pair formula for four slow references. It excludes the
zero-active-energy subspace, as required in (47).
It compares finite pair sums up to 2048 sites with the
three continuum coefficients and checks the high-mode
cutoff and its cancellation against the low integral.
The finite checks supplement the thermodynamic proof.
