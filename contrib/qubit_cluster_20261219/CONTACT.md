# Sharp lower estimate for the energy of a fixed number of particles

**[Proved.]** In the [symmetric gas](README.md) approach
the [threshold $u_c$](THRESHOLD.md) from below, writing
$u=u_c-\delta$, $\delta\downarrow0$. Keep $N\ge2$ fixed.
Use $h=u_c-4$ and $r$ of the threshold proof and set
$$
 d_1=(1-r^2)/2,\qquad d_j=(1-r)(1+r^2)r^{j-2}/2\quad(j\ge2),
 \qquad b=\sum_{j\ge1}d_j^2=d_1^2+{d_2^2\over1-r^2}.
$$
Then on the infinite line
$$
 \liminf_{\delta\downarrow0}{E_N-N E_1\over\delta^2}
     \ \ge\ -{b^2\over h}{N(N^2-1)\over3}.                       \tag{5}
$$
Here $E_1=2-2u$ and $b^2/h\simeq0.152633$.
We derive the estimate directly from the lattice.

## Removing the boundary layer of a single interval

Use the alternating sign gauge of [(4)](THRESHOLD.md)
on every particle. On an insertion interval $1,\ldots,n$
write $f_0=f_{n+1}=0$, $q_j=f_j-f_{j-1}$ and $m=n+1$.
Use the positive Neumann matrix $P_m$ with form
$$
             h\sum_{j=1}^m|q_j|^2+\sum_{j=1}^{m-1}|q_{j+1}-q_j|^2 .
$$
Then the critical form of (4) is
$$
       M=\langle q,P_m q\rangle-(|f_2|^2+|f_{n-1}|^2)/3 ,
$$
using zero for missing entries. Indeed the second term
of the Neumann form is $\|D_n f\|^2$. On the half-line
the positive sequence $d$ above satisfies
$$
       \sum d_j=1,\quad P_\infty d=(h/2)(e_1+e_2),\quad
       \omega_2=3h/2,\qquad \omega_j=\sum_{l=1}^j d_l .         \tag{6}
$$
These follow from the recurrence and the cubic for $r$.

Put $A=f_2/\omega_2$, $B=f_{n-1}/\omega_2$, $U=|A|^2+|B|^2$,
and
$$
    z=q-A d+B R d,\qquad c_j=(f_j+f_{j-1})/2 .
$$
Here $d$ in a finite interval is truncated to the first
$m$ entries and $R$ reverses them. On an infinite end
use the single profile at the finite end, with the
other amplitude zero. In increasing particle coordinates
a right profile carries the opposite sign from a left
profile. The basic estimates are
$$
\begin{aligned}
 M&\ge c_0(\|z\|^2+r^m U),\\
 \|q\|^2 &= bU+O(M+\sqrt{MU}),\\
 2\operatorname{Re}\langle c,z\rangle
       &= |B|^2-|A|^2+O(\sqrt{MU}).                             \tag{7}
\end{aligned}
$$
For long intervals there are sharper comparisons
$$
 \begin{aligned}
 M&\ge (h-C m r^m)\|z\|^2+c_1 r^m U,\\
 |M-\langle z,P_m z\rangle|&\le C r^m(U+\|z\|^2).
 \end{aligned}                                                  \tag{8}
$$
On infinite ends the exponential errors are zero.

## Proof of the interval estimates

For $m\ge4$ put $\eta=d_m-d_{m+1}>0$ and
$\chi=(h/2)(d_{m-1}+d_m)+\eta d_1$. The truncated
equation is $P_m d=(h/2)(e_1+e_2)-\eta e_m$.
Use $q_1+q_2=\omega_2 A$ and
$q_m+q_{m-1}=-\omega_2 B$. Expansion gives exactly
$$
 M=\langle z,P_m z\rangle
   -2\eta\operatorname{Re}(\bar A z_m-\bar B z_1)
   +(\chi-\eta d_m)U-\chi|A-B|^2 .                             \tag{9}
$$
Since $\sum q_j=0$, one has
$|A-B|^2\le m\|z\|^2/\omega_m^2$.
Both $\chi,\eta$ are comparable to $r^m$ with positive
constants. Absorb the mixed term by half of $\chi U$
plus $C r^m\|z\|^2$. This proves (8) at large $m$,
and strict positivity of (4) supplies the first part
of (7) for the finitely many shorter lengths. On a
half-line the same expansion using (6) gives
$M=\langle z,P_\infty z\rangle$ in coordinates from
the finite end.

For the second line of (7) expand the squared norm
of $q$. Overlap of the two profiles and truncation
errors cost $O(m r^m U)=O(\sqrt{MU})$. For the last
line telescope $2\operatorname{Re}\langle c,q\rangle=0$.
Starting from the left,
$$
        f_j=A\omega_j-B\sum_{k=1}^j d_{m+1-k}+\sum_{k=1}^j z_k .
$$
The reflected term when summed against $d_j$ costs
$C m r^m\sqrt U=O(\sqrt M)$ and the last costs
$C\|z\|$ by summability of $\sqrt j\,d_j$.
Since $\sum d_j(\omega_j+\omega_{j-1})=1$ by
telescoping, $2\langle d,c\rangle=A+O(\sqrt M)$.
The reversed formula is $2\langle Rd,c\rangle=B+O(\sqrt M)$.
The same argument works at one end on a half-line.
These identities prove (7).
## Reassembling the ordered particles

Apply (7) on every insertion interval of every tagged
particle $i$ in a normalized finitely supported wavefunction
on $x_1<\cdots<x_N$ with gaps at least two. Write
$\mathcal M,\mathcal U$ for the sums of $M,U$ and
$\mathcal D$ for the sum of $\|q\|^2$. The total form
above $NE_1$ is exactly $\mathcal M-\delta\mathcal D$.
For a given $i$ the interval squared norms of $f$ sum
to one, so $\mathcal U\le C_N$ and the sum of $\|c\|^2$
for this $i$ is at most one.

Use $\theta_i=N+1-2i$. The sum of $|B|^2$ for particle
$i$ equals the sum of $|A|^2$ for $i+1$, since each
counts configurations with the same gap three divided
by $\omega_2^2$. Hence
$$
 \mathcal U=\sum_i\theta_i\sum_{\text{intervals of }i}
                                (|B|^2-|A|^2).
$$
Equations (7) give $\mathcal U\le C_N\sqrt{\mathcal M}$
and $\mathcal D=b\mathcal U+
O(\mathcal M+\sqrt{\mathcal M\mathcal U})$ by Cauchy-Schwarz.
For energies at most $NE_1$ we therefore have
$\mathcal M=O_N(\delta^2)$ and $\mathcal U=O_N(\delta)$.
It suffices to lower bound these energies.

Fix $\epsilon>0$ small. The short intervals up to
any fixed length contribute $O_{N,\epsilon}(\delta^2)$
to the weighted sum for $\mathcal U$, by strict positivity.
On longer intervals take a cutoff large enough that
$M\ge(h-\epsilon)\|z\|^2$ from (8). Use the last line
of (7) on this part and apply Cauchy-Schwarz. This gives
$$
 \mathcal U\le
    2\left(\sum_i\theta_i^2\right)^{1/2}
        \sqrt{\mathcal M/(h-\epsilon)}
       +O_{N,\epsilon}(\delta^{3/2}).
$$
Complete the square in $\sqrt{\mathcal M}$ and then
send $\epsilon$ to zero. Since
$\sum_i\theta_i^2=N(N^2-1)/3$, this proves (5)
by density.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
Run `python3 contact.py` here with NumPy and SciPy
in under a second. The [numerical check](contact.py)
compares (9) on 990 complex vectors and the proposed
coefficient to the full pair solution. [Output](contact.txt).
