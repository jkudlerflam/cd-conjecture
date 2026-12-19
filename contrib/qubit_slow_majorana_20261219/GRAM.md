# A uniform Wick estimate on evolving odd sums

**[Proved.]** Use the [qubit Hamiltonian](GENERATOR.md)
in invariant thermodynamic ground states with
$p=|g|\to0$, $\lambda=\log(1/p)$ and $h=O(p^2)$.
For the gauged fields $u_j$, paired cubic $Y_l(c)$
and free evolution $\alpha$ of [(91)](CUBIC.md), put
$$
        \mathcal A_A Y=A^{-2}\int_0^A\int_0^A
                                 \alpha_{t+t'}(Y)\,dt\,dt' .
$$
For $1\le A\le\lambda$, $2\le l\le\lambda$ and
$\|c\|_2\le1$ supported within $\lambda^5$ of zero,
$$
          \|(\mathcal A_A Y_l(c))\Omega\|
                     \le C\left(A^{-1}+\lambda^{-1/4}\right).   \tag{109}
$$
The constant is independent of $l$ and the sample
size. Treating different positions separately in the
Wick error would lose powers of $A$.

## Ring and reference

Use the sign measurement and even translation
average in [(85)](SAMPLE.md) with ring size
$N\sim\lambda^8$, divisible by four, leaving
$M\sim\lambda^{12}$ for the distant block.
The slow excitation density is still $O(1/\lambda)$.
Indeed in (83) the normalized energy cross term is
$O(N^{1/4}(1+\sqrt\lambda)/\sqrt M)=O(\lambda^{-7/2})$,
sufficient in (84). The end error is smaller, the
support is still polynomial in $\lambda$, and (81)
still costs $O(\log(2+\lambda)/\lambda)$.

This occupation bound holds also relative to the
**massless** slow vacuum of the corresponding sign.
To check it, the folded projector at $\tau=h/\gamma$
differs from the zero-detuning projector in norm by
at most $C\min(1,|\tau|/|\cos k|)$ by the anticommuting
symbols following (81). Its mean squared difference
is $O(|\tau|+1/N)=O(1/\lambda)$ by counting levels.
Decompose the massless annihilation projections of
the site fields into their detuned counterparts and
the differences. Sum squared vector norms using the
CAR bound on each difference and the density bound
on the counterparts.

Let $\varphi$ be either normalized outcome after
averaging, $\omega$ its massless vacuum and $\xi$ a
vector representing $\varphi$. Each field
$U_j(t)=\alpha_t(u_j)$ on the antiperiodic ring
splits as $a_j(t)+a_j(t)^*$ in this vacuum, with
$$
                      \|a_j(t)\xi\|\le C/\sqrt\lambda .         \tag{110}
$$
Indeed in the gauge the massless generator is a
constant multiple of the generator of $\alpha$.
Thus the sum over $j$ of the squared norms is
unchanged by time evolution and equals twice the
excitation count. The state is invariant under even
translations, also in the gauge on the even algebra.
This gives the individual bound. The same conclusions
apply to all fixed translates, including large offsets.

On even observables of norm at most one supported in
$|j|\le 2\lambda^5$, the outcome mixture on the ring
and the original state differ by $O(\lambda^5/N)$
by translation invariance and the seam count as in
(85). Center the test region well inside the ring.
Use an even shift to identify the site labels.
For (109), passing to the ring is valid to this
accuracy in squared norm. In fact in each evolved
field the coefficients outside displacement
$\lambda^2$ have absolute sum smaller than any
inverse power by the exponential series of (93),
also for times $2A$. Inside, line and ring coefficients
agree to the same accuracy by the same series.
Expanding the three factors and using
$\|c\|_1=O(\lambda^{5/2})$ still gives negligible
error. The untruncated cubic sum is uniformly bounded
by odd support before evolution, hence at every time.

## Grouping the errors by position

For a scalar matrix $D_{jk}$ call $B$ a Gram bound
if $D_{jk}=(v_j,w_k)$ in some complex Hilbert space
with $\sup_j\|v_j\|\sup_k\|w_k\|\le B$.
Such bounds add under sums and multiply under
entrywise products, by rescaled direct sums and
tensor products. For any scalar matrix $K$,
$$
                       \|K\circ D\|\le B\|K\|                  \tag{111}
$$
in Euclidean operator norm. Indeed compress
$K\otimes I$ between the maps sending basis vectors
to themselves tensored with $w_k$ and $v_j$.

Let $U_j,V_k$ be products of a bounded number of
linear fields as in (110), with arbitrary fixed
offsets and times for each factor. Then
$$
             \varphi(U_j V_k)-\omega(U_j V_k)
          \quad\text{has Gram bound } C/\sqrt\lambda .           \tag{112}
$$
Here and in (112) the constants may depend on the
number of factors. To prove it, expand the first
field into its annihilator and creator. Move the
annihilator to the far right by anticommutation.
Each scalar contraction is a vacuum two-point
function, of bounded Gram bound by the vacuum
vectors or by dependence on one index alone. The
shorter expectations give the induction step,
since this is the Wick recursion for $\omega$.
In the creator error at the left endpoint, split
the word between the two groups to obtain an
inner product with first vector of the form
$U_j'{}^* a_j\xi$, of norm $O(1/\sqrt\lambda)$.
In the right endpoint error the word has order
$U'_j V_k a_j$. Interchange $U'_j$ and $V_k$,
keeping $a_j$ on the far right. Every extra term
has fewer fields and scalar CAR contractions of
bounded Gram bound. After sorting, the right
vector is of the form $U''_j a_j\xi$ and the left
one depends only on $k$. Conjugating the vector
space if necessary restores index order. This
proves the bound for that error too. A word with
one empty group uses the ordinary scalar Wick
error estimate from (110).

For real $c$, the averaged cubic is Hermitian, so
its square is half its anticommutator with itself.
Expand the anticommutator of the two odd triples
at two times by passing one triple through the
other. Each surviving term contains a scalar
cross anticommutator
$$
        K_{jk}=\{U_{j+a}(t),U_{k+b}(s)\}
$$
of **single** fields, of matrix norm at most two
because the coefficient matrices are real orthogonal
propagators with shifted rows. Sort the remaining
fields into the two groups. Extra contractions have
bounded Gram bound by the CAR. Apply (112) and
(111) with this first $K$. Summing with $c_j c_k$
costs at most $C\|c\|_2^2/\sqrt\lambda$.
Integrating against the probability averages leaves
the same bound. Thus in squared norm the outcome
and its vacuum differ by at most $C/\sqrt\lambda$
uniformly in $A$. Complex $c$ can be split into
real and imaginary parts before estimating norms.

## Free averages with a uniform offset bound

Use [the two free sectors](CUBIC.md#both-free-states)
on the antiperiodic grid instead of the integral.
The contractions obey $|C(r)|\le C/|r|$ for
$0<|r|\le N/2$ by the geometric sum. Consequently
the one-particle Wick symbol is at most
$C|\sin k|\,|\widehat c(k)|$ with constant independent
of $l$, by $|\sin(rk)|\le |r\sin k|$ and $l\ge2$.
One time integration already bounds its squared
norm by $C/A^2$ by discrete Parseval.

For three particles the two time integrations give
the bound
$$
     C|\widehat c(k_1+k_2+k_3)|^2
           \min\{1,(A(|\sin k_1|+|\sin k_2|))^{-4}\}
$$
on the squared amplitude, in the normalized grid
measures. Summing over $k_3$ costs a bounded factor
by Parseval also on a shifted grid. The fraction of
pairs with $|\sin k_1|+|\sin k_2|\le y$ is at most
$C(y+1/N)^2$. Sum below $1/A$ and then on dyadic
shells above it. This gives $O(1/A^2)$ for the
three-particle part as well. The signs of all
creation energies are common within each vacuum,
as needed for the sum of absolute sines. Combining
the two estimates with (112) and the ring comparison
proves (109).

Codex GPT-6, 2026-12-19. Analytic proof.
No independent review.
