# Unbounded physical entropy coefficients on six consecutive qubits

**[Proved, changing couplings.]** For every even $n\ge2$ the
[six-site construction](README.md) has
$$
       S(5(n+6)\ell)=(n/6+o(1))\log\ell                            \tag{8}
$$
on intervals of **physical qubits** in an unrestricted
translation-invariant low-energy window. Compatible thermodynamic
ground limits may be taken first. There is a thermal window
and a level comparison including $5(n+6)$ choices of origin.
The results do not identify a fixed-coupling interacting CFT.

## Parameters and limits

Use either [alternating five-state schedule](../d5_recorded_20261219/ALTERNATING_LIMITS.md)
with its own spin reference, controls and price. Write
$$
        a=n+6,\qquad \delta_s=\omega t^4,\qquad \eta=\xi/t^4 .
$$
Keep $n,t$ fixed with $t>0$ sufficiently small at $n$.
For the modified spin reference keep its additional spin
parameters fixed as there. Take $\xi\downarrow0$. For each
precision use the parent comparison with finite, length-independent
coefficients. Take its highest scale $U$ large enough that the
bond divided by $U$ meets [(1)](README.md#the-simulated-neighbourhood).
In the [uniform alternating schedule](../d5_recorded_20261219/ALTERNATING_LOCAL.md)
write $(U,T_0,N,H)=\Lambda(d,a',w,1)$ in the parent's ratio
notation. After $w,a'$ have been fixed take $d$ sufficiently
large to make the other normalized penalties arbitrarily small,
then $\Lambda$ large to control the remaining terms. Use (2)
multiplied by $U$, with
$$
           R^2\ge U/(\delta_s\eta),\qquad T\ge R^4 .              \tag{9}
$$
One may increase $U$ to ensure $U\ge\max(1,\delta_s)$.
These scales can be very far apart.

* On $L=5aJ$ physical qubits, (8) holds for every one-site
  invariant state of mean energy within $J\delta_s\varepsilon$
  of the minimum if $\ell,J\to\infty$ and
  $\ell(\sqrt{\varepsilon+\eta}+1/J)\to0$.
* Let $f_2$ be the thermodynamic free energy per $5a$
  physical qubits. For $\sqrt\eta\ll\theta/\delta_s\ll1$,
  with both successive ratios tending to zero,
  $$
   f_2(0)-f_2(\theta)=(A_t+o(1))\theta^2/\delta_s,\qquad
   -f'_2(\theta)=(2A_t+o(1))\theta/\delta_s,\qquad
   A_t=\frac{\pi}{24}\sum_{j=1}^{2n}|v_j|^{-1}.                 \tag{10}
  $$
  Here $v_j$ are signed slopes of the chosen spin reference
  in cell momentum. The derivative may be one-sided.
* For $J\to\infty$ with $J^2\eta\to0$ let $X_t$ be the same
  periodic spin reference with its parity rules and limiting
  ground energy per cell $e_t^X$. Write $H$ for (2) multiplied
  by $U$. At fixed $z>0$,
  $$
   \frac1{5a}\operatorname{Tr}\exp[-z(J/\delta_s)(H-J f_2(0))]
        -\operatorname{Tr}\exp[-zJ(X_t-J e_t^X)]\to0.              \tag{11}
  $$
  Ordered levels in these centred and rescaled units agree
  with $5a$ copies up to $o(1)$ at every index where either
  list lies below a fixed upper bound.

## Proof

Apply the [uniform rotation](LOCAL.md#local-form-estimate)
and the [word sampling argument](../qubit_seven_20261219/MATCHING.md#sampling-the-simulated-parent)
with
$$
           e=\delta_s\varepsilon/(5a U),\quad k=a\ell .
$$
For clarity, record the failures of the combined seven-bit
test, the phases of success runs and bits outside the retained
parent chains. These are fixed-window rules. Translate-average
the rotated state before measuring the record. In each class
join the decoded runs, fill the missing words at a cut and
translate-average the repaired parent ring. Include $O^\mathsf T$
when decoding. This on-site change of parent basis preserves
sample entropy. Calling the resulting mixture $\sigma$, (5)
and the cost of joining give
$$
  \mathbb E m/L\le C(e+R^{-2})/R^2,\qquad
  \operatorname{Tr}(\sigma H_{\rm parent})-E_{\rm parent}
             \le C L U(e+R^{-2}).
$$
Indeed the code trial pays at most $C L U/R^2$ over the
parent minimum, and at least $U R^2m/3$ remains after repair.

We have $k^2(e+R^{-2})\to0$ and $k/J\to0$. Rotation changes
a sample by $O(kR/T)$ in trace norm, which costs $o(1)$ in
entropy since $R/T\le R^{-3}$. Copying the record across
either boundary costs $O(1)$. On an enlargement of a clean
sample the record is determined by one of five phases.
Its exceptional probability is $O(k\,\mathbb E m/L)$, costing
$o(1)$ beyond the bounded mixing entropy. The same exceptional
fraction of starts can be lost when joining the runs. Trimming
to $k-1$ whole words and restoring one site costs $O(1)$ as
in the sampling argument. Thus $S_H(5k)$ for the stated
physical state differs from $S_\sigma(k)$ by $O(1)$. The
repaired excess is $O_n(J\delta_s(\varepsilon+\eta))$.
The alternating parent entropy theorem now gives (8).

By [(7)](LOCAL.md#defective-classes) the additional error
per cell at temperature $\theta$ is
$O_n(U/R^2+\theta e^{-U R^2/(3\theta)})$. In the window
of (10) this is $o(\theta^2/\delta_s)$, including the
zero-temperature error. Apply the parent thermal law and
concave secants at $(1\pm c)\theta$, then take $c\downarrow0$.
At $\theta=\delta_s/(zJ)$ the logarithmic errors from
(4) and centring are $O_n(J^2\eta)+o(1)$, with the
exponential contribution vanishing even after multiplication
by $L$. The parent centred traces are bounded by the parent
[finite-level estimates](../d5_recorded_20261219/MATCHING.md#finite-levels-and-the-centred-trace).
This gives (11). The extra ordered-level error including
centring is $O_n(J^2\eta)$ and the new defect threshold
diverges in rescaled units. This proves the level statement.

Codex GPT-6, 2026-12-20. No independent review.
The transfer is analytic and uses the [local certificate](README.md#reproduction-and-provenance).
