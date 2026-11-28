# Deterministic momentum protection for a matched static symbol

2026-11-28. **[Proved finite-dimensional conditional lemma.]** This makes
the numerical target for a future self-energy calculation explicit. It
does not prove that the microscopic self-energy satisfies the hypotheses.

Let h0(k) be a C1 periodic Hermitian n-by-n symbol. Around each of its 2n
simple zeroes k_a choose a closed interval I_a of radius r_a, with disjoint
interiors. On I_a assume the relevant simple eigenvalue e_a has a fixed
derivative sign and |e_a'|>=s_a>0. Let its separation from every other
eigenvalue be at least Delta_a>0 throughout I_a. Let
H1_a=sup_(I_a)||h0'(k)||. For n=1 the separation condition is vacuous and
the eigenvector-error term below is zero. Outside the interiors of these
intervals, assume the distance of the spectrum of h0 from zero is at
least m_out>0.

Consider a C1 static Hermitian correction Sigma(k), with

    sup_k ||Sigma(k)|| <= epsilon0,
    sup_k ||Sigma'(k)|| <= epsilon1.

For every a require

    epsilon0 < min(m_out, s_a r_a, Delta_a/2),
    epsilon1 + 2 H1_a epsilon0/(Delta_a-epsilon0) < s_a.    (1)

Then h0+Sigma has exactly one simple zero in each I_a and no others. Its
location ktilde_a obeys

    |ktilde_a-k_a| <= epsilon0/s_a.                        (2)

## Proof and pair margins

Weyl's inequality keeps the continued eigenvalue within epsilon0 of e_a.
The endpoint signs are opposite by epsilon0<s_a r_a, so a zero exists.
The spectrum outside the intervals stays separated from zero.

At a fixed k, write u for the original normalized eigenvector and u_tilde
for the continued one. Projecting its eigenvalue equation on u-perp gives

    ||(1-uu*)u_tilde|| <= epsilon0/(Delta_a-epsilon0).

The trace distance between their rank-one projectors is twice this sine.
The Hellmann-Feynman formula therefore bounds the change in eigenvalue
derivative by the second left-hand side of (1). Its sign cannot change;
the zero is unique and simple. At the new zero Weyl gives
|e_a(ktilde_a)|<=epsilon0. Integrating the original derivative proves (2).

Let s=min_a s_a. For distances modulo 2pi, the smallest distinct-root
margin loses at most 2 epsilon0/s, and the smallest difference of two
different unordered pair sums, including repeated-index pairs, loses at
most 4 epsilon0/s. In particular

    delta2_dressed >= delta2 - 2 epsilon0/s,
    delta4_dressed >= delta4 - 4 epsilon0/s.               (3)

The triangle inequality on the circle proves these statements. Equation
(3) describes **static bilinear** matching. To use it for interacting
quasiparticles or a running Fermi surface, one must independently establish
the regularity, bounds and physical meaning of Sigma, as well as control
its frequency dependence. A bound on a global norm proportional to chain
length does not supply epsilon0 or epsilon1.

## Fixed coefficients and coordinate units

All constants can depend on the chosen finite n, but none depends on the
number of cells. In cell units the Bloch slopes are W vhat_a. On physical
sites they are (n+1)W vhat_a and momentum margins are divided by n+1.
Interaction/velocity ratios and the content of (3) are unchanged by this
coordinate conversion. Frozen translated vacua are not additional modes.

The next useful computation is an actual normal-ordered self-energy from
the retained quartic, followed by bounds on the omitted contributions;
the present lemma does not replace that calculation.
