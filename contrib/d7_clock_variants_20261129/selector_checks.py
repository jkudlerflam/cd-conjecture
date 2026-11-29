"""Check literal clock biases, frozen-sector examples and coefficient scales.

Small deterministic matrix checks. The arbitrary-length selector is proved
in SELECTOR.md. Floating isolated clock eigenvalues are diagnostics.
"""

import json
import math
from dataclasses import replace
from pathlib import Path

import numpy as np

from bond import Bond, check_all_contexts, diagonal, onsite, LETTERS, transitions


def clock_block(m, bond, head='W'):
    """Read hopping and clock bias from physical words, including neighbours."""
    rules = {src: amp for src, dst, amp in transitions(bond)}
    moves = rules[(head, 'R0')]
    result = np.diag(np.full(m, moves), 1) + np.diag(np.full(m, moves), -1)
    for j in range(m+1):
        word = ('R0',) + ('L0',)*j + (head,) + ('R0',)*(m-j) + ('L0',)
        result[j, j] += sum(diagonal(bond, a, b) for a, b in zip(word, word[1:]))
    return result


def flat_selector(b):
    def energy_shift(length):
        return 2*(1-math.cos(math.pi/(length+1)))
    def secant(length):
        return (length+1)*energy_shift(length)-length*energy_shift(length+1)
    chemical_potential = 2-(secant(b-1)+secant(b))/2
    cost = (energy_shift(b-1)-2*energy_shift(b)+energy_shift(b+1))/2
    return chemical_potential, cost, cost/(b+1)


def physical_examples():
    rows = []
    for n, walk, left, mu, kappa in [
            (2, 1, 0, 1/256, (8+1j)/256),
            (4, 1/4, (19/10+1j)/256, 0, 0)]:
        b = n+1
        nu, sigma, gamma = flat_selector(b)
        ev = -2*math.cos(math.pi/(n+2))
        delta = 2+ev
        visibility = ((2/(n+2))*math.sin(math.pi/(n+2))**2)**2
        g = 1/4
        lam = 1/32 if n == 2 else 1/256
        tau = lam**2*g**2*visibility
        # n=2 kappa is normalized PHYSICAL corner strength (before the 9/16).
        bond = Bond(active_walk=walk, head_energy=nu, active_gap=delta,
                    port_ab=-lam, port_ba=lam, conversion_right=g,
                    conversion_left=g*left, field_charge_half=tau*mu,
                    swap_rl=tau*kappa)
        eps = abs(tau*mu)
        cut_norm = math.sqrt(2)*lam+abs(tau*kappa)
        margin = sigma*(1-eps/gamma)-2*cut_norm
        assert delta > g*(1+abs(left)) and margin > 0
        elements = [abs(a) for _,_,a in transitions(bond)] + [
                    abs(val) for letter in LETTERS if (val := onsite(bond, letter)) != 0]
        quadratures = []
        for _, _, amp in transitions(bond):
            quadratures.extend(abs(float(y)) for y in (amp.real, amp.imag) if y)
        quadratures.extend(abs(val) for letter in LETTERS if (val := onsite(bond, letter)) != 0)
        rows.append(dict(n=n, physical_length_per_cell=b, a=2, Delta=delta,
                         W_walk=1, active_walk=walk, nu=nu, g=g, lam=lam,
                         visibility=visibility, tau=tau, sigma=sigma, gamma=gamma,
                         isolated_weak_norm_per_site_upper=eps, cut_norm_upper=cut_norm,
                         energy_margin_per_wrong_cell_lower=margin,
                         nonzero_onsite_projectors=sum(onsite(bond, a) != 0 for a in LETTERS),
                         full_modulus_spread=max(elements)/min(elements),
                         full_real_quadrature_spread=max(quadratures)/min(quadratures),
                         invariants=check_all_contexts(bond)))
    return rows


def bias_tests():
    q=1/4
    tilted=Bond(vacuum_walk=q,active_walk=1/4,bias_vacuum_left=1,
                bias_active_interior=1/2)
    geometric=replace(tilted,bias_vacuum_right=q*q)
    rows=[]
    for m in range(9):
        vacuum=clock_block(m,tilted)
        active=clock_block(m,tilted,'A')
        exact=clock_block(m,geometric)
        vec=q**np.arange(m+1)
        vec/=np.linalg.norm(vec)
        residual=float(np.linalg.norm((exact+(1+q*q)*np.eye(m+1))@vec))
        assert residual < 5e-16
        assert np.array_equal(np.diag(active),np.r_[0,np.full(m,0.5)])
        rows.append(dict(payload_bits=m, single_endpoint_ev=float(np.linalg.eigvalsh(vacuum)[0]),
                         double_endpoint_ev=float(np.linalg.eigvalsh(exact)[0]),
                         geometric_vector_residual=residual))
    return rows


def main():
    all_moves=Bond(port_ab=-1,port_ba=1,conversion_right=1,conversion_left=1j,
                   swap_ll=.4j,swap_rr=.2+.1j,swap_rl=.3-.6j)
    result=dict(all_supported_moves=check_all_contexts(all_moves),
                active_and_neutral_clock_bias=bias_tests(),
                finite_coupling_selection_examples=physical_examples(),
                scope='Selector witnesses. Central charge and finite-coupling spectral matching remain open.')
    path=Path(__file__).with_suffix('.json')
    path.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    main()
