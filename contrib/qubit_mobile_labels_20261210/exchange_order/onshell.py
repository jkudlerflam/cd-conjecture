"""Gauge-invariant (on-shell) size of the order-8 label exchange in the dilute two-particle problem.

Infinite line, two particles, total coarse momentum P (cell = m sites).  Relative coordinate d.
Channel A: left residue 0, right residue r_A (gap d = dA + m n); channel B: the exchanged order
(gap d = dB + m n).  Order-6 data (relative hop, potentials V(d)) and the order-8 exchange link
are read off the computed effective coefficients h6, h8 (default jets, ring L) - nothing typed in.
The exchange link couples A_0 <-> B_0; with COM phases it is lambda(P) = sum_paths J e^{i P s/m}.
We solve the two-channel scattering problem at relative momentum k and report
  |s| (label-exchange amplitude, per eps^2)   vs   |phi_A - phi_B| (label-diagonal phase difference)
as k -> 0.  Both are O(k); R = lim |s|/|dphi| is basis independent (on-shell S-matrix)."""
import sys, json
import numpy as np
from micro import default_jets
from effective import heff

q = int(sys.argv[1]); L = int(sys.argv[2]); m = 4 if q == 1 else 3
w, h, A, B, info = heff(L, default_jets(q), 8, check_quadratic=False)
pos = {int(s): i for i, s in enumerate(w)}
h6, h8 = h[0], h[2]
st = lambda *xs: sum(1 << (x % L) for x in xs)
t = -h6[pos[st(m)], pos[st(0)]].real          # single-particle hop by m is -t
e1 = h6[pos[st(0)], pos[st(0)]].real
assert abs(e1) < 1e-9
dmin = {1: (5, 7), 3: (5, 7)}[q]              # channel A gap residue dA%m, B gap residue -dA%m
dA, dB = dmin
assert (dA + dB) % m == 0
V = {}
for d0, ch in ((dA, 'A'), (dB, 'B')):
    nmax = ((L-1)//2 - d0)//m
    V[ch] = [h6[pos[st(0, d0+m*n)], pos[st(0, d0+m*n)]].real for n in range(nmax+1)]
    # check relative hop d -> d+m is -t (right particle hops)
    for n in range(nmax):
        a = h6[pos[st(0, d0+m*(n+1))], pos[st(0, d0+m*n)]]
        assert abs(a + t) < 1e-9, (ch, n, a)
# exchange paths from A_0 = {0,dA}
paths = []
for y, i in pos.items():
    if bin(y).count('1') != 2: continue
    amp = h8[i, pos[st(0, dA)]]
    if abs(amp) < 1e-9: continue
    xs = [j for j in range(L) if y >> j & 1]
    for a_, b_ in ((xs[0], xs[1]), (xs[1], xs[0])):
        d1 = (a_ + L//2) % L - L//2; d2 = (b_ - dA + L//2) % L - L//2
        if ((b_ - a_) % L == dB and abs(d1) <= 6 and abs(d2) <= 6
                and d1 % m == dA % m and d2 % m == (-dA) % m):
            paths.append((d1, d2, complex(amp)))
print('t', t, 'V_A', np.round(V['A'], 6), 'V_B', np.round(V['B'], 6), 'exchange paths (d1,d2,amp)', paths)


def solve(P, k, eps2=1.0, nn=400):
    """Two half-chains n=0..nn-1 (A and B), hop -tau, potentials, link lambda between A_0 and B_0.
    Incoming wave in A; match to outgoing waves beyond the potential range."""
    tau = 2*t*np.cos(P/2)
    lam = sum(amp*np.exp(1j*P*(d1+d2)/(2*m)) for d1, d2, amp in paths)*eps2
    E = -2*tau*np.cos(k)
    nv = len(V['A'])
    # unknowns: psi_A[0..nv], psi_B[0..nv], r, s ; for n>=nv-1 use asymptotic forms
    N = nv
    # build linear system for amplitudes at sites 0..N (A then B) + r + s
    nA = N+1; nB = N+1; nunk = nA+nB+2
    M = np.zeros((nunk, nunk), complex); rhs = np.zeros(nunk, complex)
    iA = lambda n: n; iB = lambda n: nA+n; ir = nA+nB; is_ = ir+1
    VA = lambda n: V['A'][n] if n < len(V['A']) else 0.
    VB = lambda n: V['B'][n] if n < len(V['B']) else 0.
    row = 0
    for ch, idx, Vf in (('A', iA, VA), ('B', iB, VB)):
        for n in range(N):     # Schroedinger at site n (n=0..N-1)
            M[row, idx(n)] += Vf(n) - E
            if n > 0: M[row, idx(n-1)] += -tau
            M[row, idx(n+1)] += -tau
            if n == 0:
                M[row, iB(0) if ch == 'A' else iA(0)] += lam if ch == 'A' else np.conj(lam)
            row += 1
    # asymptotic matching at site N and N-1 (free region): psi_A(n)=e^{-ikn}+r e^{ikn}, psi_B(n)= s e^{ikn}
    for n in (N,):
        M[row, iA(n)] = 1; M[row, ir] = -np.exp(1j*k*n); rhs[row] = np.exp(-1j*k*n); row += 1
        M[row, iB(n)] = 1; M[row, is_] = -np.exp(1j*k*n); row += 1
    # one more equation each: Schroedinger at site N uses psi(N+1) asymptotic
    for ch, idx, other in (('A', iA, None), ('B', iB, None)):
        n = N
        M[row, idx(n)] += -E; M[row, idx(n-1)] += -tau
        if ch == 'A':
            M[row, ir] += -tau*np.exp(1j*k*(n+1)); rhs[row] += tau*np.exp(-1j*k*(n+1))
        else:
            M[row, is_] += -tau*np.exp(1j*k*(n+1))
        row += 1
    sol = np.linalg.lstsq(M[:row], rhs[:row], rcond=None)[0]
    return sol[ir], sol[is_]


out = {'q': q, 'm': m, 'L': L, 't': t, 'V_A': V['A'], 'V_B': V['B'],
       'paths': [[d1, d2, [a.real, a.imag]] for d1, d2, a in paths], 'rows': []}
for P in (0.0, 0.5, 1.0, 2.0):
    for k in (0.02, 0.01, 0.005):
        rA, _ = solve(P, k, 0.0); 
        # reflection phase of B alone: incoming in B equals A-problem with channels swapped; use symmetry trick
        V['A'], V['B'] = V['B'], V['A']; rB, _ = solve(P, k, 0.0); V['A'], V['B'] = V['B'], V['A']
        r, s = solve(P, k, 1e-4)
        s_per_eps2 = abs(s)/1e-4
        dphi = abs(np.angle(rA/rB))
        out['rows'].append(dict(P=P, k=k, s_per_eps2=s_per_eps2, dphi=dphi, R=s_per_eps2/dphi))
        print(f'P={P} k={k}: |s|/eps^2={s_per_eps2:.6g}  |dphi|={dphi:.6g}  R={s_per_eps2/dphi:.6g}')
json.dump(out, open(f'onshell_q{q}.json', 'w'), indent=1)
