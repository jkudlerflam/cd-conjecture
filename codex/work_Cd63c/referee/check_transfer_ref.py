"""Independent checks of PROOF.md Sections 2-6:
 (i)  eq (9): S R'(0)/h0(gamma) = c0 + A XX + B YY + C ZZ
 (ii) eq (10) local spinor identity at random complex arguments
 (iii) log derivative of the twisted transfer matrix = twisted ring Hamiltonian
 (iv) ground-state transfer eigenvalue t(z) equals t_*(z) of (19) built from the
      continued roots of (18), at several complex z, for even N (both sides of pi/2)
      and odd N (gamma >= pi/2)
 (v)  the inversion relation (14)
 (vi) t(gamma/2) = s_N h0(gamma)^N, eq (12)."""
import numpy as np, edlib as e
from thetalib import *

rng = np.random.default_rng(3)
X, Y, Z, I2 = e.X, e.Y, e.Z, e.I2
SW = np.eye(4)[[0, 2, 1, 3]]

worst = {}
def rec(k, v):
    worst[k] = max(worst.get(k, 0), v)

for (P, g) in [(1.3, 1.1), (0.7, 2.2), (2.0, 0.6), (0.5, 1.9), (1.0, np.pi/2)]:
    A, B, C, c0, Mu = couplings(P, g)
    eps = 1e-6
    dR = (Rmat(eps, P, g)-Rmat(-eps, P, g))/(2*eps)
    lhs = SW@dR/h0(g, P)
    rhs = c0*np.eye(4)+A*np.kron(X, X)+B*np.kron(Y, Y)+C*np.kron(Z, Z)
    rec('(9)', np.abs(lhs-rhs).max()/Mu)
    rec('R(0)=h0 S', np.abs(Rmat(0, P, g)-h0(g, P)*SW).max())
    v = lambda s: np.array([H(s, P), Th(s, P)])
    for _ in range(5):
        u = rng.normal()+0.3j*rng.normal(); s = rng.normal()+0.3j*rng.normal()
        for epsn in [1, -1]:
            L = Rmat(u, P, g)@np.kron(v(s), v(s+epsn*(u+g)))
            Rr = h0(u+g, P)*np.kron(v(s+epsn*g), v(s+epsn*u))
            rec('(10)', np.abs(L-Rr).max()/np.abs(Rr).max())


def op_on(opa, j, N):
    """embed a 2x2 operator on site j (0..N-1) of N sites"""
    ops = [I2]*N; ops[j] = opa
    out = ops[0]
    for o in ops[1:]: out = np.kron(out, o)
    return out


def transfer(u, N, P, g):
    """T(u) = tr_a G_a R_{aN}(u)...R_{a1}(u). Space ordering: aux, site1..siteN."""
    R = Rmat(u, P, g)
    # decompose R = sum_k w_k s^k x s^k
    paul = [np.eye(2), X, Y, Z]
    w = [np.trace(np.kron(p, p).conj().T@R)/4 for p in paul]
    dim = 2**(N+1)
    Mon = np.eye(dim, dtype=complex)
    for j in range(N):  # apply R_{a1} first (rightmost)
        Rj = sum(w[k]*np.kron(paul[k], op_on(paul[k], j, N)) for k in range(4))
        Mon = Rj@Mon
    G = np.diag([1, (-1)**N]).astype(complex)
    GM = np.kron(G, np.eye(2**N))@Mon
    d = 2**N
    return GM[:d, :d]+GM[d:, d:]


for (N, P, g) in [(4, 1.2, 1.0), (4, 0.6, 2.3), (6, 1.5, 0.7), (6, 0.8, 1.9), (8, 1.1, 1.3),
                  (8, 0.5, 2.6), (3, 1.0, 1.9), (3, 0.6, 2.5), (5, 1.4, 1.8), (5, 0.7, 2.4),
                  (7, 1.0, 2.0), (6, 3.0, 0.4), (5, 0.4, 2.0)]:
    A, B, C, c0, Mu = couplings(P, g)
    eps = 1e-6
    T0 = transfer(0, N, P, g)
    dT = (transfer(eps, N, P, g)-transfer(-eps, N, P, g))/(2*eps)
    Htw = np.linalg.solve(T0, dT)-N*c0*np.eye(2**N)
    # twisted Hamiltonian: bonds +A XX + B YY + C ZZ, last bond conjugated by G on one end
    G = np.diag([1, (-1)**N]).astype(complex)
    Hexp = np.zeros_like(Htw)
    for j in range(N):
        k = (j+1) % N
        for c, p in [(A, X), (B, Y), (C, Z)]:
            pk = p if j < N-1 else G@p@G
            Hexp += c*op_on(p, j, N)@op_on(pk, k, N)
    rec('logderiv=H_tw', np.abs(Htw-Hexp).max()/Mu)
    # ground state of H_tw (negative Z-parity sector for odd N)
    par = np.array([(-1)**bin(s).count('1') for s in range(2**N)])
    sN = (-1)**(N//2) if N % 2 == 0 else -1
    # sector ground energies; the proof says the even-N ground state has Z-parity s_N
    Es = {}
    for sgn in [1, -1]:
        ii = np.where(par == sgn)[0]
        Es[sgn] = np.linalg.eigvalsh(Hexp[np.ix_(ii, ii)])[0]
    if N % 2 == 0:
        rec('even N: E(parity s_N) - E(other) [<=0 expected]/M', max(0, (Es[sN]-Es[-sN])/Mu))
    else:
        rec('odd N: |E(+) - E(-)|/M', abs(Es[1]-Es[-1])/Mu)
    idx = np.where(par == sN)[0]
    w_, V = np.linalg.eigh(Hexp[np.ix_(idx, idx)])
    psi = np.zeros(2**N, complex); psi[idx] = V[:, 0]; FN_ed = w_[0]
    # compare with ED of bond (2)
    F2 = e.ring_energy(e.xyz_bond((-A, -B, C)), N)
    rec('H_tw vs (2) spectrum', abs(FN_ed-F2)/Mu)
    x = solve_roots(N, P, g)
    Fb = F_bethe(N, P, g, x)
    rec('(20) vs ED (small N)', abs(Fb-F2)/Mu)
    t0 = psi.conj()@transfer(0, N, P, g)@psi
    rec('(12) t(g/2)=s_N h0^N', abs(t0-sN*h0(g, P)**N)/abs(h0(g, P))**N)
    for _ in range(4):
        zz = rng.uniform(0, np.pi)+1j*rng.uniform(-P/2, P/2)
        Tz = transfer(zz-g/2, N, P, g)
        tz = psi.conj()@Tz@psi
        res = np.linalg.norm(Tz@psi-tz*psi)/max(np.linalg.norm(Tz@psi), 1e-300)
        rec('psi eigvec of T(u)', res)
        ts = tstar(zz, N, P, g, x)
        rec('t = t_* (19)', abs(tz-ts)/max(abs(tz), abs(h0(zz+g/2, P))**N))
        # inversion (14) at small u
    if N <= 5:
        rem = []
        for uu in [0.04, 0.08]:
            lhs = (psi.conj()@transfer(uu, N, P, g)@psi)*(psi.conj()@transfer(uu-g, N, P, g)@psi)
            lead = (-1)**N*(h0(uu+g, P)*h0(uu-g, P))**N
            rem.append(abs(lhs-lead)/abs(lead))
        slope = np.log(rem[1]/rem[0])/np.log(2)
        rec('(14): N - fitted order of remainder [<~0 expected]', N-slope if rem[0] > 1e-12 else 0)
        print('   (14) remainders', rem, 'slope', slope)
    print(f"N={N} P={P} g={g:.3f} A,B,C={A/Mu:.4f},{B/Mu:.4f},{C/Mu:.4f}(x M)  F_ED={F2:.10f} F_(20)={Fb:.10f}")
for k, v in worst.items():
    print(f"{k:28s} max = {v:.3e}")
