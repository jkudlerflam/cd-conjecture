"""Bond families for the d=4 SU(2)-type search.  Every function returns a 16x16 complex Hermitian bond (basis |a>|b>,
index 4a+b) and the U(1) charge vector used for the ED sector (Q='half' then picks the 'all-zero' sector).

Spin-orbital site: a = 2*s + t, s = spin-1/2 index (0=up), t = orbital/pseudospin-1/2 index (0=up).  On a two-leg
ladder, S = leg-A spin and T = leg-B spin of a rung.
"""
import numpy as np
from core import bond_angles, bond_lam, CH32, SS as SS32

X = np.array([[0, 1], [1, 0]], complex); Y = np.array([[0, -1j], [1j, 0]]); Z = np.diag([1., -1]).astype(complex)
I2 = np.eye(2)
s = [X / 2, Y / 2, Z / 2]


def k(*a):
    o = np.array([[1.0 + 0j]])
    for x in a:
        o = np.kron(o, x)
    return o


def site_bond(opS1=None, opT1=None, opS2=None, opT2=None):
    """Operator on (S1 T1)(S2 T2) from optional 2x2 factors (None = identity)."""
    f = lambda o: I2 if o is None else o
    return k(f(opS1), f(opT1), f(opS2), f(opT2))


def SdotS(D=1.0):  # XXZ on the S factor between sites
    return sum((D if i == 2 else 1.0) * site_bond(opS1=s[i], opS2=s[i]) for i in range(3))


def TdotT(D=1.0):
    return sum((D if i == 2 else 1.0) * site_bond(opT1=s[i], opT2=s[i]) for i in range(3))


def SadotTb():  # cross-leg diagonal: S_j . T_{j+1}
    return sum(site_bond(opS1=s[i], opT2=s[i]) for i in range(3))


def TadotSb():
    return sum(site_bond(opT1=s[i], opS2=s[i]) for i in range(3))


def rung():  # S_j . T_j, symmetrised over the two bonds
    r = sum(k(s[i], s[i]) for i in range(3))
    return 0.5 * (np.kron(r, np.eye(4)) + np.kron(np.eye(4), r))


# U(1)xU(1) charge encoded in one integer: q = 16*n_up(S) + n_up(T)  (L <= 14)
CH_SO = [16 * (1 - (a // 2)) + (1 - (a % 2)) for a in range(4)]


CH_LAD = [2, 1, 1, 0]   # total S^z + T^z only (diagonal/ring terms break the separate U(1)s)


def so_sphere(al, be, DS=1.0, DT=1.0):
    """h = cos(al) cos(be) S.S + sin(al) cos(be) T.T + sin(be) 4 (S.S)(T.T)  (SU(2)xSU(2) for DS=DT=1)."""
    SS_ = SdotS(DS); TT_ = TdotT(DT)
    h = np.cos(al) * np.cos(be) * SS_ + np.sin(al) * np.cos(be) * TT_ + np.sin(be) * 4 * SS_ @ TT_
    return h, CH_SO


def kk(a, b, J=1.0):
    """Kugel-Khomskii-type (S.S + a)(T.T + b); a=b=1/4 is SU(4) swap/4."""
    h = (SdotS() + a * np.eye(16)) @ (TdotT() + b * np.eye(16)) * J
    return h, CH_SO


def spin32_angles(th, ph):
    return bond_angles(th, ph), CH32


def spin32_lam(l1, l2, l3):
    return bond_lam([0, l1, l2, l3]), CH32


def ladder(Jleg=1.0, Jr=0.0, Jd=0.0, K=0.0, Kd=0.0):
    """Two-leg spin-1/2 ladder as d=4 chain: Jleg(S.S'+T.T') + Jr rung + Jd diagonals + K 4(S.S')(T.T')
    + Kd 4[(S.T')(T.S')]  (ring-exchange-like four-spin terms)."""
    h = Jleg * (SdotS() + TdotT()) + Jr * rung() + Jd * (SadotTb() + TadotSb()) \
        + K * 4 * SdotS() @ TdotT() + Kd * 4 * SadotTb() @ TadotSb()
    h = (h + h.conj().T) / 2
    return h, CH_LAD


FAMILIES = dict(so_sphere=so_sphere, kk=kk, spin32_angles=spin32_angles, spin32_lam=spin32_lam, ladder=ladder)
