"""Exact certificate for the leading band of the wall-walker bond (inert-wall limit).

For a cell with n data sites (m = n-1 active payload bits) it certifies, with exact rational
arithmetic and rigorous interval bounds only:
 (C1) the D -> infinity transfer matrix is -Gamma with Gamma symmetric positive definite;
 (C2) at the stated finite transit energy D, the symmetric part of T is negative definite;
 (C3) with the stated physical weak controls (uniform chemical potential mu, one complex
      R-R exchange kappa) the band determinant det H(k) has exactly 2m real zeros, all simple;
 (C4) all (2m choose 2)+2m unordered pair sums k_a+k_b are distinct mod 2 pi, with a certified
      lower bound on the smallest chord distance between pair products.
H(k) = M + e^{ik} T + e^{-ik} T^T,  n x n, T padded with a zero row/column for the inert last bit,
M_ii = mu,  M_{i,i+1} = kappa * r_i,  r_i = sum_{p<=i} (2/(n+2)) sin^2(pi (p+1)/(n+2))   (README eq. (9)).
Energies are in units of the largest transfer entry |T_00|.
"""
import sys, json, time
from fractions import Fraction as F
import mpmath as mp
from exact_band import transfer, ldl_pivots

class C:
    __slots__ = ('re', 'im')
    def __init__(s, re, im=F(0)): s.re = re; s.im = im
    def __add__(s, o): return C(s.re+o.re, s.im+o.im)
    def __sub__(s, o): return C(s.re-o.re, s.im-o.im)
    def __mul__(s, o): return C(s.re*o.re - s.im*o.im, s.re*o.im + s.im*o.re)
    def __truediv__(s, o):
        d = o.re*o.re + o.im*o.im
        return C((s.re*o.re + s.im*o.im)/d, (s.im*o.re - s.re*o.im)/d)
    def iszero(s): return s.re == 0 and s.im == 0
    def conj(s): return C(s.re, -s.im)

def cdet(A):
    n = len(A); A = [row[:] for row in A]; det = C(F(1)); sign = 1
    for j in range(n):
        p = None
        for i in range(j, n):
            if not A[i][j].iszero(): p = i; break
        if p is None: return C(F(0))
        if p != j: A[j], A[p] = A[p], A[j]; sign = -sign
        piv = A[j][j]; det = det*piv
        for i in range(j+1, n):
            if A[i][j].iszero(): continue
            f = A[i][j]/piv
            for k in range(j+1, n): A[i][k] = A[i][k] - f*A[j][k]
    return C(det.re*sign, det.im*sign)

def raw_to_fraction(raw):
    sign, man, exp, bc = raw
    v = F(int(man))*(F(2)**int(exp)) if exp >= 0 else F(int(man), 2**(-int(exp)))
    return -v if sign else v

def iv_endpoints(x):
    """Exact rational endpoints of an mpmath interval."""
    return raw_to_fraction(x._mpi_[0]), raw_to_fraction(x._mpi_[1])

def _ivtan_half(kf):
    x = mp.iv.mpf(kf.numerator)/kf.denominator/2
    return mp.iv.sin(x)/mp.iv.cos(x)

def k_lower(t):
    """A rational kl with 2*atan(t) >= kl, verified through interval sin/cos (tan is increasing on (-pi/2, pi/2))."""
    mp.mp.dps = 70
    kf = to_frac(2*mp.atan(mp.mpf(t.numerator)/t.denominator) - mp.mpf(10)**-45, 50)
    assert -3 < kf < 3 and iv_endpoints(_ivtan_half(kf))[1] <= t
    return kf

def k_upper(t):
    mp.mp.dps = 70
    kf = to_frac(2*mp.atan(mp.mpf(t.numerator)/t.denominator) + mp.mpf(10)**-45, 50)
    assert -3 < kf < 3 and iv_endpoints(_ivtan_half(kf))[0] >= t
    return kf

def rational_profile(n, dps=160):
    """Rigorous rational enclosures [lo,hi] of r_i, i=0..n-2."""
    mp.iv.dps = dps
    out = []
    acc = mp.iv.mpf(0)
    for p in range(n-1):
        acc = acc + mp.iv.mpf(2)/(n+2)*mp.iv.sin(mp.iv.pi*(p+1)/(n+2))**2
        lo, hi = raw_to_fraction(acc._mpi_[0]), raw_to_fraction(acc._mpi_[1])
        out.append((lo, hi))
    return out

def sqrt_upper(x, scale=10**400):
    """A rational upper bound for sqrt(x), x a non-negative Fraction (integer square root, no floating point)."""
    from math import isqrt
    return F(isqrt(x.numerator*x.denominator*scale*scale) + 1, x.denominator*scale)

class Band:
    def __init__(self, n, Delta, D, mu, kre, kim):
        self.n = n; m = self.m = n - 1
        T = transfer(n, Delta, D)
        self.unit = -T[0][0]
        assert self.unit > 0
        self.T = [[T[i][j]/self.unit for j in range(m)] for i in range(m)]
        self.mu = mu; self.kap = C(kre, kim)
        prof = rational_profile(n)
        self.rc = [lo for lo, hi in prof]
        self.rerr = max(hi - lo for lo, hi in prof)
        assert all(0 < lo <= hi < 1 for lo, hi in prof)
    def H(self, t):
        """Centre matrix at k = 2 atan t (exact complex rationals)."""
        n, m = self.n, self.m
        den = 1 + t*t
        z = C((1 - t*t)/den, 2*t/den); zb = z.conj()
        A = [[C(F(0)) for _ in range(n)] for _ in range(n)]
        for i in range(m):
            for j in range(m):
                A[i][j] = z*C(self.T[i][j]) + zb*C(self.T[j][i])
        for i in range(n): A[i][i] = A[i][i] + C(self.mu)
        for i in range(n-1):
            A[i][i+1] = A[i][i+1] + self.kap*C(self.rc[i])
            A[i+1][i] = A[i+1][i] + self.kap.conj()*C(self.rc[i])
        return A
    def det(self, t):
        d = cdet(self.H(t))
        assert d.im == 0
        return d.re
    def det_error_bound(self):
        """|det(true) - det(centre)| <= n*e*(B+e)^(n-1), uniformly in k (operator norms bounded by Frobenius norms)."""
        n, m = self.n, self.m
        kabs2 = self.kap.re**2 + self.kap.im**2
        e2 = 2*(n-1)*kabs2*self.rerr**2                       # ||E||_F^2
        b2 = sum((2*abs(self.T[i][j]))**2 for i in range(m) for j in range(m)) + n*self.mu**2 + 2*(n-1)*kabs2
        # ||H||_F <= ||T part||_F + ||M||_F <= sqrt(2*(sum of squares))
        e = sqrt_upper(e2) if e2 > 0 else F(0); B = sqrt_upper(2*b2)
        return n*e*(B + e)**(n-1)

def approx_roots(band, dps=220):
    """Non-rigorous high-precision roots, used only to choose brackets."""
    mp.mp.dps = dps
    n, m = band.n, band.m
    f = lambda x: mp.mpf(x.numerator)/x.denominator
    T = mp.matrix(m, m)
    for i in range(m):
        for j in range(m): T[i, j] = f(band.T[i][j])
    kap = mp.mpc(f(band.kap.re), f(band.kap.im)); mu = f(band.mu)
    r = [f(x) for x in band.rc]
    Meff = mp.matrix(m, m)
    for i in range(m): Meff[i, i] = mu
    for i in range(m-1):
        Meff[i, i+1] = kap*r[i]; Meff[i+1, i] = mp.conj(kap)*r[i]
    Meff[m-1, m-1] -= abs(kap*r[m-1])**2/mu
    Ti = T**-1
    Cm = mp.matrix(2*m, 2*m)
    A1 = -Ti*T.T; A2 = -Ti*Meff
    for i in range(m):
        Cm[i, m+i] = 1
        for j in range(m):
            Cm[m+i, j] = A1[i, j]; Cm[m+i, m+j] = A2[i, j]
    ev = mp.eig(Cm, left=False, right=False)
    return sorted(mp.arg(z) for z in ev if abs(abs(z) - 1) < mp.mpf(10)**(-40))

def to_frac(x, digits=40):
    mp.mp.dps = 80
    return F(int(mp.nint(x*mp.mpf(10)**digits)), 10**digits)

def certify(n, Delta, D, mu, kre, kim, outfile=None, verbose=True):
    t0 = time.time()
    m = n - 1
    cert = dict(n=n, m=m, site_period=n+2, Delta=str(Delta), D=str(D), w='1', wt='1', mu=str(mu), kappa_re=str(kre), kappa_im=str(kim))
    # (C1)
    G = [[-x for x in row] for row in transfer(n, Delta)]
    cert['C1_gram_symmetric'] = all(G[i][j] == G[j][i] for i in range(m) for j in range(m))
    pg = ldl_pivots(G); cert['C1_gram_positive_definite'] = all(p > 0 for p in pg)
    cert['C1_min_pivot_over_max'] = float(min(pg)/max(pg))
    band = Band(n, Delta, D, mu, kre, kim)
    S = [[-(band.T[i][j] + band.T[j][i])/2 for j in range(m)] for i in range(m)]
    ps = ldl_pivots(S); cert['C2_minus_symT_positive_definite'] = all(p > 0 for p in ps)
    cert['energy_unit_minus_T00'] = '%s' % float(band.unit)
    err = band.det_error_bound(); cert['det_error_bound'] = float(err)
    ks = approx_roots(band)
    cert['approx_roots'] = [mp.nstr(k, 20) for k in ks]
    ok = (len(ks) == 2*m)
    # (C3) brackets
    brackets = []
    if ok:
        gaps = [ks[i+1] - ks[i] for i in range(len(ks)-1)]
        eta = min(gaps)/8
        for k in ks:
            tl = to_frac(mp.tan((k - eta)/2)); tr = to_frac(mp.tan((k + eta)/2))
            dl = band.det(tl); dr = band.det(tr)
            if not (dl*dr < 0 and abs(dl) > err and abs(dr) > err): ok = False
            brackets.append([tl, tr, dl, dr])
        for i in range(len(brackets)-1):
            if not brackets[i][1] < brackets[i+1][0]: ok = False
    cert['C3_exactly_2m_simple_real_zeros'] = bool(ok)
    # (C4) refine and separate pair sums
    if ok:
        approx_gap = None
        sums = sorted(mp.fmod(ks[a] + ks[b] + 4*mp.pi, 2*mp.pi) for a in range(2*m) for b in range(a, 2*m))
        sg = [sums[i+1] - sums[i] for i in range(len(sums)-1)] + [sums[0] + 2*mp.pi - sums[-1]]
        approx_gap = min(sg)
        target = approx_gap/40
        for br in brackets:
            tl, tr, dl, dr = br
            while True:
                mp.mp.dps = 60
                width = 2*(mp.atan(mp.mpf(tr.numerator)/tr.denominator) - mp.atan(mp.mpf(tl.numerator)/tl.denominator))
                if width < target: break
                tm = (tl + tr)/2
                tm = F(tm.numerator, tm.denominator).limit_denominator(10**60)
                if not (tl < tm < tr): tm = (tl + tr)/2
                dm = band.det(tm)
                if abs(dm) <= err: tm = (tl + 3*tr)/4; dm = band.det(tm)
                assert abs(dm) > err
                if dl*dm < 0: tr, dr = tm, dm
                else: tl, dl = tm, dm
            br[0], br[1], br[2], br[3] = tl, tr, dl, dr
        mp.iv.dps = 80
        kiv = []
        for tl, tr, dl, dr in brackets:
            kiv.append((k_lower(tl), k_upper(tr)))
        tp_lo, tp_hi = iv_endpoints(2*mp.iv.pi)
        mp.mp.dps = 60
        items = []
        for a in range(2*m):
            for b in range(a, 2*m):
                lo = kiv[a][0] + kiv[b][0]; hi = kiv[a][1] + kiv[b][1]       # exact rational enclosure of k_a+k_b
                # reduce mod 2 pi: sums lie in (-2pi, 2pi); add 2pi when the enclosure is negative
                if hi < 0:
                    lo, hi = lo + tp_lo, hi + tp_hi
                elif lo < 0:
                    lo, hi = None, None                                       # straddles zero: not certified
                items.append((lo, hi, a, b))
        sep = all(it[0] is not None for it in items)
        mingap = None
        if sep:
            items.sort()
            for i in range(len(items)):
                b0 = items[i][1]
                a1 = items[i+1][0] if i + 1 < len(items) else items[0][0] + tp_lo
                gap = a1 - b0
                if gap <= 0: sep = False
                mingap = gap if mingap is None else min(mingap, gap)
            if items[-1][1] >= tp_lo: sep = False
        if sep: mingap = mp.mpf(mingap.numerator)/mingap.denominator
        cert['C4_all_pair_sums_distinct'] = bool(sep)
        if sep:
            mp.mp.dps = 30
            cert['C4_min_pair_sum_gap_lower_bound'] = mp.nstr(mingap, 8)
            cert['C4_min_pair_chord_lower_bound'] = mp.nstr(2*mp.sin(mingap/2)*(1 - mp.mpf(10)**-20), 8)
        cert['root_brackets_t'] = [[str(tl), str(tr)] for tl, tr, dl, dr in brackets]
        cert['root_enclosures_k'] = [['%.18f' % float(x[0]), '%.18f' % float(x[1])] for x in kiv]
        # slopes (numerical, not part of the certificate)
        mp.mp.dps = 120
        f = lambda x: mp.mpf(x.numerator)/x.denominator
        Tm = mp.matrix(n, n)
        for i in range(m):
            for j in range(m): Tm[i, j] = f(band.T[i][j])
        Mm = mp.matrix(n, n)
        for i in range(n): Mm[i, i] = f(band.mu)
        kap = mp.mpc(f(band.kap.re), f(band.kap.im))
        for i in range(n-1):
            Mm[i, i+1] = kap*f(band.rc[i]); Mm[i+1, i] = mp.conj(kap)*f(band.rc[i])
        slopes = []
        for k in ks:
            Hk = Mm + mp.exp(1j*k)*Tm + mp.exp(-1j*k)*Tm.T
            E, V = mp.eigh(Hk)
            idx = min(range(n), key=lambda a: abs(E[a]))
            v = V[:, idx]
            dH = 1j*mp.exp(1j*k)*Tm - 1j*mp.exp(-1j*k)*Tm.T
            slopes.append(mp.re((v.H*dH*v)[0, 0]))
        cert['numerical_slopes_in_unit'] = [mp.nstr(s, 6) for s in slopes]
        cert['numerical_min_abs_slope'] = mp.nstr(min(abs(s) for s in slopes), 6)
        cert['numerical_max_abs_slope'] = mp.nstr(max(abs(s) for s in slopes), 6)
    cert['seconds'] = round(time.time() - t0, 1)
    cert['pass'] = bool(cert['C1_gram_symmetric'] and cert['C1_gram_positive_definite'] and cert['C2_minus_symT_positive_definite']
                        and cert['C3_exactly_2m_simple_real_zeros'] and cert.get('C4_all_pair_sums_distinct', False))
    if outfile:
        with open(outfile, 'w') as fh: json.dump(cert, fh, indent=1)
    if verbose:
        print({k: cert[k] for k in cert if k not in ('root_brackets_t', 'root_enclosures_k', 'approx_roots', 'numerical_slopes_in_unit')})
    return cert

def default_inputs(n):
    """Inputs used for the stored certificates: Delta=21/10, D from the table, mu and kappa set from the smallest
    eigenvalue gam_min of -sym(T) (rounded to three significant digits)."""
    Delta = F(21, 10)
    D = F({3: 20, 4: 20, 5: 20, 6: 20, 7: 20, 8: 30, 9: 40, 10: 60, 11: 80, 12: 100}.get(n, 10*n))
    band = Band(n, Delta, D, F(1), F(0), F(0))
    mp.mp.dps = 200
    m = n - 1
    S = mp.matrix(m, m)
    for i in range(m):
        for j in range(m): S[i, j] = -(mp.mpf(band.T[i][j].numerator)/band.T[i][j].denominator + mp.mpf(band.T[j][i].numerator)/band.T[j][i].denominator)/2
    gmin = min(mp.eigsy(S, eigvals_only=True))
    def r3(x):
        e = int(mp.floor(mp.log10(abs(x)))); mant = int(mp.nint(x/mp.mpf(10)**(e-2)))
        return F(mant)*F(10)**(e-2)
    return Delta, D, r3(mp.mpf('0.6')*gmin), r3(mp.mpf('0.1')*gmin), r3(mp.mpf('0.35')*gmin)

if __name__ == "__main__":
    import os
    os.makedirs('certificates', exist_ok=True)
    for n in [int(a) for a in sys.argv[1:]] or [3, 4]:
        Delta, D, mu, kre, kim = default_inputs(n)
        certify(n, Delta, D, mu, kre, kim, outfile='certificates/cert_n%d.json' % n)
