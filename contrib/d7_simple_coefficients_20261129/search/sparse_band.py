"""Finite d=7 band algebra for sparse physical swaps and fields.

Controls (uL,uR,Re kL,Im kL,Re kR,Im kR) multiply tau unless an input
explicitly requests lambda^2 g^2 units. The hopping and symbol act in an
orthonormal one-particle cell code. Small eigenvalues are not rescaled.
"""
from itertools import combinations_with_replacement
import numpy as np


def carrier(n, mass):
    size = n + 1
    identity = np.eye(size)
    adjacency = np.eye(size, k=1) + np.eye(size, k=-1)
    pair = np.kron(identity, adjacency) + np.kron(adjacency, identity)
    resolvent = np.linalg.inv(2*mass*np.eye(size**2) - pair)
    source = resolvent[:, (size-1)*size]
    left = np.repeat(identity[:, :n], size, axis=0) * source[:, None]
    right = np.tile(identity[:, :n], (size, 1)) * source[:, None]
    return -2 * left.T @ resolvent @ right


def profiles(n):
    clock = 2/(n+2) * np.sin(np.pi*(1+np.arange(n+1))/(n+2))**2
    passed = np.array([sum(clock[i+1:]) for i in range(n)])
    swap_l = np.array([sum(clock[i+2:]) for i in range(n-1)])
    swap_r = np.array([sum(clock[:i+1]) for i in range(n-1)])
    return clock, passed, swap_l, swap_r


def onsite(n, controls):
    ul, ur, lr, li, rr, ri = controls
    clock, passed, swap_l, swap_r = profiles(n)
    upper = (lr+1j*li)*swap_l + (rr+1j*ri)*swap_r
    return np.diag(ur+(ul-ur)*passed) + np.diag(upper, 1) + np.diag(upper.conj(), -1)


def fourier(hopping, background):
    n = len(hopping)
    count = 2*n+1
    z = np.exp(2j*np.pi*np.arange(count)/count)[:, None, None]
    symbol = background + z*hopping + z.conj()*hopping.T
    return np.fft.fft(np.linalg.det(symbol).real)[:n+1] / count


def centre(mass):
    """All-pure-imaginary n=3 det(h)=2 det(T) cos(3k) centre, numerical."""
    t = carrier(3, mass)
    unit = np.max(abs(t))
    t = t / unit
    baseline = fourier(t, np.zeros((3, 3)))
    dl = fourier(t, onsite(3, [0, 0, 0, 1, 0, 0]))
    dr = fourier(t, onsite(3, [0, 0, 0, 0, 0, 1]))
    ratio = -dl[2].imag / dr[2].imag
    joint = fourier(t, onsite(3, [0, 0, 0, 1, 0, ratio]))
    square = -baseline[1].real/(joint[1].real-baseline[1].real)
    return unit*np.sqrt(square), ratio


def flat_controls(mass, real_basis):
    """All-real-trigonometric lower harmonics zero, with a specified real-control span.

    The span contains three real directions. The imaginary pair has no
    independent coefficient on any field. Re d2 and Im d1 select the
    real direction. Re d1 and d0 are linear in the two squared amplitudes
    after dividing d0 by the nonzero real amplitude.
    """
    t = carrier(3, mass)
    unit = np.max(abs(t))
    t = t/unit
    cf = lambda c: fourier(t, onsite(3, c))
    baseline = cf(np.zeros(6))
    li = np.eye(6)[3]
    ri = np.eye(6)[5]
    imag = li - ri*cf(li)[2].imag/cf(ri)[2].imag
    imag /= np.max(abs(imag))
    cf_i = cf(imag)
    a2 = [cf(v)[2].real for v in real_basis]
    a1 = [(cf(v+imag)[1]-cf(v-imag)[1]).imag/2 for v in real_basis]
    coeff = np.cross(a2,a1)
    real = coeff @ real_basis
    real /= np.max(abs(real))
    cf_r = cf(real)
    det_r = np.linalg.det(onsite(3, real)).real
    mixed = np.linalg.det(onsite(3, real+imag)).real - det_r
    coeff = np.array([[(cf_r[1]-baseline[1]).real, (cf_i[1]-baseline[1]).real],
                      [det_r, mixed]])
    rhs = np.array([-baseline[1].real, det_r-cf_r[0].real])
    squares = np.linalg.solve(coeff, rhs)
    if min(squares) <= 0:
        return None
    controls = unit*(real*np.sqrt(squares[0])+imag*np.sqrt(squares[1]))
    return controls


def flat_curve(mass, amplitudes):
    """Flat-harmonic curve, parameterized by Re(kR)/max_ij|T_ij|.

    The two imaginary supports have a fixed ratio. The four real
    controls obey two linear constraints (Re d2=Im d1=0). Fix one of
    these real controls, use the remaining free real coordinate p, and
    eliminate the imaginary squared amplitude with Re d1=0. The final
    d0=0 equation is cubic in p.
    """
    t = carrier(3, mass)
    unit = np.max(abs(t))
    t = t/unit
    cf = lambda c: fourier(t, onsite(3, c))
    baseline = cf(np.zeros(6))
    axes = np.eye(6)
    imag = axes[3] - axes[5]*cf(axes[3])[2].imag / cf(axes[5])[2].imag
    imag /= max(abs(imag))
    qi = (cf(imag)[1]-baseline[1]).real
    real_axes = axes[[0,1,2,4]]
    a2 = [cf(v)[2].real for v in real_axes]
    a1 = [(cf(v+imag)[1]-cf(v-imag)[1]).imag/2 for v in real_axes]
    conditions = np.array([a2, a1, [0., 0., 0., 1.]])
    _, _, vh = np.linalg.svd(conditions, full_matrices=True)
    varied = vh[-1] @ real_axes
    fixed = (np.linalg.pinv(conditions) @ np.array([0., 0., 1.])) @ real_axes
    # f(R) = linear(R) + cubic(R) after eliminating Im(kR)^2.
    def factors(r):
        fr = cf(r)
        det_r = np.linalg.det(onsite(3, r)).real
        mixed = np.linalg.det(onsite(3, r+imag)).real - det_r
        qr = (fr[1]-baseline[1]).real
        linear = fr[0].real-det_r - baseline[1].real*mixed/qi
        cubic = det_r - qr*mixed/qi
        return linear, cubic, qr
    lf, ff, qf = factors(fixed)
    lv, vv, qv = factors(varied)
    _, plus, qp = factors(fixed+varied)
    _, minus, _ = factors(fixed-varied)
    ffv = (plus-minus)/2 - vv
    fvv = (plus+minus)/2 - ff
    amplitudes = np.asarray(amplitudes)
    companion = np.zeros((len(amplitudes), 3, 3))
    companion[:, 0, 1] = companion[:, 1, 2] = 1
    companion[:, 2, 0] = -(lf*amplitudes+ff*amplitudes**3)/vv
    companion[:, 2, 1] = -(lv+ffv*amplitudes**2)/vv
    companion[:, 2, 2] = -fvv*amplitudes/vv
    for amplitude, roots in zip(amplitudes, np.linalg.eigvals(companion)):
        for root in roots:
            if abs(root.imag)>1e-8:
                continue
            p = root.real
            qr = amplitude**2*qf + amplitude*p*(qp-qf-qv) + p**2*qv
            sq = -(baseline[1].real + qr)/qi
            if sq <= 0:
                continue
            candidate = amplitude*fixed + p*varied + np.sqrt(sq)*imag
            yield unit*candidate


def inspect(hopping, controls, units='tau'):
    n = len(hopping)
    clock = profiles(n)[0]
    scale = clock[0]**2
    controls = np.asarray(controls, float)
    if units == 'lambda2g2':
        controls = controls/scale
    elif units != 'tau':
        raise ValueError(units)
    background = onsite(n, controls)
    coef = fourier(hopping, background)
    # det(h) = sum c_j z^j + conjugate terms, j>0.
    poly = np.r_[coef[:0:-1], coef[0], coef[1:].conj()]
    roots = np.roots(poly)
    if np.max(abs(abs(roots)-1)) > 1e-5:
        return None
    angles = np.sort(np.angle(roots))
    pairs = list(combinations_with_replacement(range(2*n), 2))
    products = np.array([np.exp(1j*(angles[i]+angles[j])) for i,j in pairs])
    chords = np.abs(products[:,None]-products[None,:])
    chords[np.diag_indices_from(chords)] = np.inf
    slopes = []
    eig_residual = 0.
    for angle in angles:
        z = np.exp(1j*angle)
        h = background + z*hopping + z.conj()*hopping.T
        hp = 1j * (z*hopping - z.conj()*hopping.T)
        val, vec = np.linalg.eigh(h)
        ix = np.argmin(abs(val))
        slopes.append(float(np.vdot(vec[:,ix], hp@vec[:,ix]).real))
        eig_residual = max(eig_residual, abs(val[ix]))
    return dict(roots=angles.tolist(), pair_chord=float(np.min(chords)),
                slopes_tau=slopes, min_abs_slope_tau=min(map(abs,slopes)),
                max_eigenvalue_residual_tau=float(eig_residual),
                controls_tau=controls.tolist(),
                controls_lambda2g2=(controls*scale).tolist())
