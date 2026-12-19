"""Compare (1) to direct integration as the two crossing pairs coalesce."""
import numpy as np


def verify():
    rng = np.random.default_rng(4102)
    r = np.linalg.qr(rng.normal(size=(4, 4)))[0]
    s = r@np.diag([.35, .83, 1.4, 2.2])@r.T
    root = r@np.diag(1/np.sqrt([.35, .83, 1.4, 2.2]))@r.T
    a0 = rng.normal(size=(4, 4))
    theta = np.linspace(-np.pi, np.pi, 2**18, endpoint=False)
    temps = np.array([.16, .08, .04, .02])
    for gap in [0., 1.e-6, .01, .4]:
        a = gap*(a0-a0.T)
        d = 1j*root@a@root
        w, g = np.linalg.eigh(d)
        v = np.diag(g.conj().T@np.linalg.inv(s)@g).real
        theory = np.pi*np.sum(v/np.sqrt(1+w*w))/48
        t = s+a
        z = np.exp(1j*theta)[:, None, None]
        e = np.linalg.eigvalsh(2j*(z*t-z.conj()*t.T))
        ratios = np.array([np.mean(np.sum(np.log1p(np.exp(-abs(e)/x)), axis=1))/(2*x)
                           for x in temps])
        # Linear extrapolation in x squared using the final two temperatures.
        est = (4*ratios[-1]-ratios[-2])/3
        print("gap parameter", gap, "trace", f"{theory:.9f}", "ratios",
              *(f"{y:.9f}" for y in ratios), "extrapolated error", f"{est-theory:.3g}")
        assert abs(est-theory) < 2e-5 and abs(ratios[-1]-theory) < 5e-4


if __name__ == "__main__":
    verify()
