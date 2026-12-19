"""A numerical check of the two spatial scales in the doubled free Ising sea."""
import os
for key in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
from scipy.linalg import toeplitz, svdvals
from scipy.special import xlogy


def intervals(mass, sharp, mesh=2**17):
    # The half-step grid avoids self-conjugate modes.
    k = (np.arange(mesh) + .5) * (2*np.pi/mesh) - np.pi
    h = 1 - np.exp(1j*k) + mass
    if sharp:
        h = np.where(abs(k) <= 4*abs(mass), mass - 1j*k, h)
    coeff = np.fft.fft(h/abs(h))/mesh
    # Shifting the momentum origin conjugates by a diagonal unitary.
    j = np.arange(512)
    matrix = toeplitz(coeff[j], coeff[-j])
    for size in (16, 32, 64, 128, 256, 512):
        s = svdvals(matrix[:size, :size])
        assert s.max() < 1+1e-11
        v = np.clip((1-s)/2, 0, 1)
        # Each singular value gives two complementary occupations. Halve
        # the resulting complex entropy for one physical Majorana chain.
        yield -np.sum(xlogy(v, v) + xlogy(1-v, 1-v))


if __name__ == "__main__":
    print("mass sharp   six times entropy slope on doublings 16 through 512")
    for mass in (0., 1/128, 1/32):
        for sharp in (False, True):
            data = list(intervals(mass, sharp))
            slopes = np.diff(data) * 6/np.log(2)
            print(f"{mass:9.7f} {int(sharp)}", *(f"{x:.5f}" for x in slopes))
            if not mass:
                assert np.max(abs(slopes-1)) < 0.002
            else:
                assert slopes[-1] < .05
