"""Exact sufficient-coupling test for the terminated eleven-bit selector."""

from fractions import Fraction as Q


def main():
    m = 13
    b = m + 1
    detuning = 4**15
    scalar_upper = (2 + Q(4**m, detuning)) / detuning**(2*m)
    scalar_lower = Q(2, 3 * (2*detuning + 12)**(2*(m-1)))
    assert 2 * scalar_lower > 5 * b * scalar_upper

    # Covers every |u|, |chi| <= 1, including the certified chiral controls.
    t = Q(1, 2**400)
    lam = t**5
    alpha = Q(1, 2**7000)
    assert alpha**2 == lam * t**30
    tau = lam**2 * t**2
    phi = 2 * m * tau
    r0 = 10**6 * (detuning + 23) * alpha
    v = 40 * lam + phi + r0
    assert v < Q(1, 2)
    sigma = v / (Q(1, 2) - v)
    pin = (2*phi + 12*lam*sigma + 128*lam*sigma**2 + 2*r0) / lam
    conversion = t**2 / (8*(1-t**2/4))
    eta1 = lam*(4*sigma**2 + 32*v*sigma + 8*r0)
    eta1 += 2*lam**2*(conversion + 2*sigma**2 + 2*pin)
    eta = eta1 + 40*(r0 + 64*lam*sigma**2)
    budget = 5*eta/lam**2 + 2*b*t**2
    assert budget < scalar_upper / 2

    # nu = 2F - b*kappa >= -b*kappa. Round the sufficient L0 up to a
    # compatible power-of-two cell count, without computing a large inverse.
    kappa = 5*scalar_upper
    minimum_length = max(3*b, 16*(16+b*kappa)/kappa)
    cell_power = 0
    while b * 2**cell_power < minimum_length:
        cell_power += 1
    print(f"n=11, M={m}, w=1/2, D=4^15, original scalar prescription")
    print(f"t=2^-400, |u|,|chi|<=1, fraction of B spent = {float(budget/scalar_upper):.8g}")
    print(f"All compatible rings L >= 14 * 2^{cell_power} satisfy the lower bound.")


if __name__ == "__main__":
    main()
