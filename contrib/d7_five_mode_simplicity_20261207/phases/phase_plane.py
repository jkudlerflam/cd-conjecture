"""Physical Bloch determinant on the entire two-phase plane at fixed real controls.

Python 3 and python-flint 0.9.  For j >= 0, the coefficient of
u^a v^b z^j is real when a+b is even and imaginary when a+b is odd.
Return its real or imaginary part, respectively, enclosed with Arb.
"""
import json
from pathlib import Path
import sys

from flint import acb, acb_mat, arb, arb_mat, ctx

SEVEN = Path(__file__).resolve().parents[2] / "d7_seven_bit_retuning_20261203"
sys.path.insert(0, str(SEVEN / "certificate"))
from certify import physical_matrices, real_value


def center():
    data = json.loads((SEVEN / "witnesses" / "five_modes.json").read_text())
    return {**data, "kappaL": [data["kappaL"][0], "0"],
            "kappaR": [data["kappaR"][0], "0"]}


def phase_terms(data):
    n = data["n"]
    m, t = physical_matrices(data)
    def unit(rail):
        perturbed = {**data, rail: [data[rail][0], "1"]}
        return physical_matrices(perturbed)[0] - m
    left, right = unit("kappaL"), unit("kappaR")
    # det(i(u B_L + v B_R)) = 0 for an odd real antisymmetric matrix.
    # Hence total phase degree is at most n-1; each (a,b) coefficient
    # has Laurent support |j| <= n-a-b by determinant multilinearity.
    nodes = list(range(-(n//2), n//2+1))
    index = range(n)
    vandermonde = arb_mat([[arb(x)**k for k in index] for x in nodes])
    inverse = acb_mat(vandermonde.inv())
    z = acb((2*arb.pi()/(2*n+1)).cos(), (2*arb.pi()/(2*n+1)).sin())
    energies = []
    for k in range(2*n+1):
        phase = z**k
        h = m + phase*t + phase.conjugate()*t.transpose()
        vals = acb_mat([[real_value((h+u*left+v*right).det())
                         for v in nodes] for u in nodes])
        energies.append(inverse * vals * inverse.transpose())
    result = {}
    for j in range(n+1):
        powers = [(z.conjugate()**(k*j))/(2*n+1) for k in range(2*n+1)]
        for a in index:
            for b in index:
                coeff = sum(p*mat[a,b] for p,mat in zip(powers,energies))
                if a+b > min(n-1, n-j):
                    if not coeff.contains(0):
                        raise ArithmeticError("unexpected determinant support")
                    continue
                if (a+b) % 2:
                    if not coeff.real.contains(0):
                        raise ArithmeticError("unexpected real component")
                    part = coeff.imag
                else:
                    if not coeff.imag.contains(0):
                        raise ArithmeticError("unexpected imaginary component")
                    part = coeff.real
                # The constant Laurent coefficient is real.
                if j == 0 and (a+b) % 2:
                    if not part.contains(0):
                        raise ArithmeticError("unexpected imaginary constant")
                else:
                    result[j,a,b] = part
    if not abs(result[n,0,0]) > 0:
        raise ArithmeticError("the extreme Laurent harmonic is unresolved")
    if not (result[n,0,0] - t.det()).contains(0):
        raise ArithmeticError("the extreme Laurent harmonic differs from det(T)")
    # Off-grid phases check both interpolation variables and the
    # real/imaginary convention away from the sampled momenta.
    for u,v,phase in [(arb(1)/3,-arb(1)/7,acb(3,4)/5),
                      (-arb(1)/20,arb(7)/30,acb(5,-12)/13)]:
        fourier = [acb(0) for j in range(n+1)]
        for (j,a,b), value in result.items():
            part = acb(0,value) if (a+b) % 2 else acb(value)
            fourier[j] += part * u**a * v**b
        rebuilt = fourier[0].real + 2*sum((fourier[j]*phase**j).real for j in range(1,n+1))
        direct = real_value((m+u*left+v*right+phase*t+phase.conjugate()*t.transpose()).det())
        if not (rebuilt-direct).contains(0):
            raise ArithmeticError("held-out physical determinant disagrees")
    return result
