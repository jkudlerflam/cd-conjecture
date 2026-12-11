"""[numerical] Orbital weights |psi_j|^2 of the Fermi-point eigenvectors (mpmath dps 80). usage: MEMBER..."""
import json, sys
import mpmath as mp
from analyze import HERE
mp.mp.dps = 80
for name in sys.argv[1:]:
    d = json.loads((HERE / f"model_{name}.json").read_text()); s = json.loads((HERE / "summary.json").read_text())[name]
    T = [[mp.mpf(x) for x in r] for r in d["T_over_absT00_str"]]; n = len(T)
    u, chi = mp.mpf(d["u_over_absT00"]), mp.mpf(d["chi_over_absT00"])
    out = []
    for fp in s["fermi_points"]:
        k = mp.mpf(fp["k"]); z = mp.expj(k)
        H = mp.matrix(n, n)
        for i in range(n):
            for j in range(n):
                H[i, j] = z*T[i][j] + mp.conj(z)*T[j][i]
            H[i, i] += u
            if i+1 < n:
                H[i, i+1] += 1j*chi; H[i+1, i] -= 1j*chi
        E, Q = mp.eighe(H)
        idx = min(range(n), key=lambda a: abs(E[a]))
        wts = [float(abs(Q[j, idx])**2) for j in range(n)]
        fp["orbital_weights"] = wts
        out.append(wts)
        print(name, f"k={fp['k']:.5f} v={fp['v_over_absT00']:.3e}", " ".join(f"{x:.2e}" for x in wts))
    summ = json.loads((HERE / "summary.json").read_text()); summ[name] = s
    (HERE / "summary.json").write_text(json.dumps(summ, indent=1) + "\n")
