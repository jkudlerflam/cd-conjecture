"""Independent seven-letter physical word check. See README.md for units.

Do not import a logical hopping construction: assemble nearest-neighbour
matrix units in literal word bases, retaining distinct conserved charges.
"""
import argparse
from collections import defaultdict
from itertools import combinations, combinations_with_replacement, product
import hashlib
import json
import math
from pathlib import Path
import time

import numpy as np
import scipy
from scipy.optimize import brentq
from scipy.sparse import coo_matrix, eye
from scipy.sparse.linalg import splu


L0, L1, R0, R1, W, A, B = range(7)
CHARGE = (0, 2, 0, 2, 0, -1, 1)
AXES = ("mu", "eta", "kL_re", "kL_im", "kR_re", "kR_im")


def physical_rules(case):
    # Each tuple is (operator, physical input, physical output, amplitude).
    phases = case.get("walk_phases_rad", {"A": [0, 0], "B": [0, 0]})
    rules = []
    for bit in (0, 1):
        rules.append(("walk", (W, R0 + bit), (L0 + bit, W), -1))
        for name, token in (("A", A), ("B", B)):
            sign = (-1)**bit if token == A else 1
            amplitude = -sign * np.exp(1j * phases[name][bit])
            rules.append(("walk", (token, R0 + bit), (L0 + bit, token), amplitude))
    source = case.get("port", {"AB": [-1, 0], "BA": [1, 0]})
    rules.extend([
        ("port", (W, W), (A, B), complex(*source["AB"])),
        ("port", (W, W), (B, A), complex(*source["BA"])),
        ("conversion", (A, R1), (B, R0), np.exp(1j * case.get("conversion_phase_rad", 0))),
        ("kL_re", (L0, L1), (L1, L0), 1),
        ("kL_im", (L0, L1), (L1, L0), 1j),
        ("kR_re", (R0, R1), (R1, R0), 1),
        ("kR_im", (R0, R1), (R1, R0), 1j),
    ])
    return rules


def literal_invariants(rules):
    forbidden = lambda a, b: int(a in (L0, L1) and b in (R0, R1))
    bad = [0, 0, 0]
    for _, pair, target, _ in rules:
        bad[0] += int(sum(CHARGE[s] for s in pair) != sum(CHARGE[s] for s in target))
        bad[1] += int(sum(s >= W for s in pair) != sum(s >= W for s in target))
        for left, right in product(range(7), repeat=2):
            counts = [forbidden(left, a) + forbidden(a, b) + forbidden(b, right)
                      for a, b in (pair, target)]
            bad[2] += counts[0] != counts[1]
    assert bad == [0, 0, 0], bad
    return dict(physical_d=7, directed_transition_supports=2*len({(p,t) for _,p,t,_ in rules}),
                charge_violations=bad[0], head_count_violations=bad[1], grammar_violations=bad[2])


def masks_of_weight(size, number):
    if not 0 <= number <= size:
        return []
    return sorted(sum(1 << i for i in occupied) for occupied in combinations(range(size), number))


def cell(n, payload, pos, head):
    bits = [(payload >> i) & 1 for i in range(n)]
    return tuple(L0 + bit for bit in bits[:pos]) + (head,) + tuple(R0 + bit for bit in bits[pos:])


def literal_matrices(words, rules, operators, onsite=()):
    index = {word: i for i, word in enumerate(words)}
    assert len(index) == len(words)
    triplets = {tag: ([], [], []) for tag in operators}
    transitions = defaultdict(list)
    for tag, pair, out, amp in rules:
        if tag in operators and amp:
            transitions[pair].append((tag, out, amp))
            transitions[out].append((tag, pair, np.conj(amp)))
    for col, word in enumerate(words):
        for tag, letters in onsite:
            coeff = sum(letters[s] for s in word)
            if coeff:
                rows, cols, values = triplets[tag]
                rows.append(col)
                cols.append(col)
                values.append(coeff)
        for i in range(len(word)-1):
            for tag, out, amp in transitions[word[i:i+2]]:
                changed = word[:i] + out + word[i+2:]
                row = index[changed]  # A missing word is a physical leakage, which fails the check.
                rows, cols, values = triplets[tag]
                rows.append(row)
                cols.append(col)
                values.append(amp)
    return {k: coo_matrix((v,(r,c)), shape=(len(words),)*2, dtype=complex).tocsc()
            for k,(r,c,v) in triplets.items()}


def largest(a):
    return float(np.max(np.abs(a), initial=0))


def packed(a):
    return {"real": a.real.tolist(), "imag": a.imag.tolist()}


def quadratic_lift(h, constant, payloads):
    """c_i^dagger c_j in the tensor-bit basis. Bit i has JW prefix [0,i)."""
    index = {p: i for i, p in enumerate(payloads)}
    out = np.eye(len(payloads), dtype=complex) * constant
    for col, mask in enumerate(payloads):
        for j in range(len(h)):
            if not mask & (1 << j):
                continue
            partial = mask ^ (1 << j)
            parity_j = (mask & ((1 << j)-1)).bit_count()
            for i in range(len(h)):
                if not partial & (1 << i):
                    parity_i = (partial & ((1 << i)-1)).bit_count()
                    out[index[partial | (1 << i)], col] += (-1)**(parity_i+parity_j) * h[i,j]
    return out


def quartic_lift(matrix, pairs, payloads):
    """c_i^dagger c_j^dagger c_l c_k with i<j and k<l."""
    out = np.zeros((len(payloads),)*2, dtype=complex)
    index = {p:i for i,p in enumerate(payloads)}
    for col, mask in enumerate(payloads):
        for annihilate, (k, l) in enumerate(pairs):
            holes = (1 << k) | (1 << l)
            if mask & holes != holes:
                continue
            partial = mask ^ holes
            # For ordered pairs, the two signs reduce to the parity strictly between endpoints.
            between_kl = ((1 << l)-1) ^ ((1 << (k+1))-1)
            parity_kl = (partial & between_kl).bit_count()
            for create, (i, j) in enumerate(pairs):
                added = (1 << i) | (1 << j)
                if partial & added:
                    continue
                between_ij = ((1 << j)-1) ^ ((1 << (i+1))-1)
                parity_ij = (partial & between_ij).bit_count()
                out[index[partial | added], col] += (-1)**(parity_ij+parity_kl) * matrix[create, annihilate]
    return out


def controls(case):
    background = case["background"]
    if background == "published_n3":
        assert case["n"] == 3
        u = (5 - math.sqrt(5))/20
        eta = .008456 * (5 - math.sqrt(5))
        z0, z1 = (-22573+2j)*1e-6, (12062+4j)*1e-6
        left = (.5*z0-u*z1)/(.25-u*u)
        right = (.5*z1-u*z0)/(.25-u*u)
        return dict(zip(AXES, [-.033668-eta/2, eta, left.real, left.imag, right.real, right.imag]))
    if set(background) != set(AXES):
        raise ValueError("Use all six physical controls " + ", ".join(AXES))
    return background


def project_background(n, v, rules, coefficients, full):
    one = [1 << i for i in range(n)]
    payloads = sorted(range(2**n)) if full else [0] + one
    words = [cell(n, bits, j, W) for bits in payloads for j in range(n+1)]
    code = coo_matrix((np.tile(v, len(payloads)), (np.arange(len(words)),
                      np.repeat(np.arange(len(payloads)), n+1))),
                      shape=(len(words),len(payloads))).tocsc()
    physical = literal_matrices(words, rules, AXES, onsite=[
        ("mu", (0, 1, 0, 1, 0, 0, 0)), ("eta", (0, 1, 0, 0, 0, 0, 0))])
    indices = [payloads.index(b) for b in one]
    total = np.zeros((n, n), dtype=complex)
    residuals = {}
    axes = {}
    for key, matrix in physical.items():
        projected = (code.conj().T @ matrix @ code).toarray()
        h = projected[np.ix_(indices,indices)]
        residuals[key] = largest(projected - quadratic_lift(h, 0, payloads))
        axes[key] = h
        total += coefficients[key] * h
    return total, dict(code_states=len(payloads), gram_error=largest((code.conj().T @ code).toarray() -
                       np.eye(len(payloads))), full_fock=full, lift_residuals=residuals,
                       p=np.diag(axes["eta"]).real.tolist(), ell=np.diag(axes["kL_re"], 1).real.tolist(),
                       r=np.diag(axes["kR_re"], 1).real.tolist(), onsite=packed(total))


def charge_block(n, number, v, rules, mass, need_fourth):
    # WW vacuum has integer charge 2*number; AA and BB carry -2 and +2.
    # Opening the exterior boundaries is equivalent here to fixed inert R0 and L0 guards.
    cell_size = n + 1
    num_clocks = cell_size**2
    modes = 2*n
    code_masks = masks_of_weight(modes, number)
    words = []
    for left, right in ((W,W), (A,A), (A,B), (B,A), (B,B)):
        occupation = number - (CHARGE[left]+CHARGE[right])//2
        for mask in masks_of_weight(modes, occupation):
            x = [cell(n, mask, j, left) for j in range(cell_size)]
            y = [cell(n, mask >> n, j, right) for j in range(cell_size)]
            words.extend(a+b for a in x for b in y)
    nv = num_clocks * len(code_masks)
    generated = literal_matrices(words, rules, ("walk","conversion","port"))
    clock_energy = -4 * math.cos(math.pi/(n+2))
    # H0_exc-E0 = walks + (2 Delta-E0) I = walks+2 mass I.
    A0 = generated["walk"][nv:,nv:] + 2*mass*eye(len(words)-nv, format="csc")
    C = generated["conversion"][nv:,nv:]
    code = coo_matrix((np.tile(np.kron(v,v), len(code_masks)), (np.arange(nv),
                       np.repeat(np.arange(len(code_masks)), num_clocks))),
                       shape=(nv, len(code_masks))).tocsc()
    source = (generated["port"][nv:,:nv] @ code).toarray()
    lu = splu(A0)
    charges = [sum(CHARGE[letter] for letter in word) for word in words]
    assert min(charges) == max(charges) == 2*number
    diagonal_source = (code.conj().T @ generated["port"][:nv,:nv] @ code).toarray()
    diagnostics = dict(number=number, vacuum_words=nv, excited_words=len(words)-nv,
                       payloads=len(code_masks), physical_leaks=0,
                       gram_error=largest((code.conj().T @ code).toarray()-np.eye(len(code_masks))),
                       h0_code_error=largest((generated["walk"][:nv,:nv] @ code-clock_energy*code).data),
                       first_order_port=largest(diagonal_source), hermiticity_error=max(
                           largest((h-h.conj().T).data) for h in generated.values()))
    solves = []
    def solve(rhs):
        x = lu.solve(rhs)
        solves.append(largest(A0@x-rhs) / max(largest(rhs), 1e-300))
        return x
    x0 = solve(source)
    y1 = C @ x0
    x1 = solve(y1)
    results = {0:-source.conj().T @ x0, 1:x0.conj().T @ y1, 2:-y1.conj().T @ x1}
    if need_fourth:
        y2 = C @ x1
        x2 = solve(y2)
        results.update({3:x1.conj().T @ y2, 4:-y2.conj().T @ x2})
    diagnostics["relative_solve_residuals"] = solves
    return results, diagnostics


def fock_check(n, blocks, numbers, order):
    modes = 2*n
    vacuum = blocks[0][order][0,0]
    h = blocks[1][order] - vacuum*np.eye(modes)
    pieces = {}
    for number in numbers:
        exact = blocks[number][order]
        pieces[number] = exact - quadratic_lift(h, vacuum, masks_of_weight(modes, number))
    output = dict(scalar=[vacuum.real, vacuum.imag], one_particle=packed(h),
                  quadratic_lift_error=max(largest(x) for x in pieces.values()),
                  sector_nonquadratic_norm_max=max(float(np.linalg.norm(x,2)) for x in pieces.values()))
    if order == 4 and 2 in numbers:
        pairs = list(combinations(range(modes), 2))
        sorted_pairs = masks_of_weight(modes, 2)
        indices = [sorted_pairs.index((1 << i) | (1 << j)) for i,j in pairs]
        interaction = pieces[2][np.ix_(indices,indices)]
        output["quartic"] = packed(interaction)
        output["two_particle_quartic_norm"] = float(np.linalg.norm(interaction,2))
        output["quadratic_plus_quartic_lift_error"] = max(largest(
            pieces[k]-quartic_lift(interaction, pairs, masks_of_weight(modes, k))) for k in numbers)
    return h, output


def band_diagnostics(onsite, hopping, mesh):
    def symbol(k):
        piece = np.exp(1j*k)*hopping
        return onsite + piece + piece.conj().T
    grid = np.linspace(-math.pi, math.pi, mesh+1)
    piece = np.exp(1j*grid[:,None,None])*hopping
    values = np.linalg.eigvalsh(onsite[None,:,:]+piece+piece.conj().transpose(0,2,1))
    roots = []
    for band in range(len(onsite)):
        for i in np.nonzero(np.signbit(values[:-1,band]) != np.signbit(values[1:,band]))[0]:
            k = brentq(lambda x: np.linalg.eigvalsh(symbol(x))[band], grid[i],grid[i+1],
                       xtol=2e-14)
            eigenvalues, vectors = np.linalg.eigh(symbol(k))
            vec = vectors[:,band]
            d = 1j*np.exp(1j*k)*hopping
            roots.append((k, band, float(np.vdot(vec,(d+d.conj().T)@vec).real),
                          abs(eigenvalues[band]), float(np.min(np.abs(np.delete(eigenvalues,band)),
                          initial=np.inf)) if len(onsite)>1 else None))
    roots.sort()
    momenta = [item[0] for item in roots]
    sums = [np.exp(1j*(a+b)) for a,b in combinations_with_replacement(momenta,2)]
    return dict(mesh_intervals=mesh, roots=roots, detected_crossings=len(roots),
                min_abs_slope_tau=min((abs(x[2]) for x in roots),default=None),
                pair_sum_chord_min=min((abs(a-b) for a,b in combinations(sums,2)),default=None))


def run(case):
    started = time.monotonic()
    n = case["n"]
    mass = case["mass"]
    if mass <= 2*math.cos(math.pi/(n+2)):
        raise ValueError("The common-gap construction requires Delta > 0")
    v = np.sqrt(2/(n+2)) * np.sin(np.pi*np.arange(1,n+2)/(n+2))
    alpha4 = v[0]**4
    rules = physical_rules(case)
    invariants = literal_invariants(rules)
    coeff = controls(case)
    full = case["charges"] == "full"
    numbers = list(range(2*n+1)) if full else sorted(case["charges"])
    if not {0,1}.issubset(numbers) or len(numbers)!=len(set(numbers)) or max(numbers)>2*n:
        raise ValueError("Distinct charge indices from 0 to 2n, including 0 and 1, are required")
    onsite, projected = project_background(n, v, rules, coeff, full)
    blocks = {}
    diagnostics = []
    for number in numbers:
        blocks[number], record = charge_block(n, number, v, rules, mass, case["fourth"])
        diagnostics.append(record)
    h, order2 = fock_check(n, blocks, numbers, 2)
    t = h[:n,n:]/alpha4
    shifts = (h[:n,:n]+h[n:,n:])/alpha4
    if "skip_band_scan_reason" in case:
        root = dict(detected_crossings=None, skip_reason=case["skip_band_scan_reason"])
    else:
        root = band_diagnostics(onsite+shifts, t, case.get("momentum_mesh", 4096))
    output = dict(case=case["name"], inputs=case, units="walk=1, raw coefficients per lambda^2 g^r",
                  controls_tau=coeff, alpha4=alpha4, Delta=mass-2*math.cos(math.pi/(n+2)),
                  local=invariants, physical_control_projection=projected, charge_blocks=diagnostics,
                  code_states=sum(x["payloads"] for x in diagnostics), full_fock=full,
                  even_port_only=True, order2=order2, T_over_alpha4=packed(t),
                  combined_onsite_over_alpha4=packed(shifts), band=root)
    const = blocks[0][0][0,0]
    output["order0_scalar_error"] = max(largest(x[0]-const*np.eye(len(x[0]))) for x in blocks.values())
    output["odd_order_1_max"] = max(largest(x[1]) for x in blocks.values())
    if case["fourth"]:
        h4, order4 = fock_check(n, blocks, numbers, 4)
        output["order4"] = order4
        output["T4_over_alpha4"] = packed(h4[:n,n:]/alpha4)
        output["combined_onsite4_over_alpha4"] = packed((h4[:n,:n]+h4[n:,n:])/alpha4)
        output["odd_order_3_max"] = max(largest(x[3]) for x in blocks.values())
    output["elapsed_seconds"] = time.monotonic()-started
    return output


def unpack(obj):
    return np.array(obj["real"])+1j*np.array(obj["imag"])


def compare_old(record, raw):
    original = json.loads(raw.read_bytes())[0]["two_cell"]
    prior = unpack(original["T_divided_by_alpha4"])
    q4 = unpack(original["h4_quartic"])
    return dict(reference_file=raw.name, reference_sha256=hashlib.sha256(raw.read_bytes()).hexdigest(),
                T_over_alpha4_error=largest(unpack(record["T_over_alpha4"])-prior),
                quartic_cluster_raw_error=largest(unpack(record["order4"]["quartic"])-q4))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cases",type=Path)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--n3-reference",type=Path)
    args = parser.parse_args()
    table = json.loads(args.cases.read_text())
    records = []
    for case in table:
        record = run(case)
        if args.n3_reference and case["name"] == "published_n3":
            record["comparison_to_20261128"] = compare_old(record, args.n3_reference)
        records.append(record)
        print(case["name"], "code_states",record["code_states"],"crossings",
              record["band"]["detected_crossings"],"seconds",round(record["elapsed_seconds"],3),flush=True)
    output = dict(numpy=np.__version__, scipy=scipy.__version__, cases=records)
    args.output.write_text(json.dumps(output,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
