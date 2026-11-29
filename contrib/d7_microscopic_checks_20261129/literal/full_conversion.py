"""Full Fock, exact-in-conversion coefficient of two ports on a single interface.

Use the literal word/matrix-unit routines of the calibrated leading-order
calculation. Center the all-orders-in-g answer by an exact resolvent
identity before numerical work.
"""
import argparse
import hashlib
from itertools import combinations
import json
import math
from pathlib import Path
import time

import numpy as np
import scipy
from scipy.sparse import eye
from scipy.sparse.linalg import splu

from bond_projection import (A, B, CHARGE, W, band_diagnostics, cell, largest,
                             literal_matrices, masks_of_weight, packed, physical_rules,
                             quadratic_lift, quartic_lift, unpack)


def physical_system(case, number):
    n = case["n"]
    mass = case["mass"]
    rules = physical_rules(case)
    code = masks_of_weight(2*n,number)
    columns = {b:i for i,b in enumerate(code)}
    port = {out:amp for group,pair,out,amp in rules if group=="port" and pair==(W,W)}
    words = []
    source_rows = []
    for left,right in ((A,A),(A,B),(B,A),(B,B)):
        occupation = number - (CHARGE[left]+CHARGE[right])//2
        for mask in masks_of_weight(2*n,occupation):
            for j in range(n+1):
                x = cell(n,mask,j,left)
                for k in range(n+1):
                    if j==n and k==0 and (left,right) in port:
                        source_rows.append((len(words),columns[mask],port[left,right]))
                    words.append(x+cell(n,mask>>n,k,right))
    # The orthonormal WW code endpoint amplitude alpha^2 was removed from S.
    # Hence every reduced coefficient below is *already divided* by alpha^4.
    source = np.zeros((len(words),len(code)),dtype=complex)
    for row,col,val in source_rows:
        source[row,col] = val
    data = literal_matrices(words,rules,("walk","conversion"))
    a = data["walk"] + 2*mass*eye(len(words),format="csc")
    return a,data["conversion"],source


def charge_terms(case, number, gs):
    a,c,s = physical_system(case,number)
    lu = splu(a)
    x0 = lu.solve(s)
    y1 = c @ x0
    x1 = lu.solve(y1)
    # x = C R C R S. Parity of x agrees with S, opposite to y = C R x.
    x = c @ x1
    rx = lu.solve(x)
    y = c @ rx
    k2 = -y1.conj().T @ x1
    k4 = -x.conj().T @ rx
    base_resid = max(largest(a@v-rhs)/largest(rhs) for v,rhs in ((x0,s),(x1,y1),(rx,x)))
    tail4 = {}
    tail6 = {}
    diagnostic = {}
    for g in gs:
        shifted = a+g*c
        shifted_lu = splu(shifted)
        xg = shifted_lu.solve(x)
        yg = shifted_lu.solve(y)
        # Both formulas are exact finite-g inverses. The degree-six source
        # permits an independent identity check and isolates >quartic terms.
        t4 = -x.conj().T @ xg
        t6 = -y.conj().T @ yg
        alternate = k4 + g*g*t6
        diagnostic[g] = dict(shifted_relative_residual=max(
            largest(shifted@sol-rhs)/max(largest(rhs),1e-300) for sol,rhs in ((xg,x),(yg,y))),
            normalized_tail_identity_error=largest(t4-alternate),
            odd_fifth_coefficient_max=largest(rx.conj().T@y),
            hermiticity_error=max(largest(t-t.conj().T) for t in (t4,t6)))
        tail4[g] = t4
        tail6[g] = t6
    return dict(k2=k2,k4=k4,tail4=tail4,tail6=tail6,charged_words=a.shape[0], solve=base_resid,
                per_g=diagnostic)


def split_fock(blocks,n,quartic):
    total = 2*n
    constant = blocks[0][0,0]
    one = blocks[1]-constant*np.eye(total)
    nonlinear = {}
    for q,b in enumerate(blocks):
        nonlinear[q] = b - quadratic_lift(one,constant,masks_of_weight(total,q))
    operator = max(float(np.max(abs(np.linalg.eigvalsh((v+v.conj().T)/2))))
                   for v in nonlinear.values())
    result = dict(one=one,constant=constant, nonquadratic=operator)
    if quartic:
        pairs = list(combinations(range(total),2))
        masks = masks_of_weight(total,2)
        order = [masks.index((1<<i)|(1<<j)) for i,j in pairs]
        pair_matrix = nonlinear[2][np.ix_(order,order)]
        more = []
        for q,v in nonlinear.items():
            high = v-quartic_lift(pair_matrix,pairs,masks_of_weight(total,q))
            more.append(float(np.max(abs(np.linalg.eigvalsh((high+high.conj().T)/2)))))
        result.update(pair_matrix=pair_matrix, above_quartic=max(more))
    return result


def run(case, gs, reference):
    t0 = time.monotonic()
    n = case["n"]
    assert reference["full_fock"] and reference["code_states"]==2**(2*n) and reference["inputs"]==case
    sectors = [charge_terms(case,q,gs) for q in range(2*n+1)]
    k2 = split_fock([x["k2"] for x in sectors],n,False)
    k4 = split_fock([x["k4"] for x in sectors],n,True)
    alpha4 = reference["alpha4"]
    bg = unpack(reference["physical_control_projection"]["onsite"])
    source_k2 = unpack(reference["order2"]["one_particle"])/alpha4
    source_k4 = unpack(reference["order4"]["one_particle"])/alpha4
    source_pair = unpack(reference["order4"]["quartic"])/alpha4
    output = []
    for g in gs:
        fourth = split_fock([x["tail4"][g] for x in sectors],n,False)
        sixth = split_fock([x["tail6"][g] for x in sectors],n,True)
        one = k2["one"] + g*g*fourth["one"]
        hopping = one[:n,n:]
        onsite = bg + one[:n,:n] + one[n:,n:]
        h = (onsite+onsite.conj().T)/2
        band = band_diagnostics(h,hopping,8192)
        reports = [x["per_g"][g] for x in sectors]
        output.append(dict(g=g, norm_nonquadratic_tau=g*g*fourth["nonquadratic"],
                           norm_higher_than_quartic_tau=g**4*sixth["above_quartic"],
                           nonquadratic_over_g_squared=fourth["nonquadratic"],
                           higher_than_quartic_over_g_fourth=sixth["above_quartic"],
                           degree4_one_particle_to_exact_correction_max=g**4*largest(sixth["one"]),
                           scalar_chemical_cluster_correction_tau=g*g*float(fourth["constant"].real),
                           normal_ordered_onsite=packed(h), normal_ordered_T=packed(hopping),
                           tail_onsite_over_g_squared=packed(fourth["one"][:n,:n]+fourth["one"][n:,n:]),
                           tail_T_over_g_squared=packed(fourth["one"][:n,n:]),
                           band=band, diagnostics_max={k:max(x[k] for x in reports) for k in reports[0]}))
    return dict(case=case["name"],inputs=case, physical_d=7, n=n, n_code_states=2**(2*n),
                full_fock=True, operator="coefficient of lambda^2 with carrier conversion g exact",
                energy_unit="tau=lambda^2 g^2 alpha^4, cell momentum",
                orthonormal_source_divisor="physical two-cell endpoint amplitude alpha^2",
                charged_words_by_payload_number=[x["charged_words"] for x in sectors],
                max_shift_zero_relative_residual=max(x["solve"] for x in sectors),
                k2_reference_normalized_max=largest(k2["one"]-source_k2),
                k4_reference_normalized_max=largest(k4["one"]-source_k4),
                k4_quartic_reference_normalized_max=largest(k4["pair_matrix"]-source_pair),
                k2_gaussian_norm_error=k2["nonquadratic"], k4_quartic_norm_error=k4["above_quartic"],
                k4_full_norm=k4["nonquadratic"], points=output, seconds=time.monotonic()-t0)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("cases",type=Path)
    ap.add_argument("g_table",type=Path)
    ap.add_argument("reference",type=Path)
    ap.add_argument("--output",type=Path,required=True)
    args = ap.parse_args()
    case, = json.loads(args.cases.read_text())
    gs = json.loads(args.g_table.read_text())["g"]
    ref, = json.loads(args.reference.read_text())["cases"]
    result = run(case,gs,ref)
    result.update(numpy=np.__version__,scipy=scipy.__version__,input_sha256={
        p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (args.cases,args.g_table,args.reference)})
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    for point in result["points"]:
        print(point["g"],point["band"]["detected_crossings"],point["norm_nonquadratic_tau"],
              point["diagnostics_max"],flush=True)


if __name__=="__main__":
    main()
