"""Exact finite-order open-three-cell and M=3 ring K4 from pair solves.

No n=2 three-cell literal inverse is formed.  A bounded n=1 three-cell
check independently validates the endpoint-factorized formula against the
complete literal canonical coefficient.  The n=2 result uses finite g
exactly and retains the entire 64-dimensional Fock matrix.
"""
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

from pathlib import Path
import hashlib
import json
import sys
import time
import numpy as np
import scipy.linalg as la

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
PREVIOUS = REPO / "contrib/markerless_uniform_matching_20261118"
sys.path.insert(0, str(PREVIOUS))
from cluster import Cluster, fock_extract  # noqa: E402


def norm(A):
    return float(la.norm(A, 2))


def centered(A):
    return A - A[0, 0] * np.eye(len(A))


def anti(A, B):
    return A @ B + B @ A


def embed(A, sites, cells, local):
    """Physical tensor embedding, retaining the oriented order of sites."""
    sites = list(sites)
    perm = sites + [j for j in range(cells) if j not in sites]
    tensor = np.kron(A, np.eye(local ** (cells - len(sites))))
    tensor = tensor.reshape([local] * (2*cells))
    axes = [perm.index(j) for j in range(cells)]
    axes += [cells + perm.index(j) for j in range(cells)]
    return tensor.transpose(axes).reshape(local**cells, local**cells)


def local_data(n, params, chi):
    pair = Cluster(n, 2, params)
    VP = (pair.V @ pair.P).toarray()
    X = pair.R(VP)
    B = (VP.conj().T @ X)
    A = X.conj().T @ X
    B = (B+B.conj().T)/2
    A = (A+A.conj().T)/2
    parts = pair.coefficients(field_scale=chi)
    single = Cluster(n, 1, params)
    single_parts = single.coefficients(field_scale=chi)
    h = -params["q"] * (np.eye(n+1, k=1)+np.eye(n+1, k=-1))
    h[0, 0] = -1.
    eig, clock_vectors = la.eigh(h)
    gaps = eig-eig[0]
    trace_R = float(sum(1/gap for gap in gaps[1:]))
    endpoint_R_pair = sum(
        abs(clock_vectors[n, i])**2 * abs(clock_vectors[0, j])**2 / (gaps[i]+gaps[j])
        for i in range(n+1) for j in range(n+1) if (i, j) != (0, 0))
    alpha = pair.v[0]*pair.v[n]
    zeta = alpha**2
    s = float(endpoint_R_pair/zeta)
    R = la.inv(h-eig[0]*np.eye(n+1)+np.outer(pair.v,pair.v))-np.outer(pair.v,pair.v)
    r_direct = float(R[0,n]/alpha)
    port4_factorized = -s*(B@B)+anti(A,B)/2
    port4_error = norm(port4_factorized-parts["port4"])
    assert abs(r_direct+trace_R) < 1e-10
    assert port4_error < 1e-11*max(norm(parts["port4"]),1e-100)
    return dict(n=n, params=params, chi=chi, pair=pair, B=B, A=A,
                parts=parts, single_parts=single_parts, alpha=alpha, zeta=zeta,
                trace_R=trace_R, s=s, r_direct=r_direct,
                port4_factorized=port4_factorized, port4_error=port4_error)


def build_three(data, periodic):
    n, local, chi = data["n"], 2**data["n"], data["chi"]
    edges = [(0,1),(1,2)] + ([(2,0)] if periodic else [])
    Bs = [embed(data["B"], edge, 3, local) for edge in edges]
    As = [embed(data["A"], edge, 3, local) for edge in edges]
    connected = np.zeros_like(Bs[0])
    connected_terms = []
    for a in range(len(edges)):
        for b in range(a+1,len(edges)):
            term = data["trace_R"]*anti(Bs[a],Bs[b])
            term += anti(As[a],Bs[b])/2+anti(As[b],Bs[a])/2
            connected += term
            connected_terms.append(term)
    port_edge_sum = sum(embed(data["port4_factorized"], edge, 3, local) for edge in edges)
    mixed_sum = chi*sum(embed(data["parts"]["mixed"], edge, 3, local) for edge in edges)
    field2_sum = chi**2*sum(embed(data["single_parts"]["field2"], [site], 3, local) for site in range(3))
    field1_sum = sum(embed(data["single_parts"]["K2"], [site], 3, local) for site in range(3))
    K2 = -sum(Bs)+field1_sum
    K4 = port_edge_sum+connected+mixed_sum+field2_sum
    return dict(K2=K2,K4=K4,connected=connected,connected_terms=connected_terms,
                port_edge_sum=port_edge_sum,mixed_sum=mixed_sum,field2_sum=field2_sum)


def literal_n1_check():
    n=1
    params=dict(q=.21,w=.4,D=2.,Delta=3.,g=.13,td=.08,
                phiA=np.pi/(2*n),phiB=0.,psiA=np.pi,psiB=np.pi/2)
    chi=.2  # Diagnostic field makes spectator cancellation visible.
    data=local_data(n,params,chi)
    formula=build_three(data,False)
    full=Cluster(n,3,params)
    terms=full.coefficients(field_scale=chi)
    mixed_disconnected=terms["mixed"]-embed(data["parts"]["mixed"],[0,1],3,2)-embed(data["parts"]["mixed"],[1,2],3,2)
    field_disconnected=terms["field2"]-sum(embed(data["single_parts"]["field2"],[site],3,2) for site in range(3))
    inclusion=terms["K4"]-embed(data["parts"]["K4"],[0,1],3,2)-embed(data["parts"]["K4"],[1,2],3,2)
    inclusion+=chi**2*embed(data["single_parts"]["field2"],[1],3,2)
    errors=dict(K2=norm(formula["K2"]-terms["K2"]),
                K4=norm(formula["K4"]-terms["K4"]),
                connected_inclusion_exclusion=norm(inclusion-formula["connected"]),
                mixed_three_cell_connected=norm(mixed_disconnected),
                field_two_cell_connected=norm(field_disconnected),
                factorized_edge_port4=data["port4_error"],
                endpoint_trace_identity=abs(data["r_direct"]+data["trace_R"]))
    assert max(errors.values()) < 1e-12
    return dict(n=n,parameters=params,chi=chi,literal_states=len(full.states),errors=errors,
                connected_norm=norm(formula["connected"]),
                connected_centered_norm=norm(centered(formula["connected"])))


def summarize(H,modes):
    f=fock_extract(H,modes)
    return dict(full_operator_norm=norm(H),vacuum_scalar=float(H[0,0].real),
                centered_operator_norm=norm(centered(H)),
                quadratic_one_particle_norm=norm(f["quadratic"]),
                quartic_full_Fock_norm=norm(f["quartic_operator"]),
                higher_body_full_Fock_norm=norm(f["higher"]),
                hermiticity_error=norm(H-H.conj().T))


def main():
    start=time.monotonic()
    independent=literal_n1_check()
    source=HERE.parent/"matching/d_team_point.json"
    point=json.loads(source.read_text())
    data=local_data(point["n"],point["parameters"],point["chi"])
    opn=build_three(data,False)
    ring=build_three(data,True)
    arrays={"pair_B":data["B"],"pair_A":data["A"],
            "pair_port4":data["port4_factorized"],"pair_mixed":data["parts"]["mixed"],
            "single_field2":data["single_parts"]["field2"]}
    for prefix,result in (("open",opn),("ring",ring)):
        for name,value in result.items():
            if name=="connected_terms":
                continue
            arrays[f"{prefix}_{name}"]=value
            arrays[f"{prefix}_{name}_centered"]=centered(value)
    np.savez_compressed(HERE/"connected_fourth_matrices.npz",**arrays)
    # Actual finite-g pair gap lower bound from Team D's existing carrier check.
    G=point["charged_pair_gap_lower_bound"]
    simple_bound=8*data["zeta"]**2*(data["trace_R"]/G**2+1/G**3)
    norm_bound=2*norm(data["B"])**2*data["trace_R"]+2*norm(data["A"])*norm(data["B"])
    edge_local_norm=norm(centered(data["port4_factorized"]+point["chi"]*data["parts"]["mixed"]))
    triple_local_norm=norm(centered(opn["connected"]))
    site_local_norm=point["chi"]**2*norm(centered(data["single_parts"]["field2"]))
    local_C4=2*edge_local_norm+3*triple_local_norm+site_local_norm
    v2=point["finite_g_vacuum_extracted_quadratic"]["vhat_min"]
    output={
        "status":"exact finite-order finite-g K4 algebra; numerical 16/64-dimensional matrices, not an IR theorem",
        "n":point["n"],"physical_d":9,"parameters":point["parameters"],"chi":point["chi"],
        "normalization":"H_eff=lambda^2 K2+lambda^4 K4+O(lambda^6); raw matrices use the same positive-overlap frame as Team D",
        "periodic_winding_scope":"M3 has no new three-edge term at order4 and no odd orders; M2 and M4 exceptions are separate",
        "ring_Fock_decomposition_warning":"The global six-mode CAR decomposition of a physical periodic tensor operator includes wrapping Jordan-Wigner parity strings. Its quartic/higher split is not a bulk local-degree classification; use the full ring matrix/norm for matching.",
        "scalar_warning":"Raw positive B and A matrices, including their vacuum scalars, are required before products are formed; scalar subtraction is applied only to the completed K2/K4 matrices.",
        "local_pair_literal_states":len(data["pair"].states),
        "n2_full_three_cell_inverse_formed":False,
        "independent_n1_full_three_cell_check":independent,
        "clock":{"zeta":data["zeta"],"trace_R":data["trace_R"],
                 "r_direct":data["r_direct"],"edge_s":data["s"]},
        "pair_factorized_port4_error":data["port4_error"],
        "open_connected_bounds":{"G_lower":G,"source_bound":simple_bound,
                                 "actual_A_B_norm_bound":norm_bound},
        "bulk_unweighted_local_K4_budget":{
            "edge_port_plus_mixed_centered_norm":edge_local_norm,
            "open_triple_connected_centered_norm":triple_local_norm,
            "site_field_square_centered_norm":site_local_norm,
            "local_C4":local_C4,
            "formula":"2 edge norms + 3 connected triple norms + 1 field-square site norm; bulk connected-support norm, not a ring-global norm",
            "smallest_vacuum_extracted_K2_speed_per_lambda2":v2,
            "ratios_to_vacuum_extracted_speed":[dict(lam=lam,ratio=lam**2*local_C4/v2) for lam in point["trial_lambdas"]],
            "scope":"Finite-order full-Fock local norm; no CAR coefficient conversion, dressed velocity or RG bound is asserted."},
        "open":{name:summarize(value,6) for name,value in opn.items() if name!="connected_terms"},
        "ring":{name:summarize(value,6) for name,value in ring.items() if name!="connected_terms"},
        "matrix_archive":"connected_fourth_matrices.npz",
        "physical_trials":[dict(lam=lam,
            ring_K4_centered_norm=lam**4*norm(centered(ring["K4"])),
            ring_connected_centered_norm=lam**4*norm(centered(ring["connected"])),
            open_connected_centered_norm=lam**4*norm(centered(opn["connected"])))
            for lam in point["trial_lambdas"]],
        "source_sha256":{str(path.relative_to(REPO)):hashlib.sha256(path.read_bytes()).hexdigest()
                         for path in (source,Path(__file__),PREVIOUS/"cluster.py",PREVIOUS.parent/"markerless_all_n_20261118/model.py")},
        "runtime_seconds":time.monotonic()-start,
    }
    (HERE/"connected_fourth.json").write_text(json.dumps(output,indent=2)+"\n")
    print(json.dumps({"runtime_seconds":output["runtime_seconds"],"n1_check":independent,
                      "clock":output["clock"],"open_connected":output["open"]["connected"],
                      "ring_K4":output["ring"]["K4"],"physical_trials":output["physical_trials"]},indent=2))


if __name__=="__main__":
    main()
