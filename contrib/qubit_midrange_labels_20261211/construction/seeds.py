"""Named composite seeds (local matrices) for composite.run."""
from rmicro import term

SEEDS = {
    # q=1, range 6, order 4: B hops by -4 to land next to A (factorisable: removed by counter-jets)
    'q1_W4hop6': (1, {4: [term(6, 1., {0: 'N', 1: 'C', 5: 'A'}), term(6, 1., {4: 'C', 0: 'A', 5: 'N'})]}),
    # q=3, range 7, order 4: A hops by +6 to land next to B, and mirror (B hops -6 next to A)
    'q3_W4hop6': (3, {4: [term(7, 1., {0: 'A', 6: 'C', 5: 'N'}), term(7, 1., {0: 'C', 6: 'A', 1: 'N'})]}),
    'q3_W4hop6_single': (3, {4: [term(7, 1., {0: 'A', 6: 'C', 5: 'N'})]}),
    # q=3, range 7, order 4: annihilate A and B given B's left... (N-2) and mirror
    'q3_W4ann': (3, {4: [term(7, 1., {0: 'A', 5: 'A', 6: 'N'}), term(7, 1., {0: 'N', 1: 'A', 6: 'A'})]}),
}

# q=1 quadratic composite (two order-3 jets through an adjacent-pair intermediate):
#   {x,x+5} -Wa-> {x+1,x+4,x+5} -Wb-> {x+1,x+8}
Wa_q1 = term(6, 1., {0: 'A', 1: 'C', 4: 'C', 5: 'N'})        # b_x b^dag_{x+1} b^dag_{x+4} n_{x+5}   (range 6)
Wb_q1 = term(5, 1., {0: 'A', 1: 'A', 4: 'C'})                # b_{x+4} b_{x+5} b^dag_{x+8}           (range 5)
SEEDS['q1_W3pair'] = (1, {3: [Wa_q1, Wb_q1]})
SEEDS['q1_W3a_only'] = (1, {3: [Wa_q1]})
SEEDS['q1_W3b_only'] = (1, {3: [Wb_q1]})

# q=1 quadratic composite with a 4-string intermediate (needs >= 3 default steps to be reached otherwise):
#   {x,x+5} -Wa-> {x+1, x+3,x+4,x+5,x+6} -Wb-> {x+1, x+8}
WaK_q1 = term(7, 1., {0: 'A', 1: 'C', 3: 'C', 4: 'C', 5: 'N', 6: 'C'})   # range 7
WbK_q1 = term(6, 1., {0: 'A', 1: 'A', 2: 'A', 3: 'A', 5: 'C'})            # range 6 (sites x+3..x+8)
SEEDS['q1_K3'] = (1, {3: [WaK_q1, WbK_q1]})
SEEDS['q1_K3a'] = (1, {3: [WaK_q1]})
SEEDS['q1_K3b'] = (1, {3: [WbK_q1]})

# q=1 quadratic composite, cluster K = {x+2,x+4,x+5,x+6} (Wb_K has no linear span>7 contamination):
#   {x,x+5} -Wa-> {x+1,x+2,x+4,x+5,x+6} -Wb-> {x+1,x+8}
WaC_q1 = term(7, 1., {0: 'A', 1: 'C', 2: 'C', 4: 'C', 5: 'N', 6: 'C'})   # sites x..x+6
WbC_q1 = term(7, 1., {0: 'A', 2: 'A', 3: 'A', 4: 'A', 6: 'C'})           # sites x+2..x+8
SEEDS['q1_C'] = (1, {3: [WaC_q1, WbC_q1]})
SEEDS['q1_Ca'] = (1, {3: [WaC_q1]})

# fixed-analysis version: cancel the linear (blocked one-body) contamination of WbC with the 4-string cluster jet
Wb2345_q1 = term(7, 1., {0: 'A', 1: 'A', 2: 'A', 3: 'A', 6: 'C'})          # b_{x+2} b_{x+3} b_{x+4} b_{x+5} b+_{x+8}
SEEDS['q1_C2'] = (1, {3: [WaC_q1, WbC_q1 - 3 * Wb2345_q1]})
SEEDS['q1_Cb2'] = (1, {3: [WbC_q1 - 3 * Wb2345_q1]})

def WbK(K):
    """annihilate cluster K (offsets from x), create x+8; window x+min(K)..x+8."""
    lo = min(K); fac = {s - lo: 'A' for s in K}; fac[8 - lo] = 'C'
    return term(8 - lo + 1, 1., fac)

SEEDS['q1_C3'] = (1, {3: [WaC_q1, WbK((2, 4, 5, 6)) + WbK((2, 3, 5, 6)) + WbK((2, 3, 6, 7))]})

def WbKx(K):
    """exact-pattern version of WbK: projectors (1-n) on every other site of the window."""
    lo = min(K); width = 8 - lo + 1
    fac = {s - lo: 'A' for s in K}; fac[8 - lo] = 'C'
    for j in range(width):
        fac.setdefault(j, 'E')
    return term(width, 1., fac)

WaCx_q1 = term(7, 1., {0: 'A', 1: 'C', 2: 'C', 3: 'E', 4: 'C', 5: 'N', 6: 'C'})
SEEDS['q1_C2x'] = (1, {3: [WaCx_q1, WbKx((2, 4, 5, 6)) - 3 * WbKx((2, 3, 4, 5))]})
SEEDS['q1_C3x'] = (1, {3: [WaCx_q1, WbKx((2, 4, 5, 6)) + WbKx((2, 3, 5, 6)) + WbKx((2, 3, 6, 7))]})

# q=3 two-step composite (range 7):  {x,x+5} -Wa-> {x-1, x+2,x+3,x+4,x+5} -Wb-> {x-1, x+6}
from family import cluster_op
Wa_q3 = cluster_op([0], [-1, 2, 3, 4], cond=[5])[0]      # sites x-1..x+5 (range 7), exact pattern
Wb_q3 = cluster_op([2, 3, 4, 5], [6])[0]                 # sites x+2..x+6 (range 5), exact pattern
SEEDS['q3_S'] = (3, {3: [Wa_q3, Wb_q3]})
