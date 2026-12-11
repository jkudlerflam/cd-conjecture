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
