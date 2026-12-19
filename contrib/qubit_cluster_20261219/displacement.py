"""Check the one-interval comparison used in (B), independent of ring size."""
import numpy as np
from scipy.linalg import eigvalsh
from threshold import h


def worst(n):
    ident = np.eye(n)
    lap = 2*ident - np.eye(n, k=1) - np.eye(n, k=-1)
    # On long intervals the lowest critical eigenvalue falls below roundoff.
    # The comparison includes the strictly positive s*lap.
    critical = lap @ lap + h*lap
    if n >= 2:
        critical[1, 1] -= 1/3
        critical[-2, -2] -= 1/3
    result = []
    for s in range(1, n+1):
        jump = ident[s:] - ident[:-s]
        # A displacement leaving this insertion interval may change sign.
        # Charge two per endpoint, including both ends on short intervals.
        form = jump.T @ jump + 2*(ident[:s].T@ident[:s] + ident[-s:].T@ident[-s:])
        bound = s*lap + s**2*critical
        ratio, = eigvalsh(form, bound, subset_by_index=(n-1, n-1))
        result.append((ratio, s))
    return max(result)


if __name__ == "__main__":
    print(f"h = {h:.12f}")
    for length in (1, 2, 3, 4, 8, 16, 32, 64, 128):
        value, distance = worst(length)
        print(f"n={length:3d}  max={value:.9f}  s={distance}")
