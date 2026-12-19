"""Read the four-term archives with their original bond geometry."""
from pathlib import Path
import numpy as np
from lower import report

ROOT = Path(__file__).resolve().parent.parent / "qubit_energy_vertex_20261219"
BRANCHES = ("even128", "even256", "odd256")


def archived(key):
    assert key in BRANCHES
    L = int(key[-3:])
    data = np.loadtxt(ROOT/f"flux_{key}.csv", delimiter=",", skiprows=1)
    assert data.shape == (27, 57)
    np.testing.assert_array_equal(data[:, :3], np.indices((3, 3, 3)).reshape(3, -1).T)
    C, H, J = data[:, 9:].reshape(27, 3, 4, 4).transpose(1, 0, 2, 3)
    np.testing.assert_array_equal(C, np.tile(C[:9], (3, 1, 1)))
    return L, (-L**2*C[:9], L**4*H, L**4*J)


if __name__ == "__main__":
    for label in BRANCHES:
        print(label)
        report(archived(label)[1])
