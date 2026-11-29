"""Record endpoint-index semantics in the actual IAS mpmath runtime."""
import argparse
import json
from pathlib import Path
import mpmath as mp


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    v = mp.matrix([1, 2, 3])
    negative = mp.matrix(3)
    negative[-1, 1] = 7
    explicit = mp.matrix(3)
    explicit[2, 1] = 7
    # repr/list extraction iterates the declared nonnegative matrix indices.
    negative_dense = [[str(negative[i, j]) for j in range(3)] for i in range(3)]
    out = dict(mpmath_version=mp.__version__, endpoint_explicit=str(v[2]),
               endpoint_negative=str(v[-1]),
               negative_set_readback=str(negative[-1, 1]),
               negative_set_dense=negative_dense,
               negative_set_matrix_norm=str(mp.norm(negative)),
               explicit_set_matrix_norm=str(mp.norm(explicit)),
               scope="API probe, not physical-model data")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(out, indent=2)+"\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
