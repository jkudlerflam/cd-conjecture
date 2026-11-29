"""Bounded reproduction of the old all-n mp endpoint behavior, without edits.

Run both the existing source and an in-memory one-line explicit-index
correction. Record version, source hashes, failures and corrected root data.
"""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import argparse
import hashlib
import importlib.util
import inspect
import json
from pathlib import Path
import sys
import time
import traceback
import mpmath as mp


def attempt(function):
    start = time.monotonic()
    try:
        value = function()
        return dict(passed=True, result=value, runtime_seconds=time.monotonic()-start)
    except Exception as exc:
        return dict(passed=False, exception_type=type(exc).__name__, message=str(exc),
                    traceback=traceback.format_exc(), runtime_seconds=time.monotonic()-start)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-dir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    source = args.source_dir.resolve()
    sys.path.insert(0, str(source))
    spec = importlib.util.spec_from_file_location("prior_all_n_checks_audit", source/"checks.py")
    old = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(old)
    started = time.monotonic()
    v = mp.matrix([1, 2, 3]); H = mp.matrix(3); H[-1, 1] = 7
    record = dict(scope="mpmath compatibility reproduction; no edit to prior sources",
                  mpmath_version=mp.__version__,
                  source_hashes={str(source/name): hashlib.sha256((source/name).read_bytes()).hexdigest()
                                 for name in ("checks.py", "checks.json", "model.py", "response.py", "moments.py")},
                  endpoint_probe=dict(explicit=str(v[2]), negative=str(v[-1]),
                                      negative_set_readback=str(H[-1, 1]),
                                      negative_set_declared_matrix=H.tolist()))
    original = inspect.getsource(old.mp_blocks)
    needle = "H[-1, n], H[n, -1]"
    replacement = "H[s-1, n], H[n, s-1]"
    if original.count(needle) == 1:
        negative = original
        fixed = original.replace(needle, replacement)
        record["current_source_indexing"] = "negative; original buggy source"
        record["negative_index_test_is_reconstituted"] = False
    else:
        assert original.count(replacement) == 1
        fixed = original
        negative = original.replace(replacement, needle)
        record["current_source_indexing"] = "explicit positive; corrected source"
        record["negative_index_test_is_reconstituted"] = True
    negative_namespace = dict(old.__dict__)
    exec(compile(negative, "<negative-index-compatibility-copy>", "exec"), negative_namespace)
    original_fn = negative_namespace["mp_blocks"]
    old.mp_blocks = original_fn
    record["old_high_precision_roots"] = attempt(old.high_precision_roots)
    namespace = dict(old.__dict__)
    exec(compile(fixed, "<explicit-index-audit-copy>", "exec"), namespace)
    corrected_fn = namespace["mp_blocks"]
    mp.mp.dps = 70
    _, oldM = original_fn(2, mp.mpf(20), mp.mpf('.5'), mp.mpf(4), mp.mpf('.00001'))
    _, newM = corrected_fn(2, mp.mpf(20), mp.mpf('.5'), mp.mpf(4), mp.mpf('.00001'))
    record["loop_response_probe"] = dict(old_onsite_norm=mp.nstr(mp.norm(oldM), 70),
                                          corrected_onsite_norm=mp.nstr(mp.norm(newM), 70))
    old.mp_blocks = corrected_fn
    record["in_memory_patch"] = dict(before=needle, after="H[s-1, n], H[n, s-1]",
                                      corrected_function_sha256=hashlib.sha256(fixed.encode()).hexdigest())
    record["corrected_high_precision_roots"] = attempt(old.high_precision_roots)
    saved = json.loads((source/"checks.json").read_text())["high_precision_roots"]
    corrected = record["corrected_high_precision_roots"]
    if corrected["passed"]:
        rows = []
        for a, b in zip(saved["checks"], corrected["result"]["checks"]):
            rows.append(dict(eta=a["eta"],
                             maximum_printed_root_difference=mp.nstr(max(abs(mp.mpf(x)-mp.mpf(y))
                                  for x, y in zip(a["roots"], b["roots"])), 70),
                             saved_delta4=a["delta4"], corrected_delta4=b["delta4"]))
        record["saved_vs_corrected"] = rows
    record["runtime_seconds"] = time.monotonic()-started
    args.output.parent.mkdir(parents=True, exist_ok=True)
    # The negative setter probe contains mpf values; encode them explicitly.
    args.output.write_text(json.dumps(record, indent=2, default=str)+"\n")
    print(json.dumps({k: record[k] for k in ("mpmath_version", "loop_response_probe", "runtime_seconds")}, indent=2))
    print("old passed", record["old_high_precision_roots"]["passed"],
          "corrected passed", corrected["passed"], flush=True)


if __name__ == "__main__":
    main()
