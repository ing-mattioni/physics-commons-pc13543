"""Solver quality behind claims 1-3 of Section 6: what the logs do not show.

Runs the same batches as rerun_section6.py and, for every semidefinite program, records which solver gave the
value (the scripts fall back silently from Clarabel to SCS), the status and the largest violation of the
constraints, recomputed from the returned matrices (equalities: absolute error; cones: most negative eigenvalue).

    python -I -X utf8 solver_check.py [batch ...]      batches: s7d3 s7d4 s8 s9d3 s9d4 s10 s5 (default: all)
"""
import contextlib
import io
import os
import sys
import time
import warnings

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "numerics") if os.path.isdir(os.path.join(HERE, "numerics")) else HERE)

import cvxpy as cp  # noqa: E402
import numpy as np  # noqa: E402

import mezzo_mappe_positive as s8  # noqa: E402
import mezzo_schema as s7  # noqa: E402
import mezzo_schema_nonproiettive as s9  # noqa: E402
import test_rumore_DFK as s5  # noqa: E402
import vicino_imparziale as s10  # noqa: E402

DFK = ["3 25 3 3", "3 25 3 4", "3 25 4 4", "3 25 5 5", "3 25 3 9", "3 25 9 9", "4 15 4 4", "4 15 4 5", "4 15 5 5", "4 15 4 8"]
BATCH = {"s7d3": (s7, ["3 44 21 M"]), "s7d4": (s7, ["4 24 22 M"]), "s8": (s8, ["3 4 12 31 dec"]), "s9d3": (s9, ["3 40 41"]),
         "s9d4": (s9, ["4 16 42"]), "s10": (s10, [""]), "s5": (s5, DFK)}
records = []
original = cp.Problem.solve


def solve(self, *args, **kw):
    value = original(self, *args, **kw)       # a Clarabel failure raises here and the script calls again with SCS
    viol = max(float(np.max(np.abs(c.violation()))) for c in self.constraints)
    records.append((str(kw.get("solver")), self.status, float(value), viol))
    return value


def main():
    cp.Problem.solve = solve
    for name in sys.argv[1:] or list(BATCH):
        mod, runs = BATCH[name]
        records.clear()
        t0 = time.time()
        for args in runs:
            sys.argv = [name] + args.split()
            with contextlib.redirect_stdout(io.StringIO()):
                mod.main()
        groups = {}
        for i, (solver, status, value, viol) in enumerate(records):
            groups.setdefault((solver, status), []).append(viol)
        print("%s: %d programs, %.0f s" % (name, len(records), time.time() - t0))
        for (solver, status), v in sorted(groups.items()):
            print("    %-8s %-18s %3d programs, largest constraint violation %.1e" % (solver, status, len(v), max(v)))
        for i, (solver, status, value, viol) in enumerate(records):
            if solver != "CLARABEL":
                print("    program %d solved by %s after a Clarabel failure: value %.7f, violation %.1e" % (i, solver, value, viol))
        sys.stdout.flush()


if __name__ == "__main__":
    main()
