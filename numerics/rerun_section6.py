"""Rerun of the numerical evidence of Section 6 (floating-point semidefinite programs, not a proof).

One command reruns the scripts behind the four numerical claims with the original arguments and seeds,
compares the new logs with the saved ones and prints one PASS/FAIL line per claim.

    uv run --no-project --python 3.12 --with cvxpy --with clarabel --with numpy --with scipy \
        python -I -X utf8 rerun_section6.py [--quick] [--jobs N] [--out DIR] [--evaluate]

--quick   reduced samples: the first pairs of each batch (same seeds, so they are a prefix of the full run)
--jobs    how many scripts of claims 1-3 run at the same time (default 4)
--out     folder for the new logs (default logs_rerun/full or logs_rerun/quick next to this file)
--evaluate  run nothing: read again the logs of an earlier full run in the --out folder

The scripts are copied to a temporary folder and run there: the saved logs are only read.
Exit code: 0 if every line is PASS, 1 otherwise.
"""
import argparse
import os
import pickle
import platform
import re
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from importlib import metadata
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
TOL = 1e-6          # a value counts as "below eta0" when it is below eta0 - TOL (threshold of the scripts)
OK_STATUS = ("optimal", "optimal_inaccurate")

# (log name, script, arguments of the full run, position and value of the argument reduced by --quick)
BATCH = [
    ("step7_mezzo_schema_d3", "mezzo_schema.py", ["3", "44", "21", "M"], (1, "10")),
    ("step7_mezzo_schema_d4", "mezzo_schema.py", ["4", "24", "22", "M"], (1, "6")),
    ("step8_mappe_lineari_d3", "mezzo_mappe_positive.py", ["3", "4", "12", "31", "dec"], (2, "2")),
    ("step9_non_proiettive_d3", "mezzo_schema_nonproiettive.py", ["3", "40", "41"], (1, "6")),
    ("step9_non_proiettive_d4", "mezzo_schema_nonproiettive.py", ["4", "16", "42"], (1, "3")),
    ("step10_vicino_imparziale", "vicino_imparziale.py", [], None),
]
DFK_SHAPES = [(3, 25, s) for s in ((3, 3), (3, 4), (4, 4), (5, 5), (3, 9), (9, 9))]
DFK_SHAPES += [(4, 15, s) for s in ((4, 4), (4, 5), (5, 5), (4, 8))]
STEP2_PLAN = [(3, s, 400) for s in ((3, 4), (4, 4), (3, 5), (4, 5), (5, 5), (3, 6), (6, 6))]
STEP2_PLAN += [(3, (3, 9), 300), (3, (9, 9), 200)] + [(4, s, 100) for s in ((4, 5), (5, 5), (4, 8))]
# nA, nB, evaluations of the derivative-free runs: from scratch, refinement
STEP3_PLAN = [(3, 3, 1200, 400), (3, 4, 1200, 400), (4, 4, 1200, 400), (4, 5, 1200, 400), (5, 5, 450, 100)]

NUM = r"([-+]?[\d.]+(?:e[-+]?\d+)?|nan)"
RE_S7 = re.compile(r"istanza\s+(\d+) forma \((\d+),(\d+)\): eta_AB %s \(%s, mu %s\) (\S+) \| eta_BA %s \(%s, mu %s\) (\S+)" % ((NUM,) * 6))
RE_S9 = re.compile(r"coppia\s+(\d+) forma \((\d+),(\d+)\) asimmetria \S+ lato A %s \(%s\) (\S+) \| lato B %s \(%s\) (\S+)" % ((NUM,) * 4))
RE_S8 = re.compile(r"istanza\s+(\d+): eta=%s \(%s\) (\S+)" % (NUM, NUM))
RE_S10 = re.compile(r"theta=%s: eta\^jm - eta0 = %s \| un lato, A invertito: %s \((\S+)\) \| B invertito: %s \((\S+)\)" % ((NUM,) * 4))
RE_S5 = re.compile(r"d=(\d) forma=\((\d+),(\d+)\) prove=(\d+)\s+margine s: min %s\s+mediana %s\s+negativi\(<-1e-7\): (\d+)" % (NUM, NUM))
RE_S2 = re.compile(r"E[25] d=(\d) \((\d+), (\d+)\) n=(\d+) min=%s p5=%s med=%s sotto=(\d+) status_anomali=(\d+)" % ((NUM,) * 3))


def eta0(d):
    return (1 + d ** -0.5) / 2


def read(folder, name):
    path = os.path.join(folder, name + ".log")
    return open(path, encoding="utf-8").read() if os.path.exists(path) else ""


# ---------- running ----------
def run(work, name, script, args, append=False):
    """Run one script in the working folder; standard output goes to logs/<name>.log."""
    t0 = time.time()
    r = subprocess.run([sys.executable, "-I", "-X", "utf8", os.path.join(work, script)] + list(args),
                       cwd=work, capture_output=True, text=True, encoding="utf-8", errors="replace")
    if name:
        with open(os.path.join(work, "logs", name + ".log"), "a" if append else "w", encoding="utf-8", newline="\n") as f:
            f.write(r.stdout)
    if r.returncode:
        print("ERROR: %s %s ended with code %d\n%s" % (script, " ".join(args), r.returncode, r.stderr[-2000:]), flush=True)
    return time.time() - t0, r.returncode


def run_dfk(work, quick):
    t0, code = time.time(), 0
    open(os.path.join(work, "logs", "step5_rumore_DFK.log"), "w").close()
    for d, n, (na, nb) in DFK_SHAPES[1::3] if quick else DFK_SHAPES:
        args = [str(v) for v in (d, 3 if quick else n, na, nb)]
        code |= run(work, "step5_rumore_DFK", "test_rumore_DFK.py", args, append=True)[1]
    return time.time() - t0, code


def run_batch(work, quick, jobs):
    times = {}
    with ThreadPoolExecutor(jobs) as ex:
        fut = {}
        for name, script, args, cut in BATCH:
            args = list(args)
            if quick and cut:
                args[cut[0]] = cut[1]
            fut[name] = ex.submit(run, work, name, script, args)
        fut["step5_rumore_DFK"] = ex.submit(run_dfk, work, quick)
        for name, f in fut.items():
            times[name] = f.result()
    return times


def run_item4_full(work):
    times = {"step2_e1_e2_e5": run(work, None, "step2_e1_e2_e5.py", [])}
    t0, code = time.time(), 0
    # With arguments step3 resumes from logs/e3_tutti.pkl: start from an empty one and add one shape at a time.
    with open(os.path.join(work, "logs", "e3_tutti.pkl"), "wb") as f:
        pickle.dump({}, f)
    for plan in STEP3_PLAN:
        code |= run(work, None, "step3_e3_e4.py", [str(v) for v in plan])[1]
    times["step3_e3_e4"] = (time.time() - t0, code)
    times["step4_finale"] = run(work, None, "step4_finale.py", [])
    return times


def item4_quick(work):
    """First 25 seeds of each shape; L-BFGS from the first 6 random starting points of each shape."""
    import numpy as np
    import step2_e1_e2_e5 as s2
    import step3_e3_e4 as s3
    t0 = time.time()
    rows, ends = [], []
    with Pool(min(8, os.cpu_count() or 1)) as p:
        for d, sh, _ in STEP2_PLAN:
            R = p.map(s2.job, [(d, *sh, s) for s in range(25)], chunksize=4)
            v = np.array([r[1] for r in R])
            rows.append((d, *sh, len(v), v.min(), np.percentile(v, 5), np.median(v), int((v < eta0(d) - TOL).sum()),
                         sum(r[2] not in ("Solved", "AlmostSolved") for r in R)))
        t1 = time.time()
        for na, nb, _, _ in STEP3_PLAN:
            rng = np.random.default_rng([7, na, nb])
            starts = [(na, nb, 3, rng.normal(size=2 * (na + nb) * 3), "casuale%d" % i) for i in range(6)]
            ends += [((na, nb), r[0], r[1], r[2]) for r in p.map(s3.lbfgs, starts, chunksize=1)]
    with open(os.path.join(work, "logs", "item4_quick.log"), "w", encoding="utf-8", newline="\n") as f:
        for r in rows:
            f.write("random d=%d (%d, %d) n=%d min=%.7f p5=%.7f med=%.7f below=%d bad_status=%d\n" % r)
        for sh, tag, v, _ in ends:
            f.write("L-BFGS %s %s eta-eta0=%+.2e\n" % (sh, tag, v - eta0(3)))
    return rows, ends, {"item4 random pairs": (t1 - t0, 0), "item4 minimisation": (time.time() - t1, 0)}


def end_points(folder):
    """End points of the minimisation of the full run, from its pickle file (written by this same run)."""
    path = os.path.join(folder, "e3_tutti.pkl")
    if not os.path.exists(path):
        return []
    with open(path, "rb") as f:
        res = pickle.load(f)
    return [(sh, r[0], r[1], r[2]) for sh, R in res.items() for r in R]


def overlap_deviation(sh, x):
    """max |c_ab^2 - 1/3| over outcomes of weight > 1e-3, and over all outcomes."""
    import numpy as np
    import step3_e3_e4 as s3
    (a, P), (b, Q) = [(np.sum(abs(V) ** 2, axis=1), V) for V in map(s3.polar_iso, s3.unpack(x, *sh, 3))]
    O = abs((P / np.sqrt(a)[:, None]).conj() @ (Q / np.sqrt(b)[:, None]).T) ** 2
    D = abs(O - 1 / 3)
    return D[a > 1e-3][:, b > 1e-3].max(), D.max()


# ---------- parsing and comparison ----------
def same_lines(folder, saved):
    """For every new log that has a saved counterpart: lines found unchanged in it (elapsed times ignored) / all lines."""
    out = []
    for f in sorted(os.listdir(folder)):
        if f.startswith("step") and f.endswith(".log"):
            new, old = ([re.sub(r"\bt=\d+s", "", x).strip() for x in read(d, f[:-4]).splitlines() if x.strip()] for d in (folder, saved))
            out.append("%s %d/%d" % (f[:-4].split("_")[0] + ("_" + f[:-4][-2:] if f[-6] == "d" else ""), sum(x in set(old) for x in new), len(new)))
    return ", ".join(out)


def pairs_one_sided(folder):
    """{(log, index): (d, nA, nB, eta_AB, excess_AB, status, eta_BA, excess_BA, status)}"""
    out = {}
    for d in (3, 4):
        for m in RE_S7.finditer(read(folder, "step7_mezzo_schema_d%d" % d)):
            g = m.groups()
            out["s7", d, int(g[0])] = (d, int(g[1]), int(g[2]), float(g[3]), float(g[4]), g[6], float(g[7]), float(g[8]), g[10])
        for m in RE_S9.finditer(read(folder, "step9_non_proiettive_d%d" % d)):
            g = m.groups()
            out["s9", d, int(g[0])] = (d, int(g[1]), int(g[2]), float(g[3]), float(g[4]), g[5], float(g[6]), float(g[7]), g[8])
    return out


def repeated_pairs(quick):
    """The first two batches of claim 1 contain fixed unbiased pairs more than once: (repeated, left out for size)."""
    import numpy as np
    import cerca_genitore as cg
    rep = out = 0
    for name, script, args, cut in BATCH[:2]:
        count = int(cut[1] if quick else args[1])
        inst = cg.make_instances(int(args[0]), np.random.default_rng(int(args[2])), count)
        kept = [q for q in inst if len(q[0][0]) * len(q[1][0]) <= 40]      # rule of mezzo_schema.py
        keys = {b"".join(np.ascontiguousarray(x).tobytes() for povm in q for x in povm) for q in kept}
        rep += len(kept) - len(keys)
        out += len(inst) - len(kept)
    return rep, out


def max_diff(new, old, cols):
    """Largest |new - saved| over the common entries."""
    d = [abs(new[k][c] - old[k][c]) for k in new if k in old for c in cols]
    return max(d) if d else float("nan")


def evaluate(folder, saved, quick, rows4, ends):
    lines = []

    def claim(name, ok, text):
        lines.append("%s  %-4s %s" % ("PASS" if ok else "FAIL", name, text))

    def note(text):
        lines.append("           note: " + text)

    # claim 1: one-sided condition
    P, S = pairs_one_sided(folder), pairs_one_sided(saved)
    stat = [v[c] for v in P.values() for c in (5, 8)]
    # the printed excess has three digits: use eta - eta0 when it is large enough for the six printed decimals
    exc = {k: min(x if abs(x) < 1e-4 else e - eta0(v[0]) for e, x in ((v[3], v[4]), (v[6], v[7]))) for k, v in P.items()}
    n3, n4 = ([v for v in P.values() if v[0] == d] for d in (3, 4))
    rng = lambda R: "%d-%d" % (min(min(v[1:3]) for v in R), max(max(v[1:3]) for v in R)) if R else "none"
    ok = bool(P) and min(exc.values()) >= -TOL and all(s in OK_STATUS for s in stat)
    ok = ok and (quick or (len(n3), len(n4), rng(n3), rng(n4)) == (80, 34, "3-9", "4-8"))
    claim("1a", ok, "one-sided condition, both orders: d=3 %d pairs (%s outcomes), d=4 %d pairs (%s outcomes), min excess over eta0 %+.2e"
          % (len(n3), rng(n3), len(n4), rng(n4), min(exc.values(), default=float("nan"))))
    note("%d pairs with excess below 1e-6 (equality within solver accuracy); %d of %d values 'optimal_inaccurate'; max |new - saved| %.1e on %d pairs"
         % (sum(e < 1e-6 for e in exc.values()), stat.count("optimal_inaccurate"), len(stat), max_diff(P, S, (3, 6)), len(set(P) & set(S))))
    r, o = repeated_pairs(quick)
    note("%d of these pairs repeat an earlier one (fixed unbiased pairs), so %d are distinct; %d generated pairs with nA*nB > 40 were left out by the script" % (r, len(P) - r, o))
    non = [k for k, v in P.items() if min(v[1], v[2]) > v[0]]      # a rank-one POVM with d outcomes is a basis
    m = min((exc[k] for k in non), default=float("nan"))
    claim("1b", m >= 4e-3 and (quick or len(non) == 70), "neither POVM a basis: %d pairs, min excess %+.3e (claimed >= 4e-3)" % (len(non), m))
    V, W = ({float(g[0]): (float(g[1]), float(g[2]), g[3], float(g[4]), g[5]) for g in RE_S10.findall(read(f, "step10_vicino_imparziale"))} for f in (folder, saved))
    low = [min(V[t][1], V[t][3]) for t in sorted(V)]
    ok = len(V) == 6 and low[0] > 0 and low == sorted(low) and low[0] < 1e-4 and all(s in OK_STATUS for v in V.values() for s in (v[2], v[4]))
    claim("1c", ok, "POVM close to the basis: excess > 0 for %d angles, smallest %+.2e at theta=%s, largest %+.2e at theta=%s"
          % (len(V), low[0] if low else float("nan"), min(V, default=None), low[-1] if low else float("nan"), max(V, default=None)))
    note("max |new - saved| %.1e" % max_diff(V, W, (0, 1, 3)))

    # claim 2: linear maps that depend on A only
    L, M = ({int(g[0]): (float(g[1]), g[3]) for g in RE_S8.findall(read(f, "step8_mappe_lineari_d3"))} for f in (folder, saved))
    v = [x[0] for x in L.values()]
    ok = bool(v) and max(v) < eta0(3) - 1e-3 and all(x[1] in OK_STATUS for x in L.values()) and (quick or len(v) == 12)
    ok = ok and round(min(v), 3) >= 0.780 and round(max(v), 3) <= 0.786
    claim("2", ok, "linear maps: %d POVMs, best visibility %.6f to %.6f, below eta0(3) = %.6f (claimed 0.780 to 0.786, three decimals)"
          % (len(v), min(v, default=float("nan")), max(v, default=float("nan")), eta0(3)))
    note("%d of %d values 'optimal_inaccurate'; max |new - saved| %.1e" % (sum(x[1] == "optimal_inaccurate" for x in L.values()), len(v), max_diff(L, M, (0,))))

    # claim 3: symmetric noise pair
    D, E = ({tuple(int(x) for x in g[:3]): (int(g[3]), float(g[4]), float(g[5]), int(g[6])) for g in RE_S5.findall(read(f, "step5_rumore_DFK"))} for f in (folder, saved))
    n, neg = sum(x[0] for x in D.values()), sum(x[3] for x in D.values())
    m = min((x[1] for x in D.values()), default=float("nan"))
    claim("3", bool(D) and neg == 0 and m >= -1e-7 and (quick or n == 210), "symmetric noise pair compatible: %d pairs, %d negative, min margin %+.3e" % (n, neg, m))
    if not quick:
        note("max |new - saved| %.1e (minimum and median of each of the ten shapes)" % max_diff(D, E, (1, 2)))

    # claim 4: direct computation and local minimisation
    old = {tuple(int(x) for x in g[:3]): tuple(float(x) for x in g[4:7]) for g in RE_S2.findall(read(saved, "step2_e1_e2_e5"))}
    if rows4 is None:
        rows4 = [tuple(int(x) for x in g[:4]) + tuple(float(x) for x in g[4:7]) + (int(g[7]), int(g[8])) for g in RE_S2.findall(read(folder, "step2_e1_e2_e5"))]
    n, below, bad = (sum(r[c] for r in rows4) for c in (3, 7, 8))
    gap = min((r[4] - eta0(r[0]) for r in rows4), default=float("nan"))
    claim("4a", len(rows4) == 12 and below == bad == 0 and (quick or n == 3600), "eta^jm of random pairs: %d pairs, %d below eta0, min excess %+.2e, %d solver failures" % (n, below, gap, bad))
    if not quick:
        note("max |new - saved| %.1e (minimum, 5%% quantile and median of each of the twelve shapes)" % max_diff({r[:3]: r[4:7] for r in rows4}, old, (0, 1, 2)))
    grad = [e for e in ends if not e[1].startswith("DF")]
    ex = [e[2] - eta0(3) for e in grad]
    dev = [overlap_deviation(e[0], e[3]) for e in grad]
    shapes = sorted(set(e[0] for e in grad))
    cnt = [sum(e[0] == s for e in grad) for s in shapes]
    ok = len(shapes) == 5 and min(ex) >= -TOL and max(ex) <= 5e-8 and (quick or (min(cnt), max(cnt)) == (24, 32))
    claim("4b", ok, "local minimisation (L-BFGS): %s starting points per shape, end points within %+.1e .. %+.1e of eta0(3) (claimed 5e-8)"
          % ("/".join(map(str, cnt)), min(ex, default=float("nan")), max(ex, default=float("nan"))))
    if dev:
        note("max |c_ab^2 - 1/3| over the L-BFGS end points: %.1e (outcomes of weight > 1e-3), %.1e (all outcomes)" % (max(d[0] for d in dev), max(d[1] for d in dev)))
        low = [min((e for e in ends if e[0] == s), key=lambda e: e[2]) for s in shapes]
        note("max |c_ab^2 - 1/3| in the pair of lowest eta^jm of each shape: %s" % ", ".join("%s %.1e" % (e[0], overlap_deviation(e[0], e[3])[0]) for e in low))
    df = [e for e in ends if e[1].startswith("DF-")]
    if df:
        per = ", ".join("%s %+.1e" % (s, max(e[2] for e in df if e[0] == s) - eta0(3)) for s in shapes)
        note("derivative-free runs from scratch (capped number of evaluations, not in the claim): worst end point per shape %s" % per)
    return lines


def main():
    ap = argparse.ArgumentParser(description="Rerun the numerical evidence of Section 6")
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--out")
    ap.add_argument("--evaluate", action="store_true")
    a = ap.parse_args()
    mode = "quick" if a.quick else "full"
    src = os.path.join(HERE, "numerics") if os.path.isdir(os.path.join(HERE, "numerics")) else HERE
    saved = os.path.join(src, "logs")
    out = a.out or os.path.join(HERE, "logs_rerun", mode)
    os.makedirs(out, exist_ok=True)
    if a.evaluate:      # header and runtimes are the ones written by the run itself
        with open(os.path.join(out, "rerun_output.txt"), encoding="utf-8") as f:
            old = f.read().splitlines()
        sys.path.insert(0, src)
        lines = evaluate(out, saved, False, None, end_points(out))
        good = not any(s.startswith("FAIL") for s in lines)
        lines = old[:2] + lines + ["log lines identical to the saved ones: " + same_lines(out, saved)]
        lines += [s for s in old if s.startswith("runtimes") or s.startswith("FAIL  scripts")] + ["ALL PASS" if good else "SOME CHECKS FAILED"]
        with open(os.path.join(out, "rerun_output.txt"), "w", encoding="utf-8", newline="\n") as f:
            f.write("\n".join(lines) + "\n")
        print("\n".join(lines))
        sys.exit(0 if good else 1)
    report = open(os.path.join(out, "rerun_output.txt"), "w", encoding="utf-8", newline="\n")

    def pr(s):
        print(s, flush=True)
        report.write(s + "\n")
        report.flush()

    t0 = time.time()
    pr("Section 6 rerun, %s mode; Python %s, %s, %d logical processors" % (mode, platform.python_version(), platform.system(), os.cpu_count()))
    pr("packages: " + ", ".join("%s %s" % (p, metadata.version(p)) for p in ("cvxpy", "clarabel", "numpy", "scipy", "scs")))
    work = tempfile.mkdtemp(prefix="rerun_section6_")
    try:
        os.mkdir(os.path.join(work, "logs"))
        for f in os.listdir(src):
            if f.endswith(".py") and f != os.path.basename(__file__):
                shutil.copy(os.path.join(src, f), work)
        sys.path.insert(0, work)
        times = run_batch(work, a.quick, a.jobs)
        rows4 = None
        if a.quick:
            rows4, ends, t4 = item4_quick(work)
        else:
            t4 = run_item4_full(work)
            ends = end_points(os.path.join(work, "logs"))
        times.update(t4)
        for f in os.listdir(os.path.join(work, "logs")):
            shutil.copy(os.path.join(work, "logs", f), out)
        lines = evaluate(out, saved, a.quick, rows4, ends)
    finally:
        shutil.rmtree(work, ignore_errors=True)
    for s in lines:
        pr(s)
    pr("log lines identical to the saved ones: " + same_lines(out, saved))
    failed = [k for k, v in times.items() if v[1]]
    if failed:
        pr("FAIL  scripts that ended with an error: " + ", ".join(failed))
    pr("runtimes (s): " + ", ".join("%s %.0f" % (k, v[0]) for k, v in times.items()) + "; total %.0f" % (time.time() - t0))
    good = not failed and all(not s.startswith("FAIL") for s in lines)
    pr("ALL PASS" if good else "SOME CHECKS FAILED")
    report.close()
    sys.exit(0 if good else 1)


if __name__ == "__main__":
    main()
