"""Exact-arithmetic checks for the note "Jointly measurable noise: bounds for
general measurements".

Standard library only.  Every PASS/FAIL decision uses exact rational,
Gaussian-rational or Q(i)(sqrt n) arithmetic, or rigorous rational enclosures.
Run:  python -I verify.py
"""
import random
import sys
from fractions import Fraction as F
from itertools import combinations
from math import isqrt

sys.stdout.reconfigure(encoding="utf-8")

SEED = 13543


# ---------------------------------------------------------------- number fields
class GQ:
    """Gaussian rational re + i*im."""
    __slots__ = ("re", "im")

    def __init__(self, re=0, im=0):
        self.re = F(re)
        self.im = F(im)

    def __add__(self, o):
        o = gq(o)
        return GQ(self.re + o.re, self.im + o.im)

    def __sub__(self, o):
        o = gq(o)
        return GQ(self.re - o.re, self.im - o.im)

    def __mul__(self, o):
        if isinstance(o, (int, F)):
            return GQ(self.re * o, self.im * o)
        return GQ(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)

    def __eq__(self, o):
        o = gq(o)
        return self.re == o.re and self.im == o.im

    def conj(self):
        return GQ(self.re, -self.im)

    def inv(self):
        n = self.re * self.re + self.im * self.im
        return GQ(self.re / n, -self.im / n)


def gq(x):
    return x if isinstance(x, GQ) else GQ(x)


class QS:
    """x + y*sqrt(n) with Gaussian-rational x, y.  If n is a perfect square,
    y is folded into x so that the representation stays unique."""
    __slots__ = ("x", "y", "n")

    def __init__(self, x, y, n):
        x, y = gq(x), gq(y)
        k = isqrt(n)
        if k * k == n:
            x, y = x + y * k, GQ(0)
        self.x, self.y, self.n = x, y, n

    def _co(self, o):
        if isinstance(o, QS):
            assert o.n == self.n
            return o
        return QS(o, 0, self.n)

    def __add__(self, o):
        o = self._co(o)
        return QS(self.x + o.x, self.y + o.y, self.n)

    def __sub__(self, o):
        o = self._co(o)
        return QS(self.x - o.x, self.y - o.y, self.n)

    def __mul__(self, o):
        o = self._co(o)
        return QS(self.x * o.x + self.y * o.y * self.n,
                  self.x * o.y + self.y * o.x, self.n)

    def __eq__(self, o):
        o = self._co(o)
        return self.x == o.x and self.y == o.y

    def conj(self):  # sqrt(n) is real
        return QS(self.x.conj(), self.y.conj(), self.n)

    def inv(self):
        m = (self.x * self.x - self.y * self.y * self.n).inv()
        return QS(self.x * m, self.y * m * -1, self.n)


# -------------------------------------------------------------------- matrices
def zeros(d):
    return [[GQ(0)] * d for _ in range(d)]


def eye(d):
    return [[GQ(int(i == j)) for j in range(d)] for i in range(d)]


def mul(A, B):
    out = []
    for row in A:
        new = []
        for j in range(len(B[0])):
            s = row[0] * B[0][j]
            for k in range(1, len(B)):
                s = s + row[k] * B[k][j]
            new.append(s)
        out.append(new)
    return out


def add(*Ms):
    out = Ms[0]
    for M in Ms[1:]:
        out = [[x + y for x, y in zip(r, s)] for r, s in zip(out, M)]
    return out


def sub(A, B):
    return [[x - y for x, y in zip(r, s)] for r, s in zip(A, B)]


def sc(s, A):
    return [[x * s for x in r] for r in A]


def dag(A):
    return [[A[i][j].conj() for i in range(len(A))] for j in range(len(A[0]))]


def tr(A):
    t = A[0][0]
    for i in range(1, len(A)):
        t = t + A[i][i]
    return t


def same(A, B):
    return all(x == y for r, s in zip(A, B) for x, y in zip(r, s))


def real(z):
    """Fraction value of a Gaussian rational that must be real."""
    if z.im != 0:
        raise ArithmeticError("imaginary part not zero")
    return z.re


def lift(A, n):
    return [[QS(x, 0, n) for x in r] for r in A]


def ketbra(u, v):
    return [[x * y.conj() for y in v] for x in u]


def inverse(A):
    """Exact Gauss-Jordan inverse over Q(i)."""
    n = len(A)
    M = [list(A[i]) + eye(n)[i] for i in range(n)]
    for c in range(n):
        p = next(i for i in range(c, n) if M[i][c] != GQ(0))
        M[c], M[p] = M[p], M[c]
        f = M[c][c].inv()
        M[c] = [x * f for x in M[c]]
        for i in range(n):
            if i != c and M[i][c] != GQ(0):
                f = M[i][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[c])]
    return [r[n:] for r in M]


# ------------------------------------------------------------------- reporting
FAILED = []
TOTAL = [0]


class Check:
    """Collects boolean results under one label and prints one line."""

    def __init__(self, label):
        self.label, self.n, self.bad = label, 0, []

    def that(self, ok, detail=""):
        self.n += 1
        if ok is not True:
            self.bad.append(detail)

    def close(self):
        TOTAL[0] += self.n
        if self.n == 0:
            self.bad.append("nothing was checked")
        if self.bad:
            FAILED.append(self.label)
            print(f"FAIL {self.label}: {len(self.bad)} of {self.n} failed; first: {self.bad[0]}")
        else:
            print(f"PASS {self.label} [{self.n}]")


# ------------------------------------------------------------- exact instances
def random_unitary(N, rng):
    def q():
        return F(rng.randint(-3, 3), rng.choice((1, 2, 3)))
    K = zeros(N)
    for i in range(N):
        K[i][i] = GQ(0, q())
        for j in range(i + 1, N):
            z = GQ(q(), q())
            K[i][j], K[j][i] = z, z.conj() * -1
    U = mul(sub(eye(N), K), inverse(add(eye(N), K)))
    if not same(mul(U, dag(U)), eye(N)):
        raise ArithmeticError("Cayley transform is not unitary")
    return U


def random_povm(N, d, rng):
    U = random_unitary(N, rng)
    out = []
    for row in U:
        v = [row[j].conj() for j in range(d)]
        w = sum((x.re * x.re + x.im * x.im for x in v), F(0))
        if w != 0:
            out.append((w, sc(1 / w, ketbra(v, v))))
    return out


def comp_basis(d):
    I = eye(d)
    return [(F(1), ketbra(I[a], I[a])) for a in range(d)]


def r_values(d):
    # largest multiple of 1/100 with r^2 <= d^2/(d-1)
    near = F(isqrt(10000 * d * d // (d - 1)), 100)
    assert near ** 2 <= F(d * d, d - 1) < (near + F(1, 100)) ** 2
    return [F(0), F(1), F(3, 2), near]


# ---------------------------------------------------------------- V1-V6, V9a,b
def eta_of(d, r):
    return (d + 1 + 4 * r + (1 + F(1, d * d)) * r * r) / (2 * d + 4 * r + 2 * r * r)


def phi(povm, X):
    return add(*(sc(w, mul(mul(R, X), R)) for w, R in povm))


def weighted(povm, ops):
    return add(*(sc(w, M) for (w, _), M in zip(povm, ops)))


def d_operator(d, c2, P, Q, acPQ, coeff=1):
    return add(sc(1 - c2, eye(d)), sc(-1, P), sc(-1, Q), sc(coeff, acPQ))


def residual_constants(d, r):
    """g, eta_r, rho_r of Proposition 5."""
    g = 1 / F(2 * d + 4 * r + 2 * r * r)
    return g, g * (d + 1 + 4 * r + (1 + F(1, d)) * r * r), g * r * r * F(d - 1, d)


def check_residual(d, t, r, A, B, CA, CB, Grow, Gcol, ck):
    """V15a and its control V16c on one instance and one value of r."""
    g, eta, rho = residual_constants(d, r)
    I = eye(d)
    ck["V15n"].that(eta + g * (d - 1) + rho == 1 and eta > 0 and 0 <= rho < 1, t)
    for X, C, sums, k1, k2 in ((A, CB, Grow, "V15r", "V15p"), (B, CA, Gcol, "V15c", "V15q")):
        ck[k2].that(same(weighted(X, C), sc(d - 1, I)), t)
        for a, (w, P) in enumerate(X):
            def split(rh):
                return add(sc(eta * w, P), sc(g * w, sub(I, P)), sc(rh * w / (d - 1), C[a]))
            ck[k1].that(same(sums[a], split(rho)), f"{t} outcome {a}")
            if r > 0:  # at r = 0, rho = 0 and the corruption changes nothing
                ck["V16c"].that(not same(sums[a], split(F(101, 100) * rho)), f"{t} not detected at {a}")


def check_instance(d, tag, A, B, ck):
    I = eye(d)
    NA, NB = range(len(A)), range(len(B))

    # V1
    for name, X in (("A", A), ("B", B)):
        ck["V1"].that(same(weighted(X, [R for _, R in X]), I), f"{tag} sum {name} = I")
        for k, (w, R) in enumerate(X):
            ck["V1"].that(w > 0 and same(dag(R), R) and same(mul(R, R), R) and tr(R) == GQ(1),
                          f"{tag} {name}{k} rank-one projector")

    c2 = [[real(tr(mul(A[a][1], B[b][1]))) for b in NB] for a in NA]
    PQ = [[mul(A[a][1], B[b][1]) for b in NB] for a in NA]
    QP = [[mul(B[b][1], A[a][1]) for b in NB] for a in NA]
    AC = [[add(PQ[a][b], QP[a][b]) for b in NB] for a in NA]

    # V3
    CB = [sub(sc(d, phi(B, P)), P) for _, P in A]
    CA = [sub(sc(d, phi(A, Q)), Q) for _, Q in B]
    for X, Y, C, name in ((A, B, CB, "C^B"), (B, A, CA, "C^A")):
        diffs = [(X1[0] * X2[0], sub(X1[1], X2[1])) for X1, X2 in combinations(Y, 2)]
        for k, (_, R) in enumerate(X):
            S = add(*(sc(w, mul(mul(E, R), E)) for w, E in diffs))
            ck["V3"].that(same(C[k], S), f"{tag} {name}_{k}")

    # V4, V9b
    D = [[d_operator(d, c2[a][b], A[a][1], B[b][1], AC[a][b]) for b in NB] for a in NA]
    for a in NA:
        for b in NB:
            c, M = c2[a][b], D[a][b]
            ck["V4"].that(0 <= c <= 1 and same(dag(M), M) and same(mul(M, M), sc(1 - c, M)),
                          f"{tag} D_{a},{b}")
            if 0 < c < 1:  # for c2 in {0, 1} the corruption is not covered by the control
                M = d_operator(d, c, A[a][1], B[b][1], AC[a][b], coeff=2)
                ck["V9b"].that(not same(mul(M, M), sc(1 - c, M)), f"{tag} not detected at {a},{b}")

    # V6, sums that do not depend on r
    for a in NA:
        P = A[a][1]
        ck["V6"].that(same(weighted(B, [CB[a]] * len(B)), sc(d, CB[a])), f"{tag} sum_b C^B_{a}")
        ck["V6"].that(same(weighted(B, CA), sc(d - 1, I)), f"{tag} sum_b C^A_b")
        ck["V6"].that(same(weighted(B, D[a]), sc(d - 2, sub(I, P))), f"{tag} sum_b D_{a}b")
    for b in NB:
        Q = B[b][1]
        ck["V6"].that(same(weighted(A, [CA[b]] * len(A)), sc(d, CA[b])), f"{tag} sum_a C^A_{b}")
        ck["V6"].that(same(weighted(A, CB), sc(d - 1, I)), f"{tag} sum_a C^B_a")
        ck["V6"].that(same(weighted(A, [D[a][b] for a in NA]), sc(d - 2, sub(I, Q))),
                      f"{tag} sum_a D_a{b}")

    check_dfk_noise(d, tag, A, B, c2, AC, D, CA, CB, ck)

    for r in r_values(d):
        t = f"{tag} r={r}"
        U = [[add(A[a][1], sc(r, AC[a][b]), sc(r * r * c2[a][b], B[b][1])) for b in NB] for a in NA]
        V = [[add(B[b][1], sc(r, AC[a][b]), sc(r * r * c2[a][b], A[a][1])) for b in NB] for a in NA]

        # V2
        for a in NA:
            for b in NB:
                W = add(A[a][1], sc(r, PQ[a][b]))
                ck["V2"].that(same(mul(dag(W), W), U[a][b]), f"{t} U_{a},{b}")
                W = add(B[b][1], sc(r, QP[a][b]))
                ck["V2"].that(same(mul(dag(W), W), V[a][b]), f"{t} V_{a},{b}")

        # V6, sums that depend on r
        for a in NA:
            P = A[a][1]
            ck["V6"].that(same(weighted(B, U[a]), add(sc(d + 2 * r, P), sc(r * r, phi(B, P)))),
                          f"{t} sum_b U_{a}b")
            ck["V6"].that(same(weighted(B, V[a]), add(I, sc(2 * r + r * r, P))), f"{t} sum_b V_{a}b")
        for b in NB:
            Q = B[b][1]
            ck["V6"].that(same(weighted(A, [V[a][b] for a in NA]),
                               add(sc(d + 2 * r, Q), sc(r * r, phi(A, Q)))), f"{t} sum_a V_a{b}")
            ck["V6"].that(same(weighted(A, [U[a][b] for a in NA]), add(I, sc(2 * r + r * r, Q))),
                          f"{t} sum_a U_a{b}")

        # V5, V9a
        g = 1 / (2 * d + 4 * r + 2 * r * r)
        y1 = g * r * r / d ** 2
        y2 = g * (1 - (d - 1) * r * r / d ** 2) / (d - 2)
        eta = eta_of(d, r)
        ck["V5"].that(y1 >= 0 and y2 >= 0 and 0 < eta < 1, f"{t} signs of y1, y2, eta")
        G = [[sc(g * A[a][0] * B[b][0], add(U[a][b], V[a][b])) for b in NB] for a in NA]

        def noise(y):
            return [[sc(A[a][0] * B[b][0], add(sc(y, add(CA[b], CB[a])), sc(y2, D[a][b])))
                     for b in NB] for a in NA]
        H = noise(y1)
        Grow, Hrow = [add(*G[a]) for a in NA], [add(*H[a]) for a in NA]
        for a in NA:
            ck["V5"].that(same(sub(Grow[a], Hrow[a]), sc(eta * A[a][0], A[a][1])), f"{t} row {a}")
        for b in NB:
            diff = sub(add(*(G[a][b] for a in NA)), add(*(H[a][b] for a in NA)))
            ck["V5"].that(same(diff, sc(eta * B[b][0], B[b][1])), f"{t} column {b}")
        ck["V5"].that(same(add(*Grow), I), f"{t} sum G = I")
        ck["V5"].that(same(add(*Hrow), sc(1 - eta, I)), f"{t} sum H = (1-eta) I")
        if r > 0:  # at r = 0, y1 = 0 and the corruption changes nothing
            Hbad = noise(F(101, 100) * y1)
            for a in NA:
                ck["V9a"].that(not same(sub(Grow[a], add(*Hbad[a])), sc(eta * A[a][0], A[a][1])),
                               f"{t} not detected in row {a}")
        check_residual(d, t, r, A, B, CA, CB, Grow, [add(*col) for col in zip(*G)], ck)


def run_general(late):
    """late: checks of V15a, V16c, V17 and V18(iv), filled here and printed after V14."""
    rng = random.Random(SEED)
    controls = {k: Check(lbl) for k, lbl in (
        ("V9a", "V9a control: 101/100 y1 breaks the row identity"),
        ("V9b", "V9b control: coefficient 2 of {P,Q} breaks D^2 = (1-c2) D"))}
    labels = {"V1": "POVM validity", "V2": "squares U, V", "V3": "C^B, C^A as sums of squares",
              "V4": "D_ab Hermitian, D^2 = (1-c2) D", "V5": "Theorem 1 parent and noise identities",
              "V6": "Lemma 2, five sums and mirrors"}
    for d in (3, 4, 5):
        shapes = [(d, d), (d, d + 1), (d + 1, d + 2), (d + 2, d + 3), (d + 3, d)]
        inst = [(random_povm(m, d, rng), random_povm(n, d, rng)) for m, n in shapes]
        inst.append((comp_basis(d), comp_basis(d)))  # edge case c2 in {0, 1}
        print(f"d={d}: outcomes " + " ".join(f"({len(A)},{len(B)})" for A, B in inst)
              + " (last: A = B = basis); r = " + ", ".join(map(str, r_values(d))))
        ck = {k: Check(f"{k} d={d} {v}") for k, v in labels.items()}
        for i, (A, B) in enumerate(inst):
            check_instance(d, f"d={d} pair {i} ({len(A)},{len(B)})", A, B, {**ck, **controls, **late})
        for c in ck.values():
            c.close()
    return controls


# --------------------------------------------------------------------- V7, V9c
def run_unbiased(control):
    i4 = [GQ(1), GQ(0, 1), GQ(-1), GQ(0, -1)]
    s3 = QS(0, F(1, 3), 3)  # 1/sqrt 3
    fam3 = [(F(3, 4), [s3 * i4[(j * b) % 4] for j in range(3)]) for b in range(4)]
    dft = [[i4[(j * k) % 4] * F(1, 2) for j in range(4)] for k in range(4)]
    dft2 = [[x * i4[j % 2] for j, x in enumerate(col)] for col in dft]
    fam4 = [(F(1, 2), [QS(x, 0, 4) for x in col]) for col in dft + dft2]

    pre = Check("V7 d=4 second family diag(1,i,1,i)*DFT is an orthonormal basis")
    for u in range(4):
        for v in range(4):
            ip = sum((x.conj() * y for x, y in zip(dft2[u], dft2[v])), GQ(0))
            pre.that(ip == GQ(int(u == v)), f"<{u}|{v}>")
    pre.close()

    for d, fam in ((3, fam3), (4, fam4)):
        I = lift(eye(d), d)
        one, rt = QS(1, 0, d), QS(0, 1, d)
        A = [(F(1), [QS(int(j == a), 0, d) for j in range(d)]) for a in range(d)]
        P = [ketbra(v, v) for _, v in A]
        Q = [ketbra(v, v) for _, v in fam]
        NA, NB = range(d), range(len(fam))
        wt = [[A[a][0] * fam[b][0] for b in NB] for a in NA]

        c = Check(f"V7 d={d} B ({len(fam)} outcomes) is a rank-one POVM, all c2 = 1/d")
        c.that(same(add(*(sc(w, R) for (w, _), R in zip(fam, Q))), I), "sum B = I")
        for b in NB:
            c.that(same(mul(Q[b], Q[b]), Q[b]) and same(dag(Q[b]), Q[b]) and tr(Q[b]) == one, f"Q_{b}")
            for a in NA:
                c.that(tr(mul(P[a], Q[b])) == F(1, d), f"c2_{a},{b}")
        c.close()

        gam = (rt * (rt + 1) * 2).inv()
        eta0 = (one + rt.inv()) * F(1, 2)
        AC = [[add(mul(P[a], Q[b]), mul(Q[b], P[a])) for b in NB] for a in NA]
        G = [[sc(gam * wt[a][b], add(P[a], Q[b], sc(rt, AC[a][b]))) for b in NB] for a in NA]
        D = [[add(sc(one - F(1, d), I), sc(-1, P[a]), sc(-1, Q[b]), AC[a][b]) for b in NB] for a in NA]
        H = [[sc(gam * F(1, d - 2) * wt[a][b], D[a][b]) for b in NB] for a in NA]

        c = Check(f"V7 d={d} G_ab = gamma alpha beta |w><w|, |omega| = 1; D^2 = (1-1/d) D")
        for a in NA:
            for b in NB:
                ph, ps = A[a][1], fam[b][1]
                ov = QS(0, 0, d)
                for x, y in zip(ps, ph):
                    ov = ov + x.conj() * y
                om = rt * ov
                w = [x + om * y for x, y in zip(ph, ps)]
                c.that(om * om.conj() == one, f"|omega_{a},{b}|")
                c.that(same(G[a][b], sc(gam * wt[a][b], ketbra(w, w))), f"G_{a},{b}")
                c.that(same(mul(D[a][b], D[a][b]), sc(F(d - 1, d), D[a][b])), f"D_{a},{b}")
        c.close()

        c = Check(f"V7 d={d} marginals: G - H = eta0 A, eta0 B; sum G = I; sum H = (1-eta0) I")
        rows = [sub(add(*G[a]), add(*H[a])) for a in NA]
        cols = [sub(add(*(G[a][b] for a in NA)), add(*(H[a][b] for a in NA))) for b in NB]
        bad = eta0 + F(1, 1000)
        for a in NA:
            c.that(same(rows[a], sc(eta0 * A[a][0], P[a])), f"row {a}")
            control.that(not same(rows[a], sc(bad * A[a][0], P[a])), f"d={d} not detected in row {a}")
        for b in NB:
            c.that(same(cols[b], sc(eta0 * fam[b][0], Q[b])), f"column {b}")
            control.that(not same(cols[b], sc(bad * fam[b][0], Q[b])), f"d={d} not detected in column {b}")
        c.that(same(add(*(M for r in G for M in r)), I), "sum G")
        c.that(same(add(*(M for r in H for M in r)), sc(one - eta0, I)), "sum H")
        c.close()


# -------------------------------------------------------------------------- V8
class Iv:
    """Closed interval with rational end points, outward-exact arithmetic."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        self.lo, self.hi = F(lo), F(lo if hi is None else hi)
        assert self.lo <= self.hi

    def __add__(self, o):
        o = iv(o)
        return Iv(self.lo + o.lo, self.hi + o.hi)
    __radd__ = __add__

    def __sub__(self, o):
        o = iv(o)
        return Iv(self.lo - o.hi, self.hi - o.lo)

    def __rsub__(self, o):
        return iv(o) - self

    def __mul__(self, o):
        o = iv(o)
        p = [x * y for x in (self.lo, self.hi) for y in (o.lo, o.hi)]
        return Iv(min(p), max(p))
    __rmul__ = __mul__

    def __truediv__(self, o):
        o = iv(o)
        assert o.lo > 0
        return self * Iv(1 / o.hi, 1 / o.lo)


def iv(x):
    return x if isinstance(x, Iv) else Iv(x)


def root(n, digits=45):
    """Enclosure of sqrt(n) of width at most 10^-digits (a point if n is a square)."""
    s = 10 ** digits
    k = isqrt(n * s * s)
    out = Iv(F(k, s), F(k if k * k == n * s * s else k + 1, s))
    assert out.lo ** 2 <= n <= out.hi ** 2
    return out


def decimals(x, k):
    """Rounding to k decimals, identical at both ends of the enclosure."""
    a, b = (int(v * 10 ** k + F(1, 2)) for v in (x.lo, x.hi))  # all values are positive
    assert a == b
    return f"{a // 10 ** k}.{a % 10 ** k:0{k}d}"


def run_constants():
    names = {
        "q": "V8 d=3..200: enclosure of r_d brackets the root of (d+1)r^2+dr-d^2",
        "x": "V8 d=3..200: exact in Q(sqrt(4d+5)): r_d is a root and eta(r_d) = eta_star(d)",
        "r": "V8 d=3..200: r_d < sqrt d and d <= d^2/(d-1)",
        "e": "V8 d=3..200: eta_star >= eta(sqrt d) = eta0 - (sqrt d - 1)/(4d sqrt d)",
        "b": "V8 d=3..200: eta_star > beta_d",
        "u": "V8 d=3..200: eta_star < eta0"}
    ck = {k: Check(v) for k, v in names.items()}
    table = {}
    for d in range(3, 201):
        t = f"d={d}"
        rd = d * (root(4 * d + 5) - 1) / F(2 * (d + 1))
        def quad(r):
            return (d + 1) * r * r + d * r - d * d
        lo, hi = quad(rd.lo), quad(rd.hi)
        ck["q"].that((lo < 0 < hi or (rd.lo == rd.hi and lo == 0)) and rd.hi - rd.lo < F(1, 10 ** 40), t)

        n = 4 * d + 5
        R = (QS(0, 1, n) - 1) * F(d, 2 * (d + 1))
        star = (R * (d * d + 1) + 2 * d * d) * ((R + 1) * (2 * d * d)).inv()
        num = R * R * (1 + F(1, d * d)) + R * 4 + (d + 1)
        den = R * R * 2 + R * 4 + 2 * d
        ck["x"].that(R * R * (d + 1) + R * d - d * d == 0 and num * den.inv() == star, t)

        ck["r"].that(rd.hi ** 2 < d and F(d) <= F(d * d, d - 1), t)
        rt = root(d)
        eta0 = (iv(1) / rt + 1) * F(1, 2)
        estar = (2 * d * d + (d * d + 1) * rd) / (2 * d * d * (1 + rd))
        ck["e"].that(estar.lo >= (eta0 - (rt - 1) / (4 * d * rt)).hi, t)
        s = root(d * d + 4 * d - 4)
        beta = 2 * s / (3 * d - 2 + s)
        ck["b"].that(estar.lo > beta.hi, t)
        ck["u"].that(estar.hi < eta0.lo, t)
        table[d] = (beta, estar, eta0)
    for c in ck.values():
        c.close()

    c = Check("V8 exact in Q(sqrt d), d=3,4,5,7: both closed forms of eta(sqrt d)")
    for d in (3, 4, 5, 7):
        rt = QS(0, 1, d)
        val = (rt * rt * (1 + F(1, d * d)) + rt * 4 + (d + 1)) * (rt * rt * 2 + rt * 4 + 2 * d).inv()
        c.that(val == (rt * 4 + (2 * d + 1 + F(1, d))) * (rt * (rt + 1) * 4).inv(), f"d={d} quotient")
        eta0 = (rt.inv() + 1) * F(1, 2)
        c.that(val == eta0 - (rt - 1) * (rt * (4 * d)).inv(), f"d={d} eta0 minus gap")
    c.close()

    c = Check("V8 d=3 expected values 0.74136, 0.76026, 0.78868")
    for x, e in zip(table[3], ("0.74136", "0.76026", "0.78868")):
        c.that(decimals(x, 5) == e, f"{decimals(x, 5)} instead of {e}")
    c.close()
    print("   d    beta_d  eta_star      eta0")
    for d in (3, 4, 5, 9, 16, 100):
        print(f"{d:4d}  " + "  ".join(decimals(x, 6) for x in table[d]))


# ------------------------------------------------- V10-V12, one basis against any POVM
def rank(A):
    """Exact rank over Q(i)."""
    M, rk = [list(r) for r in A], 0
    for c in range(len(M[0])):
        p = next((i for i in range(rk, len(M)) if M[i][c] != GQ(0)), None)
        if p is None:
            continue
        M[rk], M[p] = M[p], M[rk]
        f = M[rk][c].inv()
        for i in range(rk + 1, len(M)):
            g = M[i][c] * f
            M[i] = [x - g * y for x, y in zip(M[i], M[rk])]
        rk += 1
    return rk


def surely_positive(z):
    """Sufficient exact test for x + y*sqrt(n) > 0: x > 0 and x^2 > n y^2."""
    x, y = real(z.x), real(z.y)
    return x > 0 and x * x > z.n * y * y


def grouped_povm(d, families, sizes, rng):
    """POVM with elements of any rank.  Exact rank-one POVMs with the given numbers
    of outcomes are scaled by rational weights of sum one, pooled, shuffled and
    grouped; the last outcome takes what is left.  Each outcome is the pair
    (list of terms (weight, projector), matrix)."""
    q = [rng.randint(1, 5) for _ in families]
    pool = [(F(s, sum(q)), w, R) for s, N in zip(q, families) for w, R in random_povm(N, d, rng)]
    rng.shuffle(pool)
    sizes = list(sizes) + [len(pool) - sum(sizes)]
    assert min(sizes) >= 1
    out = []
    for m in sizes:
        group, pool = pool[:m], pool[m:]
        M = zeros(d)
        for s, w, R in group:
            M = add(M, sc(s, sc(w, R)))
        out.append(([(s * w, R) for s, w, R in group], M))
    return out


def constants(d):
    """r = sqrt d, gamma, eta0 in Q(sqrt d)."""
    r = QS(0, 1, d)
    return r, (r * (r + 1) * 2).inv(), (r + 1) * (r * 2).inv()


def g_ops(d, A, Bm, r, gam):
    """gamma alpha_a (I + r P_a) B_b (I + r P_a); alpha_a = 1 for a basis."""
    I, Bl = lift(eye(d), d), [lift(M, d) for M in Bm]
    out = []
    for w, P in A:
        K = add(I, sc(r, lift(P, d)))
        out.append([sc(gam * w, mul(mul(K, M), K)) for M in Bl])
    return out


def pair_sums(A, Bm):
    """Sums over k < l, k and l different from a, of alpha_k alpha_l (P_k - P_l) B_b (P_k - P_l)."""
    T = {}
    for (k, (wk, Pk)), (l, (wl, Pl)) in combinations(enumerate(A), 2):
        E = sub(Pk, Pl)
        T[k, l] = [sc(wk * wl, mul(mul(E, M), E)) for M in Bm]
    return [[add(*(T[kl][b] for kl in T if a not in kl)) for b in range(len(Bm))]
            for a in range(len(A))]


def h_ops(d, S, gam, den):
    """gamma / den times the pair sums."""
    return [[sc(gam * F(1, den), lift(M, d)) for M in row] for row in S]


def rows_cols(X):
    return [add(*row) for row in X], [add(*col) for col in zip(*X)]


def check_ingredients(d, tag, A, B, c):
    """A is an orthonormal basis; B is a POVM and each B_b is a positive sum of projectors."""
    r, gam, eta0 = constants(d)
    c.that(r * r == d and gam * r * (r + 1) * 2 == 1 and eta0 * r * 2 == r + 1
           and surely_positive(gam), f"{tag} r, gamma, eta0")
    c.that(len(A) == d and same(add(*(P for _, P in A)), eye(d)), f"{tag} sum A = I")
    c.that(same(add(*(M for _, M in B)), eye(d)), f"{tag} sum B = I")
    for name, terms in [("A", A)] + [(f"B{b}", terms) for b, (terms, _) in enumerate(B)]:
        for k, (w, R) in enumerate(terms):
            c.that((w == 1 if name == "A" else w > 0) and same(dag(R), R)
                   and same(mul(R, R), R) and tr(R) == GQ(1), f"{tag} {name} term {k}")
    for b, (terms, M) in enumerate(B):
        c.that(same(add(*(sc(w, R) for w, R in terms)), M), f"{tag} B{b} is the sum of its terms")


def check_theorem3(d, tag, A, B, ck, ctl, with_b):
    r, gam, eta0 = constants(d)
    I, Bm = eye(d), [M for _, M in B]
    check_ingredients(d, tag, A, B, ck["B"])
    G, S = g_ops(d, A, Bm, r, gam), pair_sums(A, Bm)
    H = h_ops(d, S, gam, d - 2)
    for name, X in (("G", G), ("H", H)):
        for a, row in enumerate(X):
            for b, M in enumerate(row):
                ck["h"].that(same(dag(M), M), f"{tag} {name}_{a},{b}")
    (Grow, Gcol), (Hrow, Hcol) = rows_cols(G), rows_cols(H)
    comp = [sc(gam, lift(sub(I, P), d)) for _, P in A]  # gamma (I - P_a)
    for a, (_, P) in enumerate(A):
        ck["1"].that(same(sub(Grow[a], Hrow[a]), sc(eta0, lift(P, d))), f"{tag} a={a}")
        ck["2"].that(same(Hrow[a], comp[a]), f"{tag} a={a}")
    for b, M in enumerate(Bm):
        ck["3"].that(same(sub(Gcol[b], Hcol[b]), sc(eta0, lift(M, d))), f"{tag} b={b}")
        ck["4"].that(same(Hcol[b], sc(gam, lift(sub(sc(d, phi(A, M)), M), d))), f"{tag} b={b}")
    ck["5"].that(same(add(*Grow), lift(I, d)), tag)
    ck["6"].that(same(add(*Hrow), sc(QS(1, 0, d) - eta0, lift(I, d))), tag)

    # V12a, V12b
    bad, _ = rows_cols(h_ops(d, S, gam, d - 1))
    for a in range(d):
        ctl["a"].that(not same(bad[a], comp[a]), f"{tag} not detected at a={a}")
    if with_b:
        bad, _ = rows_cols(g_ops(d, A, Bm, r + F(1, 10), gam))
        for a, (_, P) in enumerate(A):
            ctl["b"].that(not same(sub(bad[a], Hrow[a]), sc(eta0, lift(P, d))),
                          f"{tag} not detected at a={a}")


def run_theorem3(rng, ctl):
    labels = {"B": "A basis; B_b = sum of positive multiples of rank-one projectors; sum B = I",
              "k": "every rank 1..d occurs among the B_b; some n_B = 2, some n_B > d",
              "h": "G_ab, H_ab Hermitian",
              "1": "(i) sum_b G - sum_b H = eta0 P_a",
              "2": "(ii) sum_b H = gamma (I - P_a)",
              "3": "(iii) sum_a G - sum_a H = eta0 B_b",
              "4": "(iv) sum_a H = gamma (d Phi_A(B_b) - B_b)",
              "5": "(v) sum_ab G = I",
              "6": "(vi) sum_ab H = (1-eta0) I"}
    print("V10-V11 positivity is by form: G_ab and H_ab are sums of K B_b K^dagger with K Hermitian and")
    print("coefficients >= 0, and each B_b is checked to be a positive sum of exact rank-one projectors")
    for d in (3, 4, 5, 6):
        # (numbers of outcomes of the pooled rank-one POVMs, group sizes except the last)
        plans = [((d, d), [1]),
                 ((d, d + 1), [2] * d),
                 ((d, d, d + 1), range(2, d)),
                 ((d, d + 1, d + 2), [1, 2] * (d - 1) + [1])]
        inst = [(random_povm(d, d, rng), grouped_povm(d, fam, sizes, rng)) for fam, sizes in plans]
        ranks = [[rank(M) for _, M in B] for _, B in inst]
        print(f"V10 d={d}: ranks of the B_b " + " ".join("(" + ",".join(map(str, k)) + ")" for k in ranks))
        ck = {k: Check(f"V10 d={d} {v}") for k, v in labels.items()}
        ck["k"].that({x for k in ranks for x in k} == set(range(1, d + 1)), "ranks")
        ck["k"].that(any(len(k) == 2 for k in ranks) and any(len(k) > d for k in ranks), "n_B")
        for i, (A, B) in enumerate(inst):
            check_theorem3(d, f"d={d} instance {i} (n_B={len(B)})", A, B, ck, ctl, with_b=i == 0)
        for c in ck.values():
            c.close()


def random_stochastic(n, d, rng):
    """n x d rational matrix, entries >= 0, every column of sum one."""
    cols = []
    for _ in range(d):
        x = [rng.randint(0, 4) for _ in range(n)]
        x[rng.randrange(n)] += 1
        cols.append([F(v, sum(x)) for v in x])
    return [list(r) for r in zip(*cols)]


def run_corollary(rng):
    valid = Check("V11 bases, B, weights p_k and stochastic matrices pi_k are valid; sum A = I")
    coarse = Check("V11 coarse-graining cases: A_a are projectors, at least one of rank >= 2")
    cases = [(3, 2, None), (3, 5, None), (4, 3, None), (5, 6, None), (6, 4, None),
             (4, None, (2, 1, 1)), (5, None, (3, 2))]
    done = []
    for d, nA, blocks in cases:
        r, gam, eta0 = constants(d)
        bases = [random_povm(d, d, rng) for _ in range(2)]
        B = grouped_povm(d, (d, d + 1), [1, 2], rng)
        if blocks is None:
            p1 = F(rng.randint(1, 6), 7)
            p, pi = (p1, 1 - p1), [random_stochastic(nA, d, rng) for _ in range(2)]
            text = f"p = ({p[0]},{p[1]})"
        else:  # the second basis has weight zero
            nA, of = len(blocks), [a for a, m in enumerate(blocks) for _ in range(m)]
            p, pi = (F(1), F(0)), [[[F(int(of[i] == a)) for i in range(d)] for a in range(nA)]] * 2
            text = "p = (1,0), blocks " + "+".join(map(str, blocks))
        tag = f"d={d} n_A={nA} n_B={len(B)} {text}"
        for k, X in enumerate(bases):
            check_ingredients(d, f"{tag} basis {k}", X, B, valid)
            valid.that(all(x >= 0 for row in pi[k] for x in row)
                       and all(sum(col) == 1 for col in zip(*pi[k])), f"{tag} pi_{k}")
        valid.that(min(p) >= 0 and sum(p) == 1, f"{tag} p")

        Bm, ki = [M for _, M in B], [(k, i) for k in range(2) for i in range(d)]
        A = [add(*(sc(p[k] * pi[k][a][i], bases[k][i][1]) for k, i in ki)) for a in range(nA)]
        valid.that(same(add(*A), eye(d)), f"{tag} sum A = I")
        if blocks:
            for a, M in enumerate(A):
                coarse.that(same(mul(M, M), M) and rank(M) == blocks[a], f"{tag} A_{a}")
            coarse.that(max(map(rank, A)) >= 2, f"{tag} no projector of rank >= 2")

        def mix(X):
            return [[add(*(sc(p[k] * pi[k][a][i], X[k][i][b]) for k, i in ki)) for b in range(len(B))]
                    for a in range(nA)]
        G = mix([g_ops(d, X, Bm, r, gam) for X in bases])
        H = mix([h_ops(d, pair_sums(X, Bm), gam, d - 2) for X in bases])
        (Grow, Gcol), (Hrow, Hcol) = rows_cols(G), rows_cols(H)
        c, I = Check(f"V11 {tag}: marginals eta0 A, eta0 B; sum G, sum H"), lift(eye(d), d)
        for a in range(nA):
            c.that(same(sub(Grow[a], Hrow[a]), sc(eta0, lift(A[a], d))), f"row {a}")
        for b in range(len(B)):
            c.that(same(sub(Gcol[b], Hcol[b]), sc(eta0, lift(Bm[b], d))), f"column {b}")
        c.that(same(add(*Grow), I), "sum G = I")
        c.that(same(add(*Hrow), sc(QS(1, 0, d) - eta0, I)), "sum H = (1-eta0) I")
        done.append(c)
    for c in (valid, coarse, *done):
        c.close()


def run_povm_control(rng, control):
    """V12c: the formulas of V10 for a four-outcome rank-one POVM in d = 3."""
    d = 3
    _, gam, _ = constants(d)
    for i in range(4):
        A = random_povm(4, d, rng)
        B = grouped_povm(d, (d, d + 1), [1, 2], rng)
        assert len(A) == 4
        Hrow, _ = rows_cols(h_ops(d, pair_sums(A, [M for _, M in B]), gam, d - 2))
        fails = [not same(Hrow[a], sc(gam * w, lift(sub(eye(d), P), d))) for a, (w, P) in enumerate(A)]
        control.that(any(fails), f"instance {i} not detected at any a")


# ------------------------- V13-V14, a projective measurement with k outcomes and its compressions
def check_mixed_povm(d, tag, B, c):
    """B = list of (terms, matrix): a POVM whose elements are positive sums of rank-one projectors."""
    c.that(same(add(*(M for _, M in B)), eye(d)), f"{tag} sum = I")
    for b, (terms, M) in enumerate(B):
        for j, (w, R) in enumerate(terms):
            c.that(w > 0 and same(dag(R), R) and same(mul(R, R), R) and tr(R) == GQ(1),
                   f"{tag} element {b} term {j}")
        c.that(same(add(*(sc(w, R) for w, R in terms)), M), f"{tag} element {b} is the sum of its terms")


def check_blocks(N, tag, E, c):
    """E_1, ..., E_k: Hermitian, mutually orthogonal projectors (zero allowed) of sum I."""
    c.that(same(add(*E), eye(N)), f"{tag} sum E = I")
    for a, X in enumerate(E):
        c.that(same(dag(X), X), f"{tag} E_{a} Hermitian")
        for b in range(a, len(E)):
            c.that(same(mul(X, E[b]), X if a == b else zeros(N)), f"{tag} E_{a} E_{b}")


def lemma3_parents(k, N, E, Fm):
    """G~ and H~ of Lemma 3, entries in Q(i)(sqrt k); H~ also as its pair sums S over Q(i),
    H~ = gamma_k / (k-2) S."""
    r, gam, _ = constants(k)
    I, Fl, G = lift(eye(N), k), [lift(M, k) for M in Fm], []
    for X in E:
        K = add(I, sc(r, lift(X, k)))
        G.append([sc(gam, mul(mul(K, M), K)) for M in Fl])
    S = pair_sums([(F(1), X) for X in E], Fm)
    return G, h_ops(k, S, gam, k - 2), S


def check_identities(k, tag, A, Bm, G, H, ck):
    """Row and column identities with eta0(k), sum G = I, sum H = (1-eta0(k)) I; returns the row sums."""
    _, _, eta0 = constants(k)
    I = lift(eye(len(Bm[0])), k)
    (Grow, Gcol), (Hrow, Hcol) = rows_cols(G), rows_cols(H)
    for a, M in enumerate(A):
        ck["row"].that(same(sub(Grow[a], Hrow[a]), sc(eta0, lift(M, k))), f"{tag} a={a}")
    for b, M in enumerate(Bm):
        ck["col"].that(same(sub(Gcol[b], Hcol[b]), sc(eta0, lift(M, k))), f"{tag} b={b}")
    ck["tot"].that(same(add(*Grow), I), f"{tag} sum G")
    ck["tot"].that(same(add(*Hrow), sc(QS(1, 0, k) - eta0, I)), f"{tag} sum H")
    return Grow, Hrow


def check_constants(k, tag, c):
    r, gam, eta0 = constants(k)
    c.that(r * r == k and gam * r * (r + 1) * 2 == 1 and eta0 * r * 2 == r + 1
           and surely_positive(gam), f"{tag} r, gamma_k, eta0(k)")


# k: (sizes of the k groups, pooled rank-one POVMs of F, group sizes of F except the last)
BLOCKS = {3: [((1, 2, 0), (3, 3), (1, 2)), ((1, 1, 2), (4, 5), (3, 1, 2)), ((1, 2, 4), (7,), (1, 2))],
          4: [((1, 1, 0, 1), (3, 4), (2, 1)), ((2, 0, 1, 1), (4, 4), (1, 3)), ((1, 2, 1, 2), (6, 6), (4, 1))],
          5: [((1, 1, 0, 1, 1), (4, 5), (1, 2)), ((1, 1, 1, 1, 1), (5, 5), (4, 1)), ((2, 1, 1, 1, 2), (7,), (3, 1))],
          6: [((1, 1, 1, 0, 1, 1), (5, 5), (2, 1)), ((1, 1, 1, 1, 1, 1), (6, 6), (1, 5)),
              ((1, 2, 1, 1, 1, 1), (7,), (1, 4))]}


def run_blocks(rng):
    labels = {"val": "E orthogonal projectors of sum I; F_b = sum of positive multiples of rank-one projectors",
              "her": "K = I + sqrt(k) E_a and E_c - E_c' Hermitian (G~, H~ are sums of K F_b K^dagger, coefficients > 0)",
              "row": "sum_b (G~ - H~) = eta0(k) E_a", "row2": "sum_b H~ = gamma_k (I - E_a)",
              "col": "sum_a (G~ - H~) = eta0(k) F_b",
              "col2": "sum_a H~ = gamma_k (k sum_c E_c F_b E_c - F_b)", "tot": "sum G~ = I; sum H~ = (1-eta0(k)) I"}
    for k, plans in BLOCKS.items():
        ck = {x: Check(f"V13 k={k} {v}") for x, v in labels.items()}
        text = []
        for i, (sizes, fam, groups) in enumerate(plans):
            assert len(sizes) == k
            N = sum(sizes)
            basis, E = [P for _, P in random_povm(N, N, rng)], []
            for m in sizes:
                E.append(add(zeros(N), *basis[:m]))
                basis = basis[m:]
            Fx = grouped_povm(N, fam, groups, rng)
            Fm, tag = [M for _, M in Fx], f"k={k} instance {i} (N={N})"
            text.append(f"N={N} {'+'.join(map(str, sizes))} ({','.join(str(rank(M)) for M in Fm)})")
            check_constants(k, tag, ck["val"])
            check_blocks(N, tag, E, ck["val"])
            check_mixed_povm(N, f"{tag} F", Fx, ck["val"])
            for K in [add(eye(N), X) for X in E] + [sub(X, Y) for X, Y in combinations(E, 2)]:
                ck["her"].that(same(dag(K), K), tag)
            G, H, _ = lemma3_parents(k, N, E, Fm)
            _, Hrow = check_identities(k, tag, E, Fm, G, H, ck)
            (_, Hcol), (_, gam, _) = rows_cols(H), constants(k)
            for a, X in enumerate(E):
                ck["row2"].that(same(Hrow[a], sc(gam, lift(sub(eye(N), X), k))), f"{tag} a={a}")
            for b, M in enumerate(Fm):
                pinched = add(*(mul(mul(X, M), X) for X in E))
                ck["col2"].that(same(Hcol[b], sc(gam, lift(sub(sc(k, pinched), M), k))), f"{tag} b={b}")
        print(f"V13 k={k}: dimension, ranks of the E_a, (ranks of the F_b): " + "; ".join(text))
        for c in ck.values():
            c.close()


# (d, sizes of the k groups of the standard basis of C^N)
DILATIONS = [(2, (1, 1, 1)), (2, (2, 1, 1, 1)), (2, (1, 1, 1, 1, 1)),
             (3, (2, 2, 1)), (3, (2, 3, 0)), (3, (1, 1, 1, 2)), (3, (1, 1, 1, 1, 1, 1)),
             (4, (3, 1, 2)), (4, (1, 2, 1, 1)), (4, (2, 1, 1, 1, 1)), (4, (1, 1, 1, 1, 1, 1)),
             (5, (3, 2, 1)), (5, (2, 2, 1, 1)), (5, (2, 1, 1, 1, 1)), (5, (1, 2, 1, 1, 1, 1))]


def closed_forms(d, k, A, Bm, mu, r=None, with_mu=True):
    """G of Proposition 4 on C^d (r and the mu term can be changed for the controls)."""
    r0, gam, _ = constants(k)
    r, out = r0 if r is None else r, []
    for X in A:
        K, X2 = add(lift(eye(d), k), sc(r, lift(X, k))), sub(X, mul(X, X))
        out.append([sc(gam, add(mul(mul(K, lift(M, k)), K), lift(sc(k * m if with_mu else 0, X2), k)))
                    for M, m in zip(Bm, mu)])
    return out


def closed_pair_sums(A, Bm, mu):
    """Sums over c < c', both different from a, of the brackets in H of Proposition 4, over Q(i)."""
    T = {}
    for c, e in combinations(range(len(A)), 2):
        X = sub(A[c], A[e])
        R = sub(add(A[c], A[e]), mul(X, X))
        T[c, e] = [add(mul(mul(X, M), X), sc(m, R)) for M, m in zip(Bm, mu)]
    return [[add(*(T[ce][b] for ce in T if a not in ce)) for b in range(len(Bm))] for a in range(len(A))]


def check_dilation(d, sizes, B, rng, ck, ctl):
    k, N = len(sizes), sum(sizes)
    tag = f"d={d} k={k} N={N}"
    V = [row[:d] for row in random_unitary(N, rng)]
    Vd = dag(V)
    Pc = sub(eye(N), mul(V, Vd))  # projector onto the complement of the range of V
    of = [a for a, m in enumerate(sizes) for _ in range(m)]
    E = [[[GQ(int(i == j and of[i] == a)) for j in range(N)] for i in range(N)] for a in range(k)]
    A, Bm = [mul(mul(Vd, X), V) for X in E], [M for _, M in B]
    mu = [real(tr(M)) / d for M in Bm]

    # (0) the data
    check_constants(k, tag, ck["val"])
    check_blocks(N, tag, E, ck["val"])
    check_mixed_povm(d, f"{tag} B", B, ck["val"])
    ck["val"].that(same(mul(Vd, V), eye(d)), f"{tag} V isometry")
    ck["val"].that(same(mul(Pc, Pc), Pc) and same(dag(Pc), Pc), f"{tag} I - VV^dagger projector")
    ck["val"].that(same(add(*A), eye(d)), f"{tag} sum A = I")
    ck["val"].that(min(mu) > 0 and sum(mu) == 1, f"{tag} mu")
    sharp = [same(mul(X, X), X) for X in A]
    ck["val"].that(not all(sharp), f"{tag} A not projective")

    # (i) F and the compressions
    Fm = [add(mul(mul(V, M), Vd), sc(m, Pc)) for M, m in zip(Bm, mu)]
    ck["F"].that(same(add(*Fm), eye(N)), f"{tag} sum F = I")
    for b, (terms, M) in enumerate(B):
        up = [(w, mul(mul(V, R), Vd)) for w, R in terms]
        ck["F"].that(all(same(mul(R, R), R) and same(dag(R), R) and tr(R) == GQ(1) for _, R in up)
                     and same(add(sc(mu[b], Pc), *(sc(w, R) for w, R in up)), Fm[b]),
                     f"{tag} F_{b} is a positive sum of projectors")
        ck["F"].that(same(mul(mul(Vd, Fm[b]), V), M), f"{tag} V^dagger F_{b} V = B_{b}")
    _, gam, eta0 = constants(k)
    Gt, _, St = lemma3_parents(k, N, E, Fm)
    G, H = closed_forms(d, k, A, Bm, mu), h_ops(k, closed_pair_sums(A, Bm, mu), gam, k - 2)
    VL, VdL = lift(V, k), lift(Vd, k)
    Hc = h_ops(k, [[mul(mul(Vd, M), V) for M in row] for row in St], gam, k - 2)
    for a in range(k):
        for b in range(len(B)):
            ck["cG"].that(same(mul(mul(VdL, Gt[a][b]), VL), G[a][b]), f"{tag} G_{a},{b}")
            ck["cH"].that(same(Hc[a][b], H[a][b]), f"{tag} H_{a},{b}")

    # (ii) the defects are squares
    for a, X in enumerate(A):
        W = mul(mul(Pc, E[a]), V)
        ck["W"].that(same(mul(dag(W), W), sub(X, mul(X, X))), f"{tag} A_{a} - A_{a}^2")
    for c, e in combinations(range(k), 2):
        W, X = mul(mul(Pc, sub(E[c], E[e])), V), sub(A[c], A[e])
        ck["W"].that(same(mul(dag(W), W), sub(add(A[c], A[e]), mul(X, X))), f"{tag} pair {c},{e}")

    # (iii) marginals on C^d
    _, Hrow = check_identities(k, tag, A, Bm, G, H, ck)

    # V16a, V16b
    bad, _ = rows_cols(closed_forms(d, k, A, Bm, mu, r=QS(F(1, 10), 1, k)))
    for a, X in enumerate(A):
        if not same(X, zeros(d)):  # for A_a = 0 the value of r does not matter
            ctl["a"].that(not same(sub(bad[a], Hrow[a]), sc(eta0, lift(X, k))), f"{tag} not detected at a={a}")
    bad, _ = rows_cols(closed_forms(d, k, A, Bm, mu, with_mu=False))
    for a, X in enumerate(A):
        found = not same(sub(bad[a], Hrow[a]), sc(eta0, lift(X, k)))
        ctl["b"].that(found == (not sharp[a]), f"{tag} a={a}")
    return A


def run_dilations(rng, ctl):
    labels = {"val": "V isometry, E standard blocks, A = V^dagger E V POVM and not projective, B POVM, mu weights",
              "F": "(i) F_b = V B_b V^dagger + mu_b (I - VV^dagger) is a POVM and compresses to B_b",
              "cG": "(i) G_ab = V^dagger G~_ab V", "cH": "(i) H_ab = V^dagger H~_ab V",
              "W": "(ii) A_a - A_a^2 and A_c + A_c' - (A_c - A_c')^2 are squares W^dagger W",
              "row": "(iii) sum_b (G - H) = eta0(k) A_a", "col": "(iii) sum_a (G - H) = eta0(k) B_b",
              "tot": "(iii) sum G = I; sum H = (1-eta0(k)) I"}
    for d in (2, 3, 4, 5):
        ck, text = {x: Check(f"V14 d={d} {v}") for x, v in labels.items()}, []
        for sizes in [s for e, s in DILATIONS if e == d]:
            B = grouped_povm(d, (d, d + 1), (1, 2) if d < 4 else (1, 3), rng)
            A = check_dilation(d, sizes, B, rng, ck, ctl)
            text.append(f"k={len(A)} N={sum(sizes)} ({','.join(str(rank(M)) for M in A)}|"
                        f"{','.join(str(rank(M)) for _, M in B)})")
        print(f"V14 d={d}: outcomes, dilation, (ranks of the A_a|ranks of the B_b): " + "; ".join(text))
        for c in ck.values():
            c.close()


# ------------------------------------------------------------------- V15-V16, Proposition 5
LATE = {"V15r": "V15a d=3,4,5: sum_b G = eta_r A_a + g alpha_a (I-P_a) + rho_r alpha_a C^B_a/(d-1)",
        "V15c": "V15a d=3,4,5: sum_a G = eta_r B_b + g beta_b (I-Q_b) + rho_r beta_b C^A_b/(d-1)",
        "V15p": "V15a d=3,4,5: sum_a alpha_a C^B_a = (d-1) I",
        "V15q": "V15a d=3,4,5: sum_b beta_b C^A_b = (d-1) I",
        "V15n": "V15a d=3,4,5: eta_r + g(d-1) + rho_r = 1, eta_r > 0, 0 <= rho_r < 1",
        "V16c": "V16c control: 101/100 rho_r breaks the identities of V15a (r > 0)"}


def pmul(p, q):
    """Product of two polynomials given by their coefficients, constant term first."""
    out = [F(0)] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            out[i + j] += x * y
    return out


def pdiff(p):
    return [i * x for i, x in enumerate(p)][1:]


def run_residual_constants():
    # (b)
    c = Check("V15b d=3..12: (eta_r - rho_r)/(1 - rho_r) = (d(d+1)+4dr+2r^2)/(2d^2+4dr+(d+1)r^2), nine values of r")
    for d in range(3, 13):  # both sides have degree at most 2 over 2 in r: more than 4 points fix the identity
        for r in (F(0), F(1, 3), F(1), F(13, 10), F(3, 2), F(2), F(7, 2), F(5), F(-1, 2)):
            _, eta, rho = residual_constants(d, r)
            c.that((eta - rho) / (1 - rho) == (d * (d + 1) + 4 * d * r + 2 * r * r)
                   / (2 * d * d + 4 * d * r + (d + 1) * r * r), f"d={d} r={r}")
    c.close()
    c = Check("V15b d=3, exact in Q(sqrt 13): r^2+r-3 = 0; value = (9+5r)/(15+4r) = (1+sqrt 13)/6")
    s = QS(0, 1, 13)
    r, target = (s - 1) * F(1, 2), (s + 1) * F(1, 6)
    c.that(r * r + r - 3 == 0, "root")
    c.that((r * r * 2 + r * 12 + 12) * (r * r * 4 + r * 12 + 18).inv() == target, "f_3(r)")
    c.that((r * 5 + 9) * (r * 4 + 15).inv() == target, "(9+5r)/(15+4r)")
    c.close()

    # (c)
    names = {"n": "V15c d=3..200: numerator of f_d' = 2d(d-1)(2d-(d-1)r-2r^2), coefficient by coefficient",
             "s": "V15c d=3..200: exact in Q(sqrt(d^2+14d+1)): r*_d is a root and f_d(r*_d) = (2d+2r*)/(2d+(d+1)r*)",
             "m": "V15c d=3..200: r*_d > 0, the other root < 0 and f_d' > 0 at r = 0 (r*_d is the maximum on r >= 0)",
             "<": "V15c d=4..200: f_d(r*_d) < eta_star(d)",
             "3": "V15c d=3: eta_star(3) < f_3(r*_3) = (1+sqrt 13)/6 < eta0(3)"}
    ck, table = {k: Check(v) for k, v in names.items()}, []
    for d in range(3, 201):
        t = f"d={d}"
        num, den = [F(d * (d + 1)), F(4 * d), F(2)], [F(2 * d * d), F(4 * d), F(d + 1)]
        lhs = [x - y for x, y in zip(pmul(pdiff(num), den), pmul(num, pdiff(den)))]
        rhs = [2 * d * (d - 1) * F(x) for x in (2 * d, 1 - d, -2, 0)]
        ck["n"].that(lhs == rhs, t)

        n = d * d + 14 * d + 1
        R = (QS(0, 1, n) - (d - 1)) * F(1, 4)
        val = (R * R * num[2] + R * num[1] + num[0]) * (R * R * den[2] + R * den[1] + den[0]).inv()
        ck["s"].that(R * R * 2 + R * (d - 1) - 2 * d == 0
                     and val == (R * 2 + 2 * d) * (R * (d + 1) + 2 * d).inv(), t)

        rs, rd = (root(n) - (d - 1)) * F(1, 4), d * (root(4 * d + 5) - 1) / F(2 * (d + 1))
        other = (iv(-(d - 1)) - root(n)) * F(1, 4)
        ck["m"].that(rs.lo > 0 and other.hi < 0 and rhs[0] > 0, t)
        best = (2 * d + 2 * rs) / (2 * d + (d + 1) * rs)
        estar = (2 * d * d + (d * d + 1) * rd) / (2 * d * d * (1 + rd))
        eta0 = (iv(1) / root(d) + 1) * F(1, 2)
        if d > 3:
            ck["<"].that(best.hi < estar.lo, t)
        else:
            v13 = (root(13) + 1) * F(1, 6)
            ck["3"].that(val == QS(F(1, 6), F(1, 12), 52), f"{t} exact value, sqrt 52 = 2 sqrt 13")
            ck["3"].that(estar.hi < v13.lo and v13.hi < eta0.lo, f"{t} (1+sqrt 13)/6")
            ck["3"].that(estar.hi < best.lo and best.hi < eta0.lo, f"{t} f_3")
        if d < 10:
            table.append((d, rs, best, estar, eta0))
    for c in ck.values():
        c.close()
    print("   d       r*_d    f_d(r*_d)   eta_star       eta0")
    for d, *x in table:
        print(f"{d:4d}   " + "   ".join(decimals(v, 6) for v in x))


# ------------------------------------------------------------- V17-V18, flat noise (Proposition 6)
LATE2 = {"V17d": "V17 d=3,4,5: T(P_a,Q_b) = D_ab on the instances of V1-V6",
         "V18r": "V18(iv) d=3,4,5: G of [DFK] (60) minus eta0 A leaves (gamma/2) alpha_a [I-2P_a+d Phi_B(P_a)], trace gamma alpha_a (d-1)",
         "V18c": "V18(iv) d=3,4,5: mirror image, noise on B",
         "V18f": "V18(iv) d=3,4,5: tr(M)I/(d-1) - M = (gamma/2) alpha_a [I+2P_a-d Phi_B(P_a)], the flatness condition of Section 9, and mirror"}


def ident(M):
    """Identity matrix with entries in the same field as M."""
    z = M[0][0] * 0
    return [[z + 1 if i == j else z for j in range(len(M))] for i in range(len(M))]


def t_map(X, Y):
    """T(X,Y) = (trX trY - trXY) I - trY X - trX Y + {X,Y}."""
    x, y, XY = tr(X), tr(Y), mul(X, Y)
    return add(sc(x * y - tr(XY), ident(X)), sc(y * -1, X), sc(x * -1, Y), XY, mul(Y, X))


def check_dfk_noise(d, tag, A, B, c2, AC, D, CA, CB, ck):
    """V17 (T on projectors) and V18(iv), entries in Q(i)(sqrt d), r = sqrt d."""
    NA, NB, I = range(len(A)), range(len(B)), eye(d)
    r, gam, eta0 = constants(d)
    half = gam * F(1, 2)
    G = []
    for a in NA:
        row = []
        for b in NB:
            ck["V17d"].that(same(t_map(A[a][1], B[b][1]), D[a][b]), f"{tag} {a},{b}")
            U = add(lift(add(A[a][1], sc(d * c2[a][b], B[b][1])), d), sc(r, lift(AC[a][b], d)))
            V = add(lift(add(B[b][1], sc(d * c2[a][b], A[a][1])), d), sc(r, lift(AC[a][b], d)))
            row.append(sc(half * A[a][0] * B[b][0], add(U, V)))
        G.append(row)
    Grow, Gcol = rows_cols(G)
    for key, X, sums, C in (("V18r", A, Grow, CB), ("V18c", B, Gcol, CA)):
        for a, (w, P) in enumerate(X):
            M = sub(sums[a], sc(eta0 * w, lift(P, d)))
            dphi = add(C[a], P)  # d Phi_B(P_a), respectively d Phi_A(Q_b)
            ck[key].that(same(M, sc(half * w, lift(add(I, sc(-2, P), dphi), d)))
                         and tr(M) == gam * w * (d - 1), f"{tag} outcome {a}")
            ck["V18f"].that(same(sub(sc(gam * w, lift(I, d)), M), sc(half * w, lift(sub(add(I, sc(2, P)), dphi), d))),
                            f"{tag} {key} outcome {a}")


def flatten(B, d):
    """The flat POVM (tr(X) I - X)/(d-1) of a POVM X given as a list of (terms, matrix)."""
    return [sc(F(1, d - 1), sub(sc(tr(M), eye(d)), M)) for _, M in B]


def run_flat(rng):
    labels = {"val": "M', N' are POVMs, elements = positive sums of rank-one projectors",
              "sum": "sum_b T(X,N'_b) = (d-2)(tr(X) I - X) for random Hermitian X",
              "inv": "M, N are POVMs and M'_a = tr(M_a) I - (d-1) M_a, N'_b = tr(N_b) I - (d-1) N_b",
              "pos": "T(M'_a,N'_b) = sum of positive multiples of D = T(R,S), D^2 = (1-c2) D, 0 <= c2 <= 1",
              "row": "Lemma 4: sum_b H = M_a", "col": "Lemma 4: sum_a H = N_b"}
    for d in (3, 4, 5):
        ck, text = {x: Check(f"V17 d={d} {v}") for x, v in labels.items()}, []
        for i, (fa, ga, fb, gb) in enumerate((((d,), (1,), (d + 1,), (2,)),
                                              ((d + 1,), (1, 2), (d, d), (1, 2, d - 1)))):
            Mx, Nx = grouped_povm(d, fa, ga, rng), grouped_povm(d, fb, gb, rng)
            tag = f"d={d} instance {i}"
            text.append("|".join(",".join(str(rank(X)) for _, X in P) for P in (Mx, Nx)))
            check_mixed_povm(d, f"{tag} M'", Mx, ck["val"])
            check_mixed_povm(d, f"{tag} N'", Nx, ck["val"])
            for j in range(4):
                X = zeros(d)
                for p in range(d):
                    X[p][p] = GQ(F(rng.randint(-9, 9), rng.randint(1, 4)))
                    for q in range(p + 1, d):
                        z = GQ(F(rng.randint(-9, 9), rng.randint(1, 4)), F(rng.randint(-9, 9), rng.randint(1, 4)))
                        X[p][q], X[q][p] = z, z.conj()
                ck["sum"].that(same(add(*(t_map(X, Y) for _, Y in Nx)), sc(d - 2, sub(sc(tr(X), eye(d)), X))),
                               f"{tag} X{j}")
            M, N = flatten(Mx, d), flatten(Nx, d)
            for P, Px in ((M, Mx), (N, Nx)):
                ck["inv"].that(same(add(*P), eye(d)), f"{tag} sum = I")
                for a, X in enumerate(P):
                    ck["inv"].that(same(sub(sc(tr(X), eye(d)), sc(d - 1, X)), Px[a][1]), f"{tag} element {a}")
            Ts = [[t_map(X, Y) for _, Y in Nx] for _, X in Mx]
            for a, (ta, _) in enumerate(Mx):
                for b, (tb, _) in enumerate(Nx):
                    parts = []
                    for v, R in ta:
                        for w, S in tb:
                            c2, T = real(tr(mul(R, S))), t_map(R, S)
                            ck["pos"].that(v * w > 0 and 0 <= c2 <= 1 and same(dag(T), T)
                                           and same(mul(T, T), sc(1 - c2, T)), f"{tag} term of {a},{b}")
                            parts.append(sc(v * w, T))
                    ck["pos"].that(same(add(*parts), Ts[a][b]), f"{tag} T_{a},{b}")
            H = [[sc(F(1, (d - 1) * (d - 2)), T) for T in row] for row in Ts]
            Hrow, Hcol = rows_cols(H)
            for a, X in enumerate(M):
                ck["row"].that(same(Hrow[a], X), f"{tag} a={a}")
            for b, X in enumerate(N):
                ck["col"].that(same(Hcol[b], X), f"{tag} b={b}")
        print(f"V17 d={d}: ranks of the elements (M'|N'): " + "; ".join(text))
        for c in ck.values():
            c.close()


def flat_family(d, A, Bm, u, u2):
    """x^2, N'_b and the operators G_ab, H_ab of Proposition 6(a), without positivity claims.  Entries of A
    and B in one field of this file; u and u2 = u^2 rational."""
    I, x2 = ident(Bm[0]), 1 / F(d + 2 * u + u2)
    Np = [add(sc(tr(M), I), sc(u2 - d + 1, M), sc(-u2, phi(A, M))) for M in Bm]
    G, H = [], []
    for w, P in A:
        K = add(I, sc(F(u), P))
        G.append([sc(x2 * w, mul(mul(K, M), K)) for M in Bm])
        H.append([sc(x2 * w / (d - 2), t_map(P, X)) for X in Np])
    return x2, Np, G, H


def check_flat_identities(d, tag, A, Bm, u, ck):
    x2, Np, G, H = flat_family(d, A, Bm, u, u * u)
    I, val = ident(Bm[0]), x2 * (1 + u) ** 2
    ck["N"].that(same(add(*Np), I), f"{tag} sum N'")
    for b, M in enumerate(Bm):
        ck["N"].that(tr(Np[b]) == tr(M), f"{tag} tr N'_{b}")
    (Grow, Gcol), (Hrow, Hcol) = rows_cols(G), rows_cols(H)
    for a, (w, P) in enumerate(A):
        ck["row"].that(same(sub(Grow[a], Hrow[a]), sc(val * w, P)), f"{tag} a={a}")
        ck["row"].that(same(Hrow[a], sc(x2 * w, sub(I, P))), f"{tag} sum_b H, a={a}")
    for b, M in enumerate(Bm):
        ck["col"].that(same(sub(Gcol[b], Hcol[b]), sc(val, M)), f"{tag} b={b}")
    ck["tot"].that(same(add(*Grow), I), f"{tag} sum G")
    ck["tot"].that(same(add(*Hrow), sc(1 - val, I)), f"{tag} sum H")
    return x2, val, Np


def hesse_sic():
    """Nine vectors (0,1,-1)/sqrt 2 under cyclic shifts and phases diag(1,w^k,w^2k); weights 1/3."""
    w = QS(F(-1, 2), GQ(0, F(1, 2)), 3)  # exp(2 pi i/3)
    one, zero, out = QS(1, 0, 3), QS(0, 0, 3), []
    pw = [one, w, w * w]
    for s in range(3):
        for k in range(3):
            v = [zero] * 3
            v[(1 + s) % 3], v[(2 + s) % 3] = one, one * -1
            v = [pw[(j * k) % 3] * x for j, x in enumerate(v)]
            out.append((F(1, 3), sc(F(1, 2), ketbra(v, v))))
    return out


def four_bases():
    """Computational basis and the bases with entries w^(m i^2 + k i)/sqrt 3, m = 0,1,2; weights 1/4."""
    w = QS(F(-1, 2), GQ(0, F(1, 2)), 3)
    pw = [QS(1, 0, 3), w, w * w]
    out = [(F(1, 4), lift(P, 3)) for _, P in comp_basis(3)]
    for m in range(3):
        for k in range(3):
            v = [pw[(m * i * i + k * i) % 3] for i in range(3)]
            out.append((F(1, 4), sc(F(1, 3), ketbra(v, v))))
    return out


def run_prop6(rng):
    # (i)
    labels = {"val": "A rank-one POVM, B POVM of mixed ranks", "N": "sum N'_b = I, tr N'_b = tr B_b",
              "row": "sum_b (G-H) = x^2(1+u)^2 A_a; sum_b H = x^2 alpha_a (I-P_a)",
              "col": "sum_a (G-H) = x^2(1+u)^2 B_b", "tot": "sum G = I; sum H = (1-x^2(1+u)^2) I"}
    us = (F(0), F(1, 2), F(1), F(17, 10), F(5, 2))
    for d in (3, 4, 5):
        ck, text = {x: Check(f"V18(i) d={d} {v}") for x, v in labels.items()}, []
        for i, (n, fam, groups) in enumerate(((d + 1, (d, d + 1), (1, 2)), (d + 2, (d + 1,), (2, 1)))):
            A, B = random_povm(n, d, rng), grouped_povm(d, fam, groups, rng)
            tag = f"d={d} instance {i}"
            check_mixed_povm(d, f"{tag} A", [([(w, P)], sc(w, P)) for w, P in A], ck["val"])
            check_mixed_povm(d, f"{tag} B", B, ck["val"])
            text.append(f"n_A={len(A)} ({','.join(str(rank(M)) for _, M in B)})")
            for u in us:
                check_flat_identities(d, f"{tag} u={u}", A, [M for _, M in B], u, ck)
        print(f"V18(i) d={d}: outcomes of A, (ranks of the B_b): " + "; ".join(text)
              + "; u = " + ", ".join(map(str, us)))
        for c in ck.values():
            c.close()

    # (ii), (v)
    d, u, one = 3, F(2), QS(1, 0, 3)
    ctl = Check("V18(v) control: u^2 = 3 or 5 in place of u^2 = d+1 = 4 breaks N'_b = B_b for the SIC, B_b not prop. to I")
    for name, A in (("Hesse SIC, 9 outcomes", hesse_sic()), ("four mutually unbiased bases, 12 outcomes", four_bases())):
        c = Check(f"V18(ii) {name}: rank-one POVM, overlaps, sum_a alpha_a P_a x P_a = (I+F)/4")
        c.that(same(add(*(sc(w, P) for w, P in A)), lift(eye(d), 3)), "sum A = I")
        for a, (w, P) in enumerate(A):
            c.that(w > 0 and same(mul(P, P), P) and same(dag(P), P) and tr(P) == one, f"P_{a}")
        for (a, (_, P)), (b, (_, Q)) in combinations(enumerate(A), 2):
            want = F(1, 4) if len(A) == 9 else F(0) if a // 3 == b // 3 else F(1, 3)
            c.that(tr(mul(P, Q)) == want, f"overlap {a},{b}")
        for i in range(d):
            for j in range(d):
                for k in range(d):
                    for m in range(d):  # entry <i k| . |j m>
                        s = QS(0, 0, 3)
                        for w, P in A:
                            s = s + P[i][j] * P[k][m] * w
                        c.that(s == F(int(i == j and k == m) + int(i == m and k == j), 4), f"entry {i}{k},{j}{m}")
        c.close()
        ck = {x: Check(f"V18(ii) {name}, u = 2: {v}") for x, v in (
            ("phi", "Phi_A(X) = (X + tr(X) I)/4 for random X; N'_b = B_b"), ("N", labels["N"]),
            ("row", "sum_b (G-H) = (9/11) A_a; sum_b H = x^2 alpha_a (I-P_a)"),
            ("col", "sum_a (G-H) = (9/11) B_b"), ("tot", "sum G = I; sum H = (2/11) I; B is a POVM"))}
        for j in range(4):
            X = [[QS(GQ(rng.randint(-5, 5), rng.randint(-5, 5)), GQ(rng.randint(-5, 5), rng.randint(-5, 5)), 3)
                  for _ in range(d)] for _ in range(d)]
            ck["phi"].that(same(phi(A, X), sc(F(1, 4), add(X, sc(tr(X), ident(X))))), f"X{j}")
        for i, (fam, groups) in enumerate((((3, 4), (1, 2)), ((4,), (1, 1)))):
            B = grouped_povm(d, fam, groups, rng)
            check_mixed_povm(d, f"B{i}", B, ck["tot"])
            Bm = [lift(M, 3) for _, M in B]
            x2, val, Np = check_flat_identities(d, f"B{i}", A, Bm, u, ck)
            ck["tot"].that(x2 == F(1, 11) and val == F(9, 11), "value 9/11")
            for b, M in enumerate(Bm):
                ck["phi"].that(same(Np[b], M), f"B{i} N'_{b}")
            if len(A) == 9:
                for u2 in (3, 5):
                    for b, M in enumerate(Bm):
                        bad = add(sc(tr(M), ident(M)), sc(u2 - d + 1, M), sc(-u2, phi(A, M)))
                        if not same(M, sc(tr(M) * F(1, 3), ident(M))):
                            ctl.that(not same(bad, M), f"u^2={u2} B{i} element {b}")
        for c in ck.values():
            c.close()

    # (iii)
    c = Check("V18(iii) d=3..200: (1+s)^2/(2d+1+2s) > eta0(d), s = sqrt(d+1)")
    e = Check("V18(iii) d=3..200, exact in Q(sqrt d): (1+sqrt d)^2/(d+2 sqrt d+d) = eta0(d)")
    p = Check("V18(iii) d=3..200: 3 sqrt d + 2s(sqrt d - 1) - 2d - 1 > sqrt d - 1 > 0 (last step of the proof of (b))")
    c.that((1 + 2) ** 2 / F(2 * 3 + 1 + 2 * 2) == F(9, 11), "d=3")
    for d in range(3, 201):
        s, rt = root(d + 1), root(d)
        val = (1 + s) * (1 + s) / (2 * d + 1 + 2 * s)
        c.that(val.lo > ((iv(1) / rt + 1) * F(1, 2)).hi, f"d={d}")
        q, (_, _, eta0) = QS(0, 1, d), constants(d)
        e.that((q + 1) * (q + 1) * (q * 2 + 2 * d).inv() == eta0, f"d={d}")
        p.that((3 * rt + 2 * s * (rt - 1) - 2 * d - 1 - (rt - 1)).lo > 0 and rt.lo > 1, f"d={d}")
    for x in (c, e, p):
        x.close()
    return ctl


def main():
    print(f"Exact verifier; seed {SEED}; [n] = number of identities or inequalities checked")
    late = {k: Check(v) for k, v in {**LATE, **LATE2}.items()}
    controls = run_general(late)
    v9c = Check("V9c control: eta0 + 1/1000 breaks the V7 marginal identities")
    run_unbiased(v9c)
    run_constants()
    for c in (*controls.values(), v9c):
        c.close()
    rng = random.Random(SEED + 1)  # V1-V9 keep their own generator
    ctl = {"a": Check("V12a control: d-1 in place of d-2 in H breaks (ii)"),
           "b": Check("V12b control: r = sqrt d + 1/10 in G breaks (i)"),
           "c": Check("V12c control: d=3, four-outcome rank-one POVM in place of the basis breaks (ii)")}
    run_theorem3(rng, ctl)
    run_corollary(rng)
    run_povm_control(rng, ctl["c"])
    for c in ctl.values():
        c.close()
    rng = random.Random(SEED + 2)  # V13-V14 keep their own generator
    run_blocks(rng)
    ctl = {"a": Check("V16a control: r = sqrt k + 1/10 in G of V14 breaks (iii) row identity for every A_a != 0"),
           "b": Check("V16b control: G of V14 without its mu term breaks (iii) row identity iff A_a^2 != A_a")}
    run_dilations(rng, ctl)
    for k in LATE:
        if k != "V16c":
            late[k].close()
    run_residual_constants()
    for c in (*ctl.values(), late["V16c"]):
        c.close()
    rng = random.Random(SEED + 3)  # V17-V18 keep their own generator
    late["V17d"].close()
    run_flat(rng)
    ctl = run_prop6(rng)
    for k in ("V18r", "V18c", "V18f"):
        late[k].close()
    ctl.close()
    print(f"checks counted: {TOTAL[0]}")
    print(f"RESULT: FAILED ({len(FAILED)})" if FAILED else "RESULT: ALL PASS")
    return 1 if FAILED else 0


if __name__ == "__main__":
    sys.exit(main())
