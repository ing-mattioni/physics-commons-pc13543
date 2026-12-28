"""Exact-arithmetic checks for the note "Jointly measurable noise: a bound for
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


def run_general():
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
            check_instance(d, f"d={d} pair {i} ({len(A)},{len(B)})", A, B, {**ck, **controls})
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


def main():
    print(f"Exact verifier; seed {SEED}; [n] = number of identities or inequalities checked")
    controls = run_general()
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
    print(f"checks counted: {TOTAL[0]}")
    print(f"RESULT: FAILED ({len(FAILED)})" if FAILED else "RESULT: ALL PASS")
    return 1 if FAILED else 0


if __name__ == "__main__":
    sys.exit(main())
