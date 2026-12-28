"""Ricerca numerica (non una prova) di un genitore universale h_ab per il rumore residuo di DFK (60).
Obiettivo: h_ab = somma_m zeta_m O^(m)_ab con
  somma_b beta_b h_ab = I - 2 P_a + d Phi_B(P_a),  somma_a alpha_a h_ab = I - 2 Q_b + d Phi_A(Q_b),
e h_ab >= 0 per ogni coppia di POVM di rango uno. I vincoli sui marginali si ricavano numericamente;
poi si massimizza s con h_ab >= s I su un insieme di istanze e si prova su istanze nuove.
Uso: python cerca_genitore.py d livello [seme]   (livello 1 = famiglia piccola, 2 = estesa)"""
import io
import sys

import cvxpy as cp
import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")


def rand_povm(d, n, rng, skew=0.0):
    z = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    q, r = np.linalg.qr(z)
    q = q * (np.diag(r) / np.abs(np.diag(r)))
    v = q[:, :d]
    if skew > 0:
        w = np.exp(skew * rng.normal(size=n))
        v = v * np.sqrt(w)[:, None]
        s = v.conj().T @ v
        e, u = np.linalg.eigh(s)
        v = v @ (u @ np.diag(e ** -0.5) @ u.conj().T)
    vecs = v.conj()
    alpha = np.sum(np.abs(vecs) ** 2, axis=1)
    return alpha, vecs / np.sqrt(alpha)[:, None]


def special(d, kind, rng):
    eye = np.eye(d, dtype=complex)
    if kind == "mub":
        f = np.array([[np.exp(2j * np.pi * i * j / d) for j in range(d)] for i in range(d)]) / np.sqrt(d)
        return (np.ones(d), eye), (np.ones(d), f.T.copy())
    if kind == "vicine":  # due basi quasi uguali
        g = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        h = 0.15 * (g + g.conj().T)
        e, u = np.linalg.eigh(h)
        rot = u @ np.diag(np.exp(1j * e)) @ u.conj().T
        return (np.ones(d), eye), (np.ones(d), rot.T.copy())
    if kind == "piatto":  # base canonica contro POVM piatto a n esiti
        n = d + 1 + int(rng.integers(0, 3))
        w = np.exp(2j * np.pi / n)
        f = np.array([[w ** (b * j) for j in range(d)] for b in range(n)]) / np.sqrt(d)
        return (np.ones(d), eye), (np.full(n, d / n), f)
    raise ValueError(kind)


def proj(k):
    return np.outer(k, k.conj())


def luders(povm, x):
    al, ks = povm
    out = np.zeros_like(x)
    for a, k in zip(al, ks):
        p = proj(k)
        out += a * p @ x @ p
    return out


def acomm(x, y):
    return x @ y + y @ x


def comp_terms(povm, a):
    al, ks = povm
    out = []
    for k in range(len(al)):
        if k == a:
            continue
        v = ks[k] - ks[a] * (ks[a].conj() @ ks[k])
        n2 = np.real(v.conj() @ v)
        if n2 > 1e-13:
            out.append((al[k] * n2, proj(v / np.sqrt(n2))))
    return out


def t_block(povm, a, x):
    out = np.zeros_like(x)
    for w, e in comp_terms(povm, a):
        out += w * e @ x @ e
    return out


def phi2(povm, x):
    al, ks = povm
    d = x.shape[0]
    out = np.zeros_like(x)
    for a in range(len(al)):
        out += al[a] * t_block(povm, a, x)
    return out / (d - 1)


def pairdiff(povm, a, x):
    """somma_{k<l} mu_k mu_l (P_k - P_l) x (P_k - P_l), mu_k = alpha_k (1 - c_ka^2)."""
    al, ks = povm
    mu = [al[k] * (1 - abs(ks[a].conj() @ ks[k]) ** 2) for k in range(len(al))]
    ps = [proj(k) for k in ks]
    out = np.zeros_like(x)
    for k in range(len(al)):
        for l in range(k + 1, len(al)):
            dm = ps[k] - ps[l]
            out += mu[k] * mu[l] * dm @ x @ dm
    return out


def terms(pa, pb, a, b, d, level):
    """Lista di (nome, operatore) per la coppia (a, b); simmetrica nello scambio A <-> B."""
    al, ka = pa
    be, kb = pb
    p, q = proj(ka[a]), proj(kb[b])
    eye = np.eye(d, dtype=complex)
    c2 = abs(ka[a].conj() @ kb[b]) ** 2
    fa_q, fb_p = luders(pa, q), luders(pb, p)
    g_a = np.real(np.trace(p @ fa_q))
    g_b = np.real(np.trace(q @ fb_p))
    out = [("I", eye), ("c2 I", c2 * eye), ("P+Q", p + q), ("c2 (P+Q)", c2 * (p + q)), ("{P,Q}", acomm(p, q)),
           ("FA(Q)+FB(P)", fa_q + fb_p), ("{P,FA(Q)}+{Q,FB(P)}", acomm(p, fa_q) + acomm(q, fb_p)),
           ("(gA+gB) I", (g_a + g_b) * eye)]
    if level >= 2:
        fa_p, fb_q = luders(pa, p), luders(pb, q)  # termini "propri"
        s_a = np.real(np.trace(p @ fa_p))
        s_b = np.real(np.trace(q @ fb_q))
        q_ba = np.real(np.trace(p @ fb_p))
        q_ab = np.real(np.trace(q @ fa_q))
        out += [("gA P + gB Q", g_a * p + g_b * q), ("gB P + gA Q", g_b * p + g_a * q),
                ("(gA+gB){P,Q}", (g_a + g_b) * acomm(p, q)), ("c2 {P,Q}", c2 * acomm(p, q)), ("c4 I", c2 * c2 * eye),
                ("c4 (P+Q)", c2 * c2 * (p + q)),
                ("FA(P)+FB(Q)", fa_p + fb_q), ("{Q,FA(P)}+{P,FB(Q)}", acomm(q, fa_p) + acomm(p, fb_q)),
                ("{P,FA(P)}+{Q,FB(Q)}", acomm(p, fa_p) + acomm(q, fb_q)),
                ("FA(FA(Q))+FB(FB(P))", luders(pa, fa_q) + luders(pb, fb_p)),
                ("FB(FA(Q))+FA(FB(P))", luders(pb, fa_q) + luders(pa, fb_p)),
                ("FA(FB(Q))+FB(FA(P))", luders(pa, fb_q) + luders(pb, fa_p)),
                ("{P,FB(P)}+{Q,FA(Q)}", acomm(p, fb_p) + acomm(q, fa_q)),
                ("{Q,FA(Q)}'+{P,FB(P)}' c2", c2 * (acomm(p, fb_p) + acomm(q, fa_q))),
                ("FA({P,Q})+FB({P,Q})", luders(pa, acomm(p, q)) + luders(pb, acomm(p, q))),
                ("(sA+sB) I", (s_a + s_b) * eye), ("(qBa+qAb) I", (q_ba + q_ab) * eye),
                ("sA P + sB Q", s_a * p + s_b * q), ("qBa P + qAb Q", q_ba * p + q_ab * q),
                ("qBa Q + qAb P", q_ba * q + q_ab * p), ("c2 (FA(Q)+FB(P))", c2 * (fa_q + fb_p)),
                ("P FB(P) P.. FB(P)+FA(Q) proprio", fb_p @ p @ fb_p + fa_q @ q @ fa_q),
                ("FA(Q) P FA(Q) + FB(P) Q FB(P)", fa_q @ p @ fa_q + fb_p @ q @ fb_p)]
    if level >= 3:
        ta, tb = t_block(pa, a, q), t_block(pb, b, p)
        t_a = np.real(np.trace(ta @ q))
        t_b = np.real(np.trace(tb @ p))
        cp_a = (eye - p) @ fa_q @ (eye - p)
        cp_b = (eye - q) @ fb_p @ (eye - q)
        out += [("TA+TB", ta + tb), ("F2A(Q)+F2B(P)", phi2(pa, q) + phi2(pb, p)), ("c2 (TA+TB)", c2 * (ta + tb)),
                ("{P,TB}+{Q,TA}", acomm(p, tb) + acomm(q, ta)), ("compr FA(Q) + compr FB(P)", cp_a + cp_b),
                ("TA(FB(P))+TB(FA(Q))", t_block(pa, a, fb_p) + t_block(pb, b, fa_q)),
                ("(tA+tB) I", (t_a + t_b) * eye), ("tA Q + tB P", t_a * q + t_b * p), ("tA P + tB Q", t_a * p + t_b * q),
                ("pairdiff A(Q)+B(P)", pairdiff(pa, a, q) + pairdiff(pb, b, p)),
                ("TA(P)+TB(Q) incr", t_block(pa, a, tb) + t_block(pb, b, ta)),
                ("F2 compr", (eye - p) @ phi2(pa, q) @ (eye - p) + (eye - q) @ phi2(pb, p) @ (eye - q))]
    return out


def instance_ops(pa, pb, d, level):
    na, nb = len(pa[0]), len(pb[0])
    ops = [[terms(pa, pb, a, b, d, level) for b in range(nb)] for a in range(na)]
    return ops


def marginal_rows(pa, pb, ops, d):
    """Equazioni lineari su zeta dai due marginali (parti reale e immaginaria)."""
    al, ka = pa
    be, kb = pb
    na, nb = len(al), len(be)
    m = len(ops[0][0])
    rows, rhs = [], []
    eye = np.eye(d, dtype=complex)
    for a in range(na):
        tgt = eye - 2 * proj(ka[a]) + d * luders(pb, proj(ka[a]))
        cols = [sum(be[b] * ops[a][b][j][1] for b in range(nb)) for j in range(m)]
        for part in (np.real, np.imag):
            rows.append(np.stack([part(c).ravel() for c in cols], axis=1))
            rhs.append(part(tgt).ravel())
    for b in range(nb):
        tgt = eye - 2 * proj(kb[b]) + d * luders(pa, proj(kb[b]))
        cols = [sum(al[a] * ops[a][b][j][1] for a in range(na)) for j in range(m)]
        for part in (np.real, np.imag):
            rows.append(np.stack([part(c).ravel() for c in cols], axis=1))
            rhs.append(part(tgt).ravel())
    return np.concatenate(rows), np.concatenate(rhs)


def make_instances(d, rng, count):
    inst = []
    shapes = [(d, d), (d, d + 1), (d + 1, d + 1), (d + 2, d + 2), (d, 2 * d), (d * d, d + 1), (d * d, d * d)]
    for i in range(count):
        r = i % 10
        if r == 0:
            inst.append(special(d, "mub", rng))
        elif r == 1:
            inst.append(special(d, "vicine", rng))
        elif r == 2:
            inst.append(special(d, "piatto", rng))
        else:
            na, nb = shapes[int(rng.integers(len(shapes)))]
            sk = float(rng.choice([0.0, 0.7, 1.5]))
            inst.append((rand_povm(d, na, rng, sk), rand_povm(d, nb, rng, sk)))
    return inst


def main():
    d = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    level = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    rng = np.random.default_rng(seed)
    train = make_instances(d, rng, 24)
    all_ops = [instance_ops(pa, pb, d, level) for pa, pb in train]
    names = [t[0] for t in all_ops[0][0][0]]
    m = len(names)
    big_a, big_b = zip(*[marginal_rows(pa, pb, ops, d) for (pa, pb), ops in zip(train, all_ops)])
    big_a, big_b = np.concatenate(big_a), np.concatenate(big_b)
    sol, res, rank, sv = np.linalg.lstsq(big_a, big_b, rcond=1e-9)
    resid = np.abs(big_a @ sol - big_b).max()
    _, s_all, vt = np.linalg.svd(big_a, full_matrices=True)
    tol = 1e-8 * s_all[0]
    r = int((s_all > tol).sum())
    null = vt[r:].T  # m x (m - r)
    print("d=%d livello=%d termini=%d rango vincoli=%d liberi=%d residuo marginali=%.2e" % (d, level, m, r, m - r, resid))
    if resid > 1e-7:
        print("ATTENZIONE: i marginali non si possono soddisfare con questa famiglia")
        return
    z = cp.Variable(null.shape[1])
    s = cp.Variable()
    zeta = sol + null @ z
    cons = []
    for (pa, pb), ops in zip(train, all_ops):
        for a in range(len(pa[0])):
            for b in range(len(pb[0])):
                mats = [t[1] for t in ops[a][b]]
                h = sum(zeta[j] * mats[j] for j in range(m))
                cons.append(h - s * np.eye(d) >> 0)
    prob = cp.Problem(cp.Maximize(s), cons + [s <= 1])
    prob.solve(solver=cp.CLARABEL)
    print("stato:", prob.status, " s* = %+.6e" % s.value)
    zv = sol + null @ z.value
    for nm, val in zip(names, zv):
        print("   %-34s %+.6f" % (nm, val))
    # prova su istanze nuove
    test = make_instances(d, np.random.default_rng(seed + 1000), 60)
    worst = 1e9
    for pa, pb in test:
        ops = instance_ops(pa, pb, d, level)
        aa, bb = marginal_rows(pa, pb, ops, d)
        assert np.abs(aa @ zv - bb).max() < 1e-6
        for a in range(len(pa[0])):
            for b in range(len(pb[0])):
                h = sum(zv[j] * ops[a][b][j][1] for j in range(m))
                worst = min(worst, np.linalg.eigvalsh((h + h.conj().T) / 2)[0])
    print("prova su 60 istanze nuove: autovalore minimo %+.6e" % worst)


if __name__ == "__main__":
    main()
