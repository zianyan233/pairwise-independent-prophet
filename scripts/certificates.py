"""Fixed-marginal coupling LP. SciPy proposes solutions, Fractions certify them."""
from fractions import Fraction as F
from itertools import combinations, product

import argparse
import json
from pathlib import Path

from stopping import check_law

CERTIFICATES = Path(__file__).with_name("lp_certificates.json")


def sparse_matrix(rows, columns):
    from scipy.sparse import coo_matrix
    entries = [(i, j, float(x)) for i, row in enumerate(rows) for j, x in row.items()]
    i, j, x = zip(*entries)
    return coo_matrix((x, (i, j)), shape=(len(rows), columns)).tocsr()


def program(marginals):
    """Each marginal is a dict from nonnegative reward to its positive probability."""
    n = len(marginals)
    assert all(sum(m.values()) == 1 and min(m.values()) > 0 and min(m) >= 0
               for m in marginals)
    atoms = list(product(*marginals))
    # Masses are scaled so the prophet's expectation is one.
    equalities = [{j: max(a) for j, a in enumerate(atoms) if max(a)}]
    eq_rhs = [F(1)]
    tests = [((i,), (v,), p) for i, m in enumerate(marginals)
             for v, p in list(m.items())[1:]]
    for i, k in combinations(range(n), 2):
        for v, p in list(marginals[i].items())[1:]:
            for w, q in list(marginals[k].items())[1:]:
                tests.append(((i, k), (v, w), p*q))
    for ix, values, prob in tests:
        row = {j: int(tuple(a[i] for i in ix) == values) - prob
               for j, a in enumerate(atoms)}
        equalities.append(row)
        eq_rhs.append(F(0))

    descendants = {}
    for j, a in enumerate(atoms):
        for depth in range(n + 1):
            descendants.setdefault(a[:depth], []).append(j)
    node = {h: len(atoms) + j for j, h in enumerate(descendants)}
    columns = len(atoms) + len(node)
    cost = {node[()]: F(1)}
    inequalities = []  # <= 0
    for h, mass_ids in descendants.items():
        if h and h[-1] > 0:
            stop = {j: h[-1] for j in mass_ids}
            stop[node[h]] = -1
            inequalities.append(stop)
        if len(h) < n:
            cont = {node[h + (v,)]: 1 for v in marginals[len(h)]}
            cont[node[h]] = -1
            inequalities.append(cont)
    return atoms, columns, cost, equalities, eq_rhs, inequalities


def generate(lp):
    import numpy as np
    from scipy.optimize import linprog
    _, size, cost, eq, rhs, ub = lp
    obj = np.zeros(size)
    for j, c in cost.items():
        obj[j] = float(c)
    res = linprog(obj, A_ub=sparse_matrix(ub, size), b_ub=np.zeros(len(ub)),
                  A_eq=sparse_matrix(eq, size), b_eq=list(map(float, rhs)),
                  method="highs-ds")
    if not res.success:
        raise RuntimeError(res.message)

    def pack(vector):
        values = [F(float(v)).limit_denominator(10**7) for v in vector]
        return {str(i): str(v) for i, v in enumerate(values) if v}
    return {"primal": pack(res.x), "equality_dual": pack(res.eqlin.marginals),
            "inequality_dual": pack(res.ineqlin.marginals)}


def check(lp, cert):
    atoms, size, cost, eq, rhs, ub = lp

    def unpack(key, length):
        vector = [F(0)] * length
        for j, v in cert[key].items():
            assert 0 <= int(j) < length
            vector[int(j)] = F(v)
        return vector
    primal = unpack("primal", size)
    y = unpack("equality_dual", len(eq))
    z = unpack("inequality_dual", len(ub))

    def dot(row):
        return sum(c * primal[j] for j, c in row.items())
    assert min(primal) >= 0 and max(z) <= 0
    assert [dot(row) for row in eq] == rhs
    assert all(dot(row) <= 0 for row in ub)
    lhs = [F(0)] * size
    for row, multiplier in zip(eq + ub, y + z):
        for j, c in row.items():
            lhs[j] += multiplier * c
    assert all(value <= cost.get(j, 0) for j, value in enumerate(lhs))
    opt = dot(cost)
    assert opt == sum(v*b for v, b in zip(y, rhs))
    total = sum(primal[:len(atoms)])
    law = {a: t/total for a, t in zip(atoms, primal) if t}
    return opt, law


def binary(p, v):
    return {0: 1-p, v: p}


def cases():
    yield "three binary", [binary(F(3, 4), F(4, 3)), binary(F(1, 4), 2),
                           binary(F(1, 20), 20)]
    yield "three ternary", [{0: F(1, 4), 1: F(1, 2), 2: F(1, 4)},
                            {0: F(1, 3), 2: F(1, 3), 3: F(1, 3)},
                            binary(F(1, 12), 12)]
    yield "four asymmetric", [{F(7, 6): F(1)}, binary(F(1, 2), F(4, 3)),
                              binary(F(1, 6), 2), binary(F(1, 100), 100)]
    for k in range(3, 7):
        for r in range(2, min(k, 5)+1):
            z = F(k-1, k*r)
            singles = 1-F(k-1, k*(r-1))
            a = 1/(1-z)
            q = F(1, 600)
            m = [{1: F(1)}]+[binary(F(1, k), a)]*k+[binary(q, a*singles/q)]
            yield f"n={k+2} r={r} q={q}", m
    yield "seven 26/55 witness", [{1: F(1)}]+[binary(F(1, 5), F(5, 4))]*5+[
        binary(F(1, 975), F(3575, 4))]


def replay(regenerate=False):
    certificates = {} if regenerate else json.loads(CERTIFICATES.read_text())
    names = set()
    for name, marginals in cases():
        names.add(name)
        lp = program(marginals)
        if regenerate:
            certificates[name] = generate(lp)
        opt, law = check(lp, certificates[name])
        online, prophet, observed = check_law(law)
        assert observed == marginals
        assert opt == online/prophet
        print(f"Certified fixed-marginal LP | {name} | ratio {opt} | {len(law)} atoms")
    assert len(names) == 17 and names == set(certificates)
    if regenerate:
        CERTIFICATES.write_text(json.dumps(certificates, indent=1)+"\n")
    print(f"{len(names)} exact primal/dual pairs verified, each with an independent stopping DP.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so certificate assertions are enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--regenerate", action="store_true",
                        help="generate fresh certificates using SciPy/HiGHS")
    replay(parser.parse_args().regenerate)
