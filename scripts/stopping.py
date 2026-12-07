"""Independent, exact evaluation of a finite reward law, given just its atoms."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product


def check_law(law):
    """Check all pair events, then evaluate the aware policy by prefix DP."""
    assert law and min(law.values()) > 0 and sum(law.values()) == 1
    n = len(next(iter(law)))
    marginals = [defaultdict(F) for _ in range(n)]
    prefix_mass = defaultdict(F)
    prophet = F(0)
    for path, mass in law.items():
        assert len(path) == n and min(path) >= 0
        prophet += max(path) * mass
        for i, value in enumerate(path):
            marginals[i][value] += mass
            prefix_mass[path[:i+1]] += mass
    for i, j in combinations(range(n), 2):
        pairs = defaultdict(F)
        for path, mass in law.items():
            pairs[path[i], path[j]] += mass
        for v, w in product(marginals[i], marginals[j]):
            assert pairs[v, w] == marginals[i][v] * marginals[j][w]
    continuation = defaultdict(F)
    for history in sorted(prefix_mass, key=len, reverse=True):
        stop = history[-1] * prefix_mass[history]
        continuation[history[:-1]] += max(stop, continuation[history])
    return continuation[()], prophet, marginals
