"""Verify the paper with the Python standard library. Run without -O."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, isqrt

from certificates import replay
from stopping import check_law


def count_masses(k, sizes):
    """Mix cardinality laws with hits of size 0, 1, or r."""
    assert sum(sizes.values()) == 1 and min(sizes.values()) >= 0
    masses = defaultdict(F)
    d = F(k-1, k)
    for r, w in sizes.items():
        assert 2 <= r <= k
        masses[0] += w*d/r
        masses[1] += w*(1-d/(r-1))
        masses[r] += w*d/(r*(r-1))
    assert sum(masses.values()) == 1
    assert sum(t*m for t, m in masses.items()) == 1
    assert sum(t*(t-1)*m for t, m in masses.items()) == d
    return masses


def count_law(k, sizes, q):
    masses = count_masses(k, sizes)
    a = 1/(1-masses[0])
    c = a*masses[1]
    assert 0 < q <= masses[1]
    law = {}
    for r, mass in masses.items():
        for subset in combinations(range(k), r):
            first = (F(1),) + tuple(a if i in subset else F(0) for i in range(k))
            atom = mass / comb(k, r)
            prize = q/k if r == 1 else F(0)
            if prize:
                law[first + (c/q,)] = prize
            if atom > prize:
                law[first + (F(0),)] = atom-prize
    return law


def four_law(q):
    # The indicators I,J are independent. Given the jackpot, they have
    # respective means 1/2 and 1/6 and are never both active.
    t, p = F(1, 2), F(1, 6)
    conditional = {(0, 0): 1-t-p, (1, 0): t, (0, 1): p, (1, 1): 0}
    law = {}
    for (i, j), weight in conditional.items():
        prefix = (F(7, 6), F(4, 3)*i, 2*j)
        total = (t if i else 1-t)*(p if j else 1-p)
        assert q*weight <= total
        if weight:
            law[prefix + (1/q,)] = q*weight
        if total > q*weight:
            law[prefix + (0,)] = total-q*weight
    return law


def log_interval(x, terms=24):
    """2 atanh((x-1)/(x+1)), with a geometric majorant for the remainder."""
    assert x >= 1
    t = (x-1)/(x+1)
    low = 2*sum(t**j/j for j in range(1, 2*terms, 2))
    error = 2*t**(2*terms+1)/((2*terms+1)*(1-t*t))
    return low, low+error


def sqrt_interval(x):
    unit = 10**14
    a = isqrt(x*unit*unit)
    return F(a, unit), F(a+1, unit)


def old_constants():
    left, right = F(2, 5), F(1, 2)
    for _ in range(48):
        s = (left+right)/2
        if s**3-4*s*s+6*s-2 > 0:
            right = s
        else:
            left = s
    def log_arg(s):
        return (1-s)/(s-s*s/2)
    # First denominator term increases, the log argument decreases.
    d_lo = 1/(1-left) + log_interval(log_arg(right))[0]
    d_hi = 1/(1-right) + log_interval(log_arg(left))[1]
    assert F(439857, 10**6) < 1/d_hi <= 1/d_lo < F(439859, 10**6)
    lo, hi = sqrt_interval(5)
    d_lo = (1+lo)/2 + log_interval((3+lo)/4)[0]
    d_hi = (1+hi)/2 + log_interval((3+hi)/4)[1]
    assert F(529854, 10**6) < 1/d_hi <= 1/d_lo < F(529855, 10**6)
    print("v1 formula enclosures: (0.439857,0.439859), (0.529854,0.529855)")
    assert F(525, 1109) > F(473, 1000)


def general_bounds():
    # In the k -> infinity, q -> 0 limit, x=1-z for sizes 4 and 5.
    # 11/3 - x - 7/(12x) is maximized at x=sqrt(7/12).
    assert F(3, 4)**2 < F(7, 12) < F(4, 5)**2
    lo, hi = sqrt_interval(21)
    assert F(467477, 10**6) < 3/(11-lo) < 3/(11-hi) < F(467478, 10**6)
    z, singles = F(19, 80), F(11, 16)
    simple = 1/(1+z+singles/(1-z))
    assert simple == F(4880, 10439) < F(36, 77) < F(473, 1000) < F(525, 1109)
    print("General upper: 3/(11-sqrt(21)) in (0.467477,0.467478)")
    print(f"Rational limits: mixture 3/4 gives {simple}, size 4 alone gives 36/77")

    s, pivot, h, discount = F(3, 4), F(7, 8), 20, F(1, 160)
    beta = 1-s/2
    b = s*(1-discount)
    assert (1/b - 1)/(1/b + 1) == F(163, 1117)
    assert log_interval(1/pivot, 3)[1] < F(13353140, 10**8)
    assert log_interval(1/b, 5)[1] < F(29395169, 10**8)
    log_pivot = log_interval(1/pivot)
    assert log_pivot[0]/(1+h) > discount
    dense = 1/beta + (pivot-s)/(pivot*F(h, 1+h)) + log_pivot[1]
    sparse = (1-discount)/beta + log_interval(1/b)[1]
    assert 1/dense > F(530917, 10**6)
    assert 1/sparse > F(530799, 10**6)
    assert F(530799, 10**6) > F(529855, 10**6)
    print("Random-order guarantees: dense > 0.530917, sparse > 0.530799")
    print("All n, uniform independent order: CR >= 530799/1000000")


def random_order_gain(law, price, tie):
    """Average over orders and independent tie coins, conditional on each path."""
    gain = F(0)
    for path, mass in law.items():
        higher = [v for v in path if v > price]
        tied = path.count(price)
        for admitted in range(tied+1):
            count = len(higher)+admitted
            if count:
                prob = comb(tied, admitted)*tie**admitted*(1-tie)**(tied-admitted)
                gain += mass*prob*(sum(higher)+admitted*price)/count
    return gain


def threshold_examples():
    # Pairwise-independent parity bits, a genuine high-price tie, and a value
    # inside the integration interval. The dense example adds 21 pivot ties.
    for dense in (False, True):
        law = {}
        for i, j in product(range(2), repeat=2):
            path = (i, 2*j, 5*(i ^ j), F(8, 5)) + (F(7, 4),)*(21 if dense else 0)
            law[path] = F(1, 4)
        _, prophet, margins = check_law(law)
        tau, pivot = F(2), F(7, 8)
        above = sum(p for m in margins for v, p in m.items() if v > tau)
        tied = sum(m.get(tau, 0) for m in margins)
        coin = (F(3, 4)-above)/tied
        assert coin == F(1, 2)
        at_pivot = sum(p for m in margins for v, p in m.items() if v >= tau*pivot)
        assert (at_pivot >= 20) == dense
        atom = F(8, 5) if dense else F(159, 100)
        gain = atom*random_order_gain(law, tau, coin)
        cost = atom
        if dense:
            gain += F(3, 20)*random_order_gain(law, tau*pivot, F(1))
            cost += F(3, 20)
        start = pivot if dense else F(477, 640)
        cuts = {v/tau for m in margins for v in m if start < v/tau < 1}
        breaks = sorted(cuts | {start, F(1)})
        for left, right in zip(breaks, breaks[1:]):
            low, high = log_interval(right/left)
            gain += low*random_order_gain(law, tau*(left+right)/2, F(1))
            cost += high
        assert gain/(cost*prophet) > F(530799, 10**6)
        branch = "dense" if dense else "sparse"
        print(f"Random-order {branch} branch: exact order/tie averaging on {len(margins)} arrivals passed.")


def finite_bounds():
    q = F(1, 975)
    law = count_law(5, {4: F(1)}, q)
    online, prophet, _ = check_law(law)
    assert (online, prophet) == (1, F(55, 26))
    print(f"Seven arrivals, {len(law)} atoms, q={q}: aware={online}, prophet={prophet}, ratio={online/prophet}")
    for k in range(2, 11):
        candidates = []
        for r in range(2, k+1):
            online, prophet, _ = check_law(count_law(k, {r: F(1)}, q))
            m = count_masses(k, {r: F(1)})
            assert online == 1 and prophet == 1+m[0]+(m[1]-q)/(1-m[0])
            candidates.append((online/prophet, r))
        ratio, r = min(candidates)
        print(f"Exact count-family scan n={k+2}, r=2..{k}: smallest {ratio} at r={r}")
    mix = {4: F(3, 4), 5: F(1, 4)}
    for k in (5, 7, 10):
        m = count_masses(k, mix)
        online, prophet, _ = check_law(count_law(k, mix, q))
        assert online == 1 and prophet == 1+m[0]+(m[1]-q)/(1-m[0])
    for denom in (100, 1000):
        online, prophet, _ = check_law(four_law(F(1, denom)))
        assert online == F(7, 6) and prophet == F(19, 8)-F(25, 18*denom)
        print(f"Four arrivals, q=1/{denom}: aware={online}, prophet={prophet}, ratio={online/prophet}")
    for epsilon in (F(1, 2), F(1, 1000)):
        law = {(0, 1, 0): 1-epsilon, (0, 1, 1/epsilon): epsilon}
        online, prophet, _ = check_law(law)
        assert online == 1 and prophet == 2-epsilon
    print("Four-arrival limit: 28/57. Three-arrival fixed-order minimax: 1/2 (analytic).")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so certificate assertions are enabled.")
    old_constants()
    finite_bounds()
    general_bounds()
    threshold_examples()
    replay()
