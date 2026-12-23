"""Exact harmonic-mean-of-element-orders laboratory.

For a finite group G, m(G) = sum_{x in G} 1/o(x) and hm(G) = |G| / m(G),
the harmonic mean of the element orders.  Everything here is computed from
an exact element-order distribution {order: count} with Fraction arithmetic.

Group families are built by explicit constructions (cycle types for
S_n/A_n, divisor counts for cyclic groups, presentations for dihedral and
dicyclic groups, enumerated semidirect products and 2x2 matrix groups over
F_p, direct products by lcm-convolution of distributions).  Solvability
flags are attached by construction, not inferred.
"""

from collections import Counter
from fractions import Fraction
from math import factorial, gcd


def lcm(a, b):
    return a // gcd(a, b) * b


def phi(n):
    result = n
    p = 2
    x = n
    while p * p <= x:
        if x % p == 0:
            while x % p == 0:
                x //= p
            result -= result // p
        p += 1 if p == 2 else 2
    if x > 1:
        result -= result // x
    return result


def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


# ---------------------------------------------------------------------------
# Distributions and statistics
# ---------------------------------------------------------------------------

def dist_from_orders(orders):
    return dict(sorted(Counter(orders).items()))


def group_order(dist):
    return sum(dist.values())


def m_value(dist):
    """m(G) = sum 1/o(x), exact."""
    return sum(Fraction(c, o) for o, c in dist.items())


def harmonic_mean(dist):
    return Fraction(group_order(dist), 1) / m_value(dist)


def arithmetic_mean(dist):
    return Fraction(sum(o * c for o, c in dist.items()), group_order(dist))


def exponent(dist):
    e = 1
    for o in dist:
        e = lcm(e, o)
    return e


def involution_share(dist):
    """Fraction of m(G) contributed by identity + involutions."""
    low = Fraction(dist.get(1, 0), 1) + Fraction(dist.get(2, 0), 2)
    return low / m_value(dist)


def direct_product(d1, d2):
    out = Counter()
    for o1, c1 in d1.items():
        for o2, c2 in d2.items():
            out[lcm(o1, o2)] += c1 * c2
    return dict(sorted(out.items()))


# ---------------------------------------------------------------------------
# Named families
# ---------------------------------------------------------------------------

def cyclic(n):
    return {d: phi(d) for d in divisors(n)}


def elementary_abelian(p, k):
    return {1: 1, p: p ** k - 1}


def abelian_type(parts):
    dist = {1: 1}
    for n in parts:
        dist = direct_product(dist, cyclic(n))
    return dist


def dihedral(m):
    """Dihedral group of order 2m (symmetries of the m-gon), m >= 1."""
    dist = Counter(cyclic(m))
    dist[2] += m  # reflections
    return dict(sorted(dist.items()))


def dicyclic(m):
    """Dicyclic group Q_{4m} of order 4m: <a, x | a^{2m}=1, x^2=a^m,
    x^-1 a x = a^-1>.  The 2m elements outside <a> all have order 4."""
    dist = Counter(cyclic(2 * m))
    dist[4] += 2 * m
    return dict(sorted(dist.items()))


def _partitions(n, max_part=None):
    if n == 0:
        yield []
        return
    if max_part is None:
        max_part = n
    for first in range(min(n, max_part), 0, -1):
        for rest in _partitions(n - first, first):
            yield [first] + rest


def _cycle_type_count(n, part):
    """Number of permutations of n with the given cycle type (list of
    cycle lengths)."""
    mult = Counter(part)
    denom = 1
    for length, k in mult.items():
        denom *= length ** k * factorial(k)
    return factorial(n) // denom


def symmetric(n):
    dist = Counter()
    for part in _partitions(n):
        order = 1
        for length in part:
            order = lcm(order, length)
        dist[order] += _cycle_type_count(n, part)
    return dict(sorted(dist.items()))


def alternating(n):
    dist = Counter()
    for part in _partitions(n):
        if (n - len(part)) % 2 == 1:
            continue  # odd permutation
        order = 1
        for length in part:
            order = lcm(order, length)
        dist[order] += _cycle_type_count(n, part)
    return dict(sorted(dist.items()))


def semidirect_cyclic(n, m, u):
    """C_n semidirect C_m where the generator of C_m acts on C_n by
    multiplication by u (need u^m = 1 mod n).  Elements (a, b),
    (a, b)(c, d) = (a + u^b c, b + d).  Orders by direct iteration."""
    if pow(u, m, n) != 1 % n:
        raise ValueError("action not well defined: u^m != 1 mod n")
    powers = [pow(u, b, n) for b in range(m)]

    def mul(x, y):
        a, b = x
        c, d = y
        return ((a + powers[b] * c) % n, (b + d) % m)

    orders = []
    for a in range(n):
        for b in range(m):
            x = (a, b)
            cur = x
            k = 1
            while cur != (0, 0):
                cur = mul(cur, x)
                k += 1
            orders.append(k)
    return dist_from_orders(orders)


def affine_line(p):
    """AGL(1, p): maps x -> a x + b on F_p, a != 0.  Orders by iteration
    on the pair (a, b)."""
    orders = []
    for a in range(1, p):
        for b in range(p):
            ca, cb = a, b
            k = 1
            while (ca, cb) != (1, 0):
                ca, cb = (a * ca) % p, (a * cb + b) % p
                k += 1
            orders.append(k)
    return dist_from_orders(orders)


def heisenberg(p):
    """Upper-triangular 3x3 matrices over F_p with ones on the diagonal."""
    orders = []
    for a in range(p):
        for b in range(p):
            for c in range(p):
                # element (a, b, c); power k: (ka, kb + C(k,2) a c, kc)
                k = 1
                while True:
                    if (k * a) % p == 0 and (k * c) % p == 0 and \
                            (k * b + k * (k - 1) // 2 * a * c) % p == 0:
                        break
                    k += 1
                orders.append(k)
    return dist_from_orders(orders)


# ---------------------------------------------------------------------------
# 2x2 matrix groups over F_p (p prime)
# ---------------------------------------------------------------------------

def _mat_mul(x, y, p):
    a, b, c, d = x
    e, f, g, h = y
    return ((a * e + b * g) % p, (a * f + b * h) % p,
            (c * e + d * g) % p, (c * f + d * h) % p)


def _matrices(p, det_condition):
    out = []
    for a in range(p):
        for b in range(p):
            for c in range(p):
                for d in range(p):
                    det = (a * d - b * c) % p
                    if det_condition(det):
                        out.append((a, b, c, d))
    return out


def _element_order(mat, p, identity_set):
    cur = mat
    k = 1
    while cur not in identity_set:
        cur = _mat_mul(cur, mat, p)
        k += 1
    return k


def gl2(p):
    mats = _matrices(p, lambda det: det != 0)
    return dist_from_orders(
        _element_order(m, p, {(1, 0, 0, 1)}) for m in mats)


def sl2(p):
    mats = _matrices(p, lambda det: det == 1)
    return dist_from_orders(
        _element_order(m, p, {(1, 0, 0, 1)}) for m in mats)


def psl2(p):
    """PSL(2, p) = SL(2, p) / {+-I}: order of a coset is the smallest k
    with M^k = +-I; each coset counted once via a canonical representative
    (first nonzero entry in the top half of F_p representatives)."""
    mats = _matrices(p, lambda det: det == 1)
    ident = {(1, 0, 0, 1), (p - 1, 0, 0, p - 1)}
    seen = set()
    orders = []
    for m in mats:
        neg = tuple((-x) % p for x in m)
        rep = min(m, neg)
        if rep in seen:
            continue
        seen.add(rep)
        orders.append(_element_order(m, p, ident))
    return dist_from_orders(orders)


def pgl2(p):
    """PGL(2, p) = GL(2, p) / scalars."""
    mats = _matrices(p, lambda det: det != 0)
    scalars = {(s, 0, 0, s) for s in range(1, p)}
    seen = set()
    orders = []
    for m in mats:
        orbit = [tuple((s * x) % p for x in m) for s in range(1, p)]
        rep = min(orbit)
        if rep in seen:
            continue
        seen.add(rep)
        orders.append(_element_order(m, p, scalars))
    return dist_from_orders(orders)


def conjugacy_class_count_semidirect(n, m, u):
    """Number of conjugacy classes of C_n semidirect C_m (action by u),
    by brute-force conjugation."""
    powers = [pow(u, b, n) for b in range(m)]

    def mul(x, y):
        a, b = x
        c, d = y
        return ((a + powers[b] * c) % n, (b + d) % m)

    def inv(x):
        a, b = x
        # solve (a, b)(c, -b) = (0, 0): a + u^b c = 0
        c = (-a * pow(powers[b], -1, n)) % n if n > 1 else 0
        return (c, (-b) % m)

    elements = [(a, b) for a in range(n) for b in range(m)]
    unseen = set(elements)
    classes = 0
    while unseen:
        x = next(iter(unseen))
        orbit = {mul(mul(g, x), inv(g)) for g in elements}
        unseen -= orbit
        classes += 1
    return classes


# ---------------------------------------------------------------------------
# Census
# ---------------------------------------------------------------------------

class Entry:
    def __init__(self, name, dist, solvable):
        self.name = name
        self.dist = dist
        self.solvable = solvable
        self.order = group_order(dist)
        self.hm = harmonic_mean(dist)

    def __repr__(self):
        return f"Entry({self.name}, |G|={self.order}, hm={self.hm})"


def census():
    """A census of explicitly constructed groups with known solvability."""
    entries = []

    def add(name, dist, solvable):
        entries.append(Entry(name, dist, solvable))

    for n in range(1, 61):
        add(f"C{n}", cyclic(n), True)
    for m in range(3, 61):
        add(f"D{2 * m}", dihedral(m), True)
    for m in range(2, 31):
        add(f"Q{4 * m}", dicyclic(m), True)
    for p in (2, 3, 5, 7):
        for k in range(2, 9):
            add(f"(C{p})^{k}", elementary_abelian(p, k), True)
    for parts in [(2, 4), (2, 6), (3, 3), (3, 6), (4, 4), (2, 2, 4),
                  (3, 3, 3), (5, 5), (2, 10), (3, 5), (5, 6), (3, 10),
                  (2, 3, 5), (4, 6), (6, 6), (2, 2, 3, 3)]:
        add("x".join(f"C{n}" for n in parts), abelian_type(parts), True)
    for n in range(3, 9):
        add(f"S{n}", symmetric(n), n < 5)
        add(f"A{n}", alternating(n), n < 5)
    # semidirect products C_n ⋊ C_m, every action, small sizes
    for n in range(3, 31):
        for m in range(2, 13):
            for u in range(1, n):
                if gcd(u, n) == 1 and pow(u, m, n) == 1 and u != 1:
                    add(f"C{n}⋊C{m}(u={u})", semidirect_cyclic(n, m, u), True)
    for p in (3, 5, 7, 11, 13):
        add(f"AGL(1,{p})", affine_line(p), True)
        add(f"Heis({p})", heisenberg(p), True)
    for p in (2, 3, 5, 7, 11):
        add(f"GL(2,{p})", gl2(p), p < 5)
        add(f"SL(2,{p})", sl2(p), p < 5)
        add(f"PSL(2,{p})", psl2(p), p < 5)
        add(f"PGL(2,{p})", pgl2(p), p < 5)
    # direct products mixing the threshold groups with small factors
    base = [("A5", alternating(5), False), ("S5", symmetric(5), False),
            ("A6", alternating(6), False), ("SL(2,5)", sl2(5), False),
            ("S4", symmetric(4), True), ("A4", alternating(4), True),
            ("Q8", dicyclic(2), True), ("D30", dihedral(15), True),
            ("D60", dihedral(30), True)]
    for name, dist, solvable in base:
        for k in (2, 3, 4, 5, 6):
            add(f"{name}xC{k}", direct_product(dist, cyclic(k)), solvable)
    add("A5xA5", direct_product(alternating(5), alternating(5)), False)
    add("A5xS5", direct_product(alternating(5), symmetric(5)), False)
    add("S5xS5", direct_product(symmetric(5), symmetric(5)), False)
    return entries
