#!/usr/bin/env python3
"""Finite checks for the square-lattice FK Kertesz line. Python 3.8+, standard library, one process.

Use python3 -I -B verify.py for the deterministic checks, or append --cegar
for the time-limited search. The latter's number of trials is machine-dependent.
All probability comparisons use integers or Fraction. No infinite-volume
estimate or unspecified constant is inferred from the checks.
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"

import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import comb, prod
from random import Random

if not __debug__:
    raise SystemExit("Use Python without -O, so that the checks are active.")


def submasks(bits):
    x = bits
    while True:
        yield x
        if x == 0:
            return
        x = (x - 1) & bits


def labels(n, edges, mask, boundary=()):
    lab = list(range(n))

    def join(i, j):
        x, y = lab[i], lab[j]
        if x != y:
            for k in range(n):
                if lab[k] == y:
                    lab[k] = x

    for group in boundary:
        for v in group[1:]:
            join(group[0], v)
    for j, (v, w) in enumerate(edges):
        if mask & (1 << j):
            join(v, w)
    return lab


def grid(w, h, ring=False):
    pts = [(x, y) for x in range(w) for y in range(h)
           if not ring or (x, y) != (1, 1)]
    edges = [(i, j) for i, (x, y) in enumerate(pts)
             for j, (r, t) in enumerate(pts) if (r - x, t - y) in ((1, 0), (0, 1))]
    left = {i for i, (x, y) in enumerate(pts) if x == 0}
    right = {i for i, (x, y) in enumerate(pts) if x == w - 1}
    bd = {i for i, (x, y) in enumerate(pts) if x in (0, w-1) or y in (0, h-1)}
    return len(pts), edges, left, right, bd


def crossing(lab, left, right):
    return bool({lab[i] for i in left} & {lab[i] for i in right})


def classify(w, h, ring=False):
    n, edges, left, right, bd = grid(w, h, ring)
    out = Counter()
    for mask in range(1 << len(edges)):
        lab = labels(n, edges, mask)
        ne = bin(mask).count("1")
        yes = ne == len(edges) if ring else crossing(lab, left, right)
        bdids = {lab[i] for i in bd}
        parts = Counter(lab)
        free = tuple(sorted(parts.values()))
        bulk = tuple(sorted(v for k, v in parts.items() if k not in bdids))
        out[ne, yes, free, bulk] += 1
    assert sum(out.values()) == 1 << len(edges)
    return n, len(edges), out


def prob(table, a, b, c, d, wired):
    # Ordinary odds a/b, exp(H) = c/d. d=0 denotes the infinite-field limit.
    n, ne, out = table
    den = num = 0
    cl = [c**i + 3*d**i for i in range(n+1)]
    for (m, yes, free, bulk), mult in out.items():
        sz = bulk if wired else free
        t = mult*a**m*b**(ne-m)*c**(n-sum(sz))*prod(cl[i] for i in sz)
        den += t
        if yes:
            num += t
    return F(num, den)


def u(y, q=4):
    # y = exp(t * size), including y=1.
    return F(y-1, y+q-1)


def block_tests(timed=False):
    start = time.monotonic()
    tables = [classify(w, h, r) for w, h, r in
              [(2, 2, False), (3, 2, False), (3, 3, False), (3, 3, True)]]
    for name, table in zip(("box 3x3", "cycle C8", "box 4x3"),
                           (tables[2], tables[3], classify(4, 3))):
        rows = []
        for c, d in [(1, 1), (65, 64), (3, 2), (100, 1), (1, 0)]:
            f = prob(table, 15, 8, c, d, False)
            g = prob(table, 15, 8, c, d, True)
            assert 0 < f <= g < 1
            if rows:
                assert rows[-1][0] <= f and rows[-1][1] <= g
            rows.append((f, g))
        assert rows[-1][0] == rows[-1][1]
        print(name, 1 << table[1], "masks (free,wired)",
              [(round(float(x), 8), round(float(y), 8)) for x, y in rows])
        if name == "cycle C8":
            assert rows[-1][0] == F(15, 23)**8 < F(1, 25)
    # A bounded annulus cannot give a high-probability circuit just by sending
    # the field to infinity. A fixed size increase can be lost to saturation.
    assert u(2**31) - u(2**30) < F(1, 10**8)
    rng = Random(417)
    j = 0
    while (time.monotonic() - start < 59.995 if timed else j < 512):
        a = rng.randrange(1, 26)
        b = rng.randrange(1, 2*a+1)
        c = rng.randrange(1, 16)
        d = rng.randrange(1, 2*c+1)
        table = tables[j % len(tables)]
        f = prob(table, b, a, d+c, c, False)
        g = prob(table, b, a, d+c, c, True)
        assert f <= g and f >= prob(table, b, a, 1, 1, False)
        assert g <= prob(table, b, a, d+c+1, c, True)
        n, k = rng.randrange(1, 60), rng.randrange(1, 32)
        y, z = F(c+d, c)**n, F(c+d, c)**k
        assert u(y*z)-u(y) == 4*y*(z-1)/((y*z+3)*(y+3)) > 0
        j += 1
    print("Refined tests", j, "timed" if timed else "fixed seed")
    assert j > 0


def upper_sets(r):
    # All upper sets of the Boolean lattice on r bits.
    n = 1 << r
    for flags in range(1 << n):
        s = {i for i in range(n) if flags >> i & 1}
        if all(i | (1 << j) in s for i in s for j in range(r)):
            yield s


UP3 = list(upper_sets(3))
assert len(UP3) == 20


@lru_cache(None)
def moment_test(pinned, sizes, A, B):
    """Count eligible labelled tuples independently of the exact law of A*S at q=A/B."""
    order = 8
    # Free label values after centering and scaling are A-B and -B.
    law = Counter({(A-B)*pinned: 1})
    eligible = [pinned**r for r in range(order+1)]
    for a in sizes:
        new = Counter()
        for value, mult in law.items():
            new[value+(A-B)*a] += B*mult
            new[value-B*a] += (A-B)*mult
        law = new
        # Exactly one index on this free component has zero expectation.
        eligible = [sum(comb(r, j)*a**j*eligible[r-j]
                        for j in range(r+1) if j != 1) for r in range(order+1)]
    assert sum(law.values()) == A**len(sizes)
    for r in range(1, order+1):
        moment = sum(value**r*mult for value, mult in law.items())
        assert abs(moment) <= A**len(sizes)*max(B, A-B)**r*eligible[r]
        if r == 1:
            assert moment == A**len(sizes)*(A-B)*pinned


def residual_and_queries(m, weights, observed, marks):
    # Under each three-edge observation Y, check the signed marginals on
    # every up-set, and the conditional-covariance inequality in (16).
    states = range(1 << m)
    total, yes = sum(weights), sum(a*b for a, b in zip(weights, observed))
    mass, joint = sum(marks), sum(a*b for a, b in zip(marks, observed))
    assert joint*total >= yes*mass
    for cols in combinations(range(m), 3):
        rows = [[0, 0, 0, 0] for _ in range(8)]
        for x in states:
            y = sum(((x >> j) & 1) << i for i, j in enumerate(cols))
            row = rows[y]
            row[0] += weights[x]
            row[1] += weights[x]*observed[x]
            row[2] += marks[x]
            row[3] += marks[x]*observed[x]
        diff = [total*r[1]-yes*r[0] for r in rows]
        assert sum(diff) == 0
        assert all(sum(diff[y] for y in upper) >= 0 for upper in UP3)
        assert all(r[0]*r[3] >= r[1]*r[2] for r in rows)
        cov = sum(diff[y]*F(r[2], r[0]) for y, r in enumerate(rows))
        assert 0 <= cov <= total*joint-yes*mass

    # Minimize the RHS of (17) over all adaptive choices of next block.
    for partition in ((3, 12, 112), (21, 42, 64), (1, 2, 4, 8, 16, 32, 64)):
        assert m == 7 and sum(partition) == 127
        assert not any(a & b for a, b in combinations(partition, 2))
        loss = {}
        for block in partition:
            ids = [x for x in states if not (x & block)]
            loss[block] = F(yes, total) - F(sum(weights[x]*observed[x] for x in ids),
                                             sum(weights[x] for x in ids))
            assert loss[block] >= 0

        @lru_cache(None)
        def cost(fixed, values):
            ids = [x for x in states if x & fixed == values]
            if len({observed[x] for x in ids}) == 1:
                return F(0)
            pr = F(sum(weights[x] for x in ids), total)
            return min(pr*loss[block] +
                       sum(cost(fixed | block, values | z) for z in submasks(block))
                       for block in partition if not (block & fixed))

        assert cost(0, 0) >= F(yes*(total-yes), total*total)
        cost.cache_clear()


def partition_tests(q):
    """All five partitions of x,y,g, with e=xy and the two ghost bonds free."""
    edges = [(0, 1), (0, 2), (1, 2)]
    partitions = [(), ((0, 1),), ((0, 2),), ((1, 2),), ((0, 1, 2),)]
    comparisons = 0
    for p_odds in (F(1, 3), F(15, 8)):
        for ghost_odds in (F(1, 31), F(1, 3), F(1), F(37)):
            means = {}
            for boundary in partitions:
                den = ordinary = ghosts = F(0)
                for mask in range(8):
                    k = len(set(labels(3, edges, mask, boundary)))-1
                    e, g = mask & 1, bin(mask >> 1).count("1")
                    mass = q**k * p_odds**e * ghost_odds**g
                    den += mass
                    ordinary += mass*e
                    ghosts += mass*g
                lab = labels(3, edges, 0, boundary)
                pairs = frozenset((a, b) for a, b in edges if lab[a] == lab[b])
                means[pairs] = (ordinary/den, ghosts/den)
            assert len(means) == 5
            for x, (e, g) in means.items():
                for y, (ee, gg) in means.items():
                    if x < y:
                        assert e <= ee and g < gg
                        comparisons += 1
    assert comparisons == 56
    return comparisons


def joint_tests(q):
    A, B = q.numerator, q.denominator
    start_count = moment_test.cache_info().currsize
    n, edges, left, right, bd = grid(3, 2)
    m = len(edges)
    assert n == 6 and m == 7
    ghost = [(i, n) for i in range(n)]
    states = range(1 << m)
    labs = [labels(n, edges, x) for x in states]
    obs = [int(crossing(l, left, right)) for l in labs]
    assert obs[0] == 0  # Even with all six ghost edges open.
    checks = gains = 0
    for boundary in ((), ((0, 5), (1, n)), ((0, 2, 4, n),), (tuple(range(n+1)),)):
        for c, d in ((1, 1), (4, 3), (2, 1)):
            weights, marks = [], []
            for x in states:
                l = labels(n+1, edges, x, boundary)
                k = Counter(l[:n])
                pinned = k.pop(l[n], 0)
                sizes = list(k.values())
                moment_test(pinned, tuple(sorted(sizes)), A, B)
                # Multiply each ghost weight by B**n so all sums are integral.
                scale = B**(n-len(sizes))
                base = scale*A**len(sizes)
                val = scale*c**pinned*prod(B*c**i+(A-B)*d**i for i in sizes)
                double = scale*c**(2*pinned)*prod(
                    B*c**(2*i)+(A-B)*d**(2*i) for i in sizes)
                assert val**2 <= base*double
                assert val**A >= base**A*c**(B*n)*d**((A-B)*n)
                dz = pinned*val + sum(i*B*c**i*(val//(B*c**i+(A-B)*d**i))
                                      for i in sizes)
                z = mark = mark_u = 0
                for flags in range(1 << n):
                    lab = labels(n+1, edges+ghost, x | (flags << m), boundary)
                    opened = bin(flags).count("1")
                    free = len(set(lab))-1
                    raw = A**free*B**(n-free)*(c-d)**opened*d**(n-opened)
                    z += raw
                    mark += raw*sum(v == lab[n] for v in lab[:n])
                    mark_u += raw*sum(lab[i] == lab[n] for i in (0, 1, 3))
                    checks += 1
                assert z == val and A*dz == B*n*z+(A-B)*mark
                a = bin(x).count("1")
                edgewt = 15**a*8**(m-a)
                weights.append(edgewt*z)
                marks.append(edgewt*mark_u)
            residual_and_queries(m, weights, obs, marks)
            if not boundary and c > d:
                for high in states:
                    if not obs[high]:
                        continue
                    for low in submasks(high):
                        if obs[low]:
                            continue
                        old, new = labs[low], labs[high]
                        for i in left:
                            out = sum(new[j] == new[i] for j in right)
                            if not out:
                                continue
                            a, b = old.count(old[i]), new.count(new[i])
                            assert b >= a+out
                            r = F(c, d)
                            assert (u(r**b, q)-u(r**a, q) >=
                                    u(r**(a+out), q)-u(r**a, q) > 0)
                            gains += 1
    assert checks == 98304 and gains == 4032
    count = moment_test.cache_info().currsize-start_count
    assert count == 28
    print("q =", q, "| three-bond comparisons", partition_tests(q),
          "| moment support to order 8, size profiles", count)
    print("Joint configurations counted with parameters", checks,
          "| gain witnesses", gains, "| residual order and adaptive tests OK")


def path_tests(w=3, h=2):
    """All masks in [0,w] x [0,h], omitting vertical edges on the ends.

    Doubled coordinates allow both lattices. Search over simple crossings,
    ordered by area below them. Check the alternating procedure and invariance
    of each primal prefix when any single still-upper bit is flipped.
    """
    pts = [(x, y) for x in range(0, 2*w+1, 2) for y in range(0, 2*h+1, 2)]
    edges = [(i, j) for i, (x, y) in enumerate(pts) for j, (r, t) in enumerate(pts)
             if (r-x, t-y) == (2, 0) or ((r-x, t-y) == (0, 2) and 0 < x < 2*w)]
    left = {i for i, (x, _) in enumerate(pts) if x == 0}
    right = {i for i, (x, _) in enumerate(pts) if x == 2*w}
    primal, dual = defaultdict(list), defaultdict(list)
    mids = []

    def add(adj, a, b, bit):
        adj[a].append((b, bit))
        adj[b].append((a, bit))

    for i, (v, u0) in enumerate(edges):
        (x, y), (r, t) = pts[v], pts[u0]
        add(primal, (x, y), (r, t), 1 << i)
        a, b = (x+r)//2, (y+t)//2
        mids.append((a, b))
        if x == r:
            add(dual, (a-1, b), (a+1, b), 1 << i)
        elif 0 < b < 2*h:
            add(dual, (a, b-1), (a, b+1), 1 << i)
    for y in range(1, 2*h, 2):
        add(dual, (0, y), (1, y), 0)
        add(dual, (2*w-1, y), (2*w, y), 0)

    def paths(graph):
        def walk(p, mask, area):
            x, y = p[-1]
            if x == 2*w:
                # A ray upwards, displaced slightly to the right if necessary.
                above = 0
                for i, (a, b) in enumerate(mids):
                    if mask >> i & 1:
                        continue
                    hits = sum(min(x0, x1) <= a < max(x0, x1) and y0 > b
                               for (x0, y0), (x1, _) in zip(p, p[1:]))
                    if hits % 2 == 0:
                        above |= 1 << i
                yield area, mask, above, p[0]
                return
            for nxt, bit in graph[p[-1]]:
                if nxt[0] and nxt not in p:
                    yield from walk(p+[nxt], mask | bit, area+(nxt[0]-x)*y)
        return sorted(a for v in graph if v[0] == 0 for a in walk([v], 0, 0))

    pp, dd = paths(primal), paths(dual)
    count = 1 << len(edges)
    selections = []
    for mask in range(count):
        lab = labels(len(pts), edges, mask)
        target = {lab[i] for i in left} & {lab[i] for i in right}
        selectors, clusters = [], set()
        floor = -1
        while True:
            primal_path = next((p for p in pp if p[0] > floor and p[1] & mask == p[1]), None)
            if primal_path is None:
                break
            a, bits, upper, source = primal_path
            rep = lab[pts.index(source)]
            assert rep not in clusters
            clusters.add(rep)
            selectors.append((bits, upper))
            separator = next((d for d in dd if d[0] > a and not d[1] & mask), None)
            if separator is None:
                break
            floor = separator[0]
        assert clusters == target
        selections.append(selectors)
    flips = 0
    for mask, reps in enumerate(selections):
        for j, (_, above) in enumerate(reps):
            for i in range(len(edges)):
                if above >> i & 1:
                    assert selections[mask ^ (1 << i)][:j+1] == reps[:j+1]
                    flips += 1
    assert flips > 0
    print("Alternating paths", w, h, "| masks", count, "| upper flips", flips)


def pinned_tests():
    """Independent spin and bond sums for the boundary comparison in (25)."""
    n, edges, left, right, _ = grid(3, 2)
    m = len(edges)
    ghost = [(i, n) for i in range(n)]
    columns = [j for j, (v, w) in enumerate(edges+ghost)
               if v in left and (w in left or w == n)]
    assert len(columns) == 3
    partitions = [(), (tuple(sorted(right))+(n,),)]
    totals = 0
    for a, b in ((1, 1), (4, 3), (15, 8)):
        # Zero-field A-to-B connection with the two sets identified for weights.
        num = den = 0
        for mask in range(1 << m):
            k = len(set(labels(n, edges, mask, (tuple(left | right),))))
            s = bin(mask).count("1")
            wt = 2**k*a**s*b**(m-s)
            den += wt
            num += wt*crossing(labels(n, edges, mask), left, right)
        eta = F(num, den)
        previous = None
        for c, d in ((1, 1), (65, 64), (4, 3), (2, 1), (5, 1)):
            # Free spin weights in fields with exp(t)=c/d.
            z = za = zb = zab = 0
            for spin in range(1 << n):
                plus = {v for v in range(n) if spin >> v & 1}
                same = sum((v in plus) == (w in plus) for v, w in edges)
                wt = (a+b)**same*b**(m-same)*c**len(plus)*d**(n-len(plus))
                z += wt
                za += wt*(left <= plus)
                zb += wt*(right <= plus)
                zab += wt*(left | right <= plus)
            ratio = F(z*zab, za*zb)
            assert 1 <= ratio <= 1/(1-eta)
            if previous is not None:
                assert ratio <= previous
            previous = ratio
            laws = []
            for boundary in partitions:
                row = [0]*8
                for x in range(1 << (n+m)):
                    k = len(set(labels(n+1, edges+ghost, x, boundary)))-1
                    s, g = bin(x & ((1 << m)-1)).count("1"), bin(x >> m).count("1")
                    y = sum(((x >> j) & 1) << i for i, j in enumerate(columns))
                    row[y] += 2**k*a**s*b**(m-s)*(c-d)**g*d**(n-g)
                    totals += 1
                laws.append([F(v, sum(row)) for v in row])
            free, wired = laws
            assert all(w <= ratio*f for w, f in zip(wired, free))
            assert sum(abs(w-f) for w, f in zip(wired, free)) <= 2*eta
            if c > d:
                assert wired[-1] == ratio*free[-1]
                for x in range(8):
                    for y in submasks(x):
                        assert wired[x]*free[y] >= wired[y]*free[x]
    assert totals == 245760
    print("Ising pinning: 15 spin laws and", totals, "joint assignments OK")


def field_change_tests():
    """Variance and density identities in Corollary 2 on a six-site ladder."""
    n, edges, _, right, _ = grid(3, 2)
    counts = 0
    for a, b in ((1, 1), (4, 3), (15, 8)):
        for fixed in (set(), right):
            coeff = [0]*(n+1)
            for spin in range(1 << n):
                plus = {v for v in range(n) if spin >> v & 1}
                if fixed <= plus:
                    same = sum((v in plus) == (w in plus) for v, w in edges)
                    coeff[len(plus)] += (a+b)**same*b**(len(edges)-same)

            def law(r):
                return [c*r**k for k, c in enumerate(coeff)]

            previous = None
            for r in (F(1), F(65, 64), F(4, 3), F(2), F(5)):
                wt = law(r)
                z = sum(wt)
                mean = sum((2*k-n)*w for k, w in enumerate(wt))/z
                var = sum((2*k-n-mean)**2*w for k, w in enumerate(wt))/z
                if r == 1 and not fixed:
                    reference = var
                assert 0 <= var <= reference
                if previous is not None:
                    assert var <= previous
                previous = var
                # Compare the two directions t=t_* +/- epsilon*t_*,
                # with exp(t_*)=r^2 and epsilon=1/2.
                target = law(r**2)
                total = sum(target)
                for source, reflected in ((wt, law(r**3)), (law(r**3), wt)):
                    base = sum(source)
                    second = sum(y*y/x for x, y in zip(source, target) if x)*base/total**2
                    assert second == base*sum(reflected)/total**2 >= 1
                    counts += 1
    assert counts == 60
    print("Ising field change: 30 variance checks and", counts, "density comparisons OK")


def path_obstruction():
    """Seven-edge path at q=4 and p=1/2. Sum ghosts analytically, then all masks."""
    n = 8
    edges = [(i, i+1) for i in range(n-1)]
    ratios = []
    for pinned in (False, True):
        den = num = 0
        for mask in range(1 << len(edges)):
            lab = labels(n, edges, mask)
            wt = 1
            for r, size in Counter(lab).items():
                if pinned and r == lab[-1]:
                    factor = 2**size
                else:
                    factor = 2**size+3
                # In the numerator require the ghost bond at the first site.
                wt *= factor
            size = lab.count(lab[0])
            factor = 2**size if pinned and lab[0] == lab[-1] else 2**size+3
            den += wt
            num += (wt//factor)*2**(size-1)
        ratios.append(F(num, den))
    ratio = ratios[1]/ratios[0]
    z = sum(4**len(set(labels(n, edges, x, ((0, n-1),))))
            for x in range(1 << len(edges)))
    eta = F(4, z)  # Only the fully open path connects the original endpoints.
    assert ratio == F(4165775056, 4165540681)
    assert ratio > 1/(1-eta) == F(19532, 19531)
    print("Seven-edge path, q=4: pinning ratio", ratio, ">", 1/(1-eta))


def constants():
    j = 25
    lam = F(1, 2*(2*j+1)**2*2**j)
    assert lam*(2*j+1)**2*2**j == F(1, 2)
    # (2) controls w only up to unknown constants. No numerical RSW input.
    assert (2*4+1)**2 == 81 and 8*F(1, 16) == F(1, 2)  # epsilon = 16**(-81)
    for s in range(40, 601):
        a = s//20
        assert 3*a + 2 + (s+1)//2 <= s
        assert 40*s > 2*a
        assert 20*s - 3*a - 2 >= 18*s and 20*s + 3*a + 2 <= 22*s
        assert 20*s + 3*a + 2 + a <= 24*s
        # A floor(s/4)-side square fits between heights s/3 and 2*s/3.
        assert (s+2)//3 + s//4 <= 2*s//3
    for m in (512, 513, 1000, 2**15):
        assert m//2 - 2 >= 27
        for s in (4, 5, 6, 7, 41, 1000):
            h = 4*((m*s+3)//4)
            assert m*s <= h <= (m+1)*s and h % 4 == 0
            for offset in (0, 1, 100*(m+1)-1):
                ell = 100*(m+1)*s+offset
                assert ell//(100*(m+1)) == s
                assert 400*(m+1)*s >= ell and 100*h <= ell
            for r in (100*h, 100*h+4, 1024*h):
                assert F(r, 8)+5*h+1 + F(h, 2)+1 < F(r, 2)
    print("Collar, absorption and dual path arithmetic OK")


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--cegar"]):
        raise SystemExit("Usage: python3 verify.py [--cegar]")
    timed = "--cegar" in sys.argv
    block_tests(timed)
    if not timed:
        for weight in (F(3, 2), F(2), F(3), F(4)):
            joint_tests(weight)
        path_tests()
        path_tests(2, 3)
        path_tests(3, 3)
        constants()
        pinned_tests()
        field_change_tests()
        path_obstruction()
    print("PASS - finite checks only")

