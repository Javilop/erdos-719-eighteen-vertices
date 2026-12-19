"""Independent double counts on examples, and tests of the sampling argument."""
from collections import Counter
from itertools import combinations as choose, combinations_with_replacement as multi
from math import comb, prod
from random import Random

from check import SCALE, block_weight, need

V = frozenset(range(18))


def subs(s, k):
    return [frozenset(t) for t in choose(sorted(s), k)]


P, T, B, U, W = [subs(V, k) for k in range(2, 7)]
PAIRS = {t: subs(t, 2) for t in T + U}
FACES = {b: frozenset(subs(b, 3)) for b in B + U + W}


def cyclic():
    def ok(t):
        sizes = Counter(x % 3 for x in t)
        return len(sizes) == 3 or any(sizes[i] == 2 and sizes[(i+1) % 3] == 1 for i in range(3))
    h = set(filter(ok, T))
    need(len(h) == 486 and not any(FACES[b] <= h for b in B), 'cyclic lower bound')
    return h


def sampling():
    selected, off, missed, two, seen = 0, 0, 0, 0, Counter()
    for b in B:
        spare = b & {16, 17}
        if len(spare) == 2:
            two += 1
        elif spare:
            x, y, z = b - spare
            need((x ^ y ^ z) not in b, 'one competing label')
            missed += 1
        else:
            x, y, z, t = b
            s = x ^ y ^ z ^ t
            if s:
                labels = {u ^ s for u in b}
                need(len(labels) == 4 and b.isdisjoint(labels), 'four new labels')
                off += 1
            else:
                selected += 1
                seen.update(FACES[b])
    need(seen == Counter(t for t in T if max(t) < 16), 'Steiner property')
    need((selected, off, missed, two) == (140, 1680, 1120, 120), 'sampling frequencies')
    for a in (16, 17, 18):
        need(block_weight(a, (1,)*4) == 3*SCALE, 'isolated block')
        need(block_weight(a, (a-3,)*4) == 3*SCALE // (13+4*(a-16)), 'full degree')
        for q in multi(range(1, a-2), 4):
            w = block_weight(a, q)
            for i in range(4):
                if q[i] < a-3:
                    need(w >= block_weight(a, q[:i]+(q[i]+1,)+q[i+1:]), 'weight monotonicity')


def random_example(a, seed):
    rng = Random(seed)
    h = {t for t in T if rng.randrange(100) < 70}
    marked = set(range(a, 18))
    for b in B:
        if b & marked and FACES[b] <= h:
            h.remove(next(t for t in subs(b, 3) if t & marked))
    return h


def identities(h, a):
    """The examples need not be counterexamples. Use actual degrees in the cap identity."""
    marked = set(range(a, 18))
    blocks = [b for b in B if FACES[b] <= h]
    need(all(b.isdisjoint(marked) for b in blocks), 'marked vertex')
    c = Counter(t for b in blocks for t in FACES[b])
    holes = set(T) - h
    av = Counter(p for t in holes for p in PAIRS[t])
    dv = Counter(x for t in holes for x in t)
    need(sum(c.values()) == 4*len(blocks), 'incidence')
    for p in P:
        x, y = p
        total = sum(av[q] for t in T if p <= t for q in PAIRS[t])
        need(total == 14*av[p] + 2*(dv[x]+dv[y]), 'pair neighbourhood')
    lhs, rhs = Counter(), Counter()
    for b in blocks:
        for t in FACES[b]:
            for s in FACES[b] - {t}:
                for j in range(15-c[s], 15-c[t]):
                    lhs[c[t], j] += 1
    for t in h:
        for p in PAIRS[t]:
            for j in range(av[p], 15-c[t]):
                rhs[c[t], j] += c[t]
    need(lhs <= rhs, 'ordered faces')

    if a >= 16:
        stored = set(blocks)
        by_block, by_six = Counter(), Counter()
        for b in blocks:
            counts = {x: sum((f | {x}) in stored for f in FACES[b]) for x in V-b}
            need(set(counts.values()) <= {0, 1, 2, 4}, 'outside values')
            incident = [c[f]-1 for f in FACES[b]]
            u = Counter(counts.values())
            need(sum(incident) == sum(counts.values()), 'total extensions')
            need(u[4] <= min(incident) <= max(incident) <= 14-u[0], 'extension limits')
            for i, j in multi((0, 1, 2, 4), 2):
                by_block[i, j] += comb(u[i], 2) if i == j else u[i]*u[j]
        for s in W:
            l = [b for b in subs(s, 4) if b in stored]
            for b in l:
                i, j = sorted(sum(x not in t for t in l)-1 for x in s-b)
                by_six[i, j] += 1
        need(by_block == by_six, 'signature incidence')

    balance, pairs, degrees, stars = (Counter() for _ in range(4))
    for u in U:
        m = FACES[u] & holes
        for x in u:
            r = len((u-{x}) & marked)
            count = sum(x not in t for t in m)
            balance[r, count] += 18-a-r if x not in marked else -(a-4+r)
            link = [t for t in m if x in t]
            for t in link:
                degrees[x, len((t-{x}) & marked)] += 1
            for t, t1 in choose(link, 2):
                k, l = sorted(len((v-{x}) & marked) for v in (t,t1))
                stars[x, k, l] += 14 if len(t & t1) == 1 else 1
        for p in PAIRS[u]:
            v = u-p
            miss = {x for x in v if p | {x} in holes}
            pairs[p, len(v & marked), len(miss-marked), len(miss & marked)] += 1
    need(not any(balance.values()), 'extension balance')

    for p in P:
        x = sum(1 for v in V-p-marked if p | {v} in holes)
        y = av[p]-x
        r = len(p & marked)
        for l in range(4):
            for i in range(4-l):
                for j in range(l+1):
                    n = comb(x,i)*comb(a-2+r-x,3-l-i)*comb(y,j)*comb(18-a-r-y,l-j)
                    need(pairs[p,l,i,j] == n, 'pair extension')
    for x in V:
        d = Counter(len((t-{x}) & marked) for t in holes if x in t)
        for i in range(3):
            need(degrees[x,i] == 105*d[i], 'degree')
            for j in range(i,3):
                n = comb(d[i],2) if i == j else d[i]*d[j]
                need(stars[x,i,j] == 14*n, 'pairs at a vertex')
    extensions = {t: {x: sum(p | {x} in holes for p in PAIRS[t]) for x in V-t} for t in T}
    for t in T:
        s = sum(av[p] for p in PAIRS[t])
        d = Counter(extensions[t].values())
        need(sum(i*k for i, k in d.items()) == s - 3*(t in holes), 'profile sum')
        if t in h:
            need(d[0] == c[t] and max(av[p] for p in PAIRS[t]) <= 15-c[t] <= s,
                 'profile degree bounds')
    for length, outer in [(2,U), (3,W)]:
        if length == 3 and a < 16:
            continue
        direct, by_profile = Counter(), Counter()
        for u in outer:
            for t in FACES[u]:
                seq = tuple(sorted(extensions[t][x] for x in u-t))
                direct[t in holes, seq] += 1
        for t in T:
            d = Counter(extensions[t].values())
            for seq in multi(range(4), length):
                by_profile[t in holes, seq] += prod(comb(d[i], seq.count(i)) for i in range(4))
        need(direct == by_profile, 'multiple outside points')


if __name__ == '__main__':
    sampling()
    identities(cyclic(), 18)
    identities(set(T), 18)
    identities(set(), 18)
    for a in range(12, 19):
        identities(random_example(a, 107*a), a)
    print('Cyclic and sampling tests and ten sets of incidence checks passed.')
