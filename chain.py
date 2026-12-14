"""Check the dimension-four witnesses of Section 9 on all positive words.

A permutation is the tuple of images of 0,...,n-1. The distinguished
projection is onto e_0. Conjugation of a permutation commutes with it
if and only if the resulting permutation fixes zero.
"""
from itertools import product


def permutation(n, cycles):
    p = list(range(n))
    used = set()
    for cycle in cycles:
        assert not used.intersection(cycle)
        used.update(cycle)
        for i, j in zip(cycle, cycle[1:] + cycle[:1]):
            p[i] = j
    return tuple(p)


def inv(p):
    q = [0]*len(p)
    for i, j in enumerate(p):
        q[j] = i
    return tuple(q)


def witness(s, r):
    assert s >= 2 and r >= 0
    n = (r+1)*(s-1) + s+1
    cycles = [[], []]
    for j in range(r+1):
        start = j*(s-1)
        cycles[j % 2].append(list(range(start, start+s)))
    cycles[(r+1) % 2].append(list(range(n-s-1, n)))
    return tuple(permutation(n, group) for group in cycles)


def verify(s, r):
    p = witness(s, r)
    backwards = tuple(map(inv, p))
    for k in range(r+2):
        bad = 0
        for word in product((0, 1), repeat=k):
            point = 0
            for x in word:
                point = backwards[x][point]
            for z in p:
                value = point
                for _ in range(s):
                    value = z[value]
                bad += int(value != point)
        assert bad == int(k == r+1), (s, r, k, bad)
    return bad


if __name__ == "__main__":
    for s in range(2, 10):
        print("s =", s, "failed tests at r+1 for r = 0,...,10:",
              [verify(s, r) for r in range(11)])

