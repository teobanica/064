"""Independent finite checks of the oriented row criterion. Requires NumPy.

Run python3 rows.py or python3 rows.py 8. Generate balanced partitions
with distinct block names in order of first appearance. Evaluate the
fixed-vector equation and the three tests separately, with integer
arithmetic. Each quantum matrix has two 2-by-2 support blocks.
"""
import sys
from itertools import product
from functools import lru_cache

import numpy as np


def balanced(n, w=(), charges=()):
    if sum(map(abs, charges)) > n:
        return
    if n == 0:
        yield w
        return
    for i in range(len(charges)+1):
        for e in (1, -1):
            new = list(charges)
            if i == len(charges):
                new.append(0)
            new[i] += e
            yield from balanced(n-1, w+(e*(i+1),), tuple(new))


@lru_cache(None)
def choices(m, n):
    return np.array(list(product(range(n), repeat=m)), dtype=int).T


I = np.eye(3, dtype=np.int64)
s = I[[1, 0, 2]]
t = I[[0, 2, 1]]
z = s @ t
q = np.diag([2, 0, 0])


def model(p, r, units):
    # Store twice each projection, twice each u_ij. For each of the
    # four rows keep precisely the two columns in the support block.
    P = np.stack((p, 2*I-p, r, 2*I-r))
    V = np.array(units)
    Q = adj(V) @ P @ V
    assert np.array_equal(Q[0]+Q[1], 2*I) and np.array_equal(Q[2]+Q[3], 2*I)
    U = np.stack((P, 2*I-P), axis=1) @ V[:, None]
    return U, P, V


def adj(x):
    return np.swapaxes(x, -1, -2)


def fixed(w, U):
    m = max(map(abs, w))
    i = choices(m, 4)
    j = choices(m, 2)
    result = I
    for x in w:
        a = abs(x)-1
        value = U[i[a, :, None], j[a, None, :]]
        result = result @ (value if x > 0 else adj(value))
    # Compatible outputs suffice, since U is unitary before scaling.
    return np.all(result.sum(axis=1) == (2**len(w))*I)


def tests(w, P, V):
    m = max(map(abs, w))
    i = choices(m, 4)

    def evaluate(path):
        result = I
        for x in path:
            unit = V[i[abs(x)-1]]
            result = result @ (unit if x > 0 else adj(unit))
        return result

    if not np.all(evaluate(w) == I):
        return "word"
    arcs = []
    for k, x in enumerate(w):
        a = abs(x)
        row = w[k+1:] + w[:k]
        stop = next(h for h, y in enumerate(row) if abs(y) == a)
        gap = row[:stop]
        start = (a,) if x > 0 else ()
        end = (-a,) if row[stop] < 0 else ()
        u = evaluate(start + gap + end)
        p = P[i[a-1]]
        if not np.array_equal(p @ u, u @ p):
            return "gap"
        for h, y in enumerate(gap):
            if any(abs(y) == abs(b) for b in row[stop+1:]):
                end = (y,) if y < 0 else ()
                arcs.append((a, abs(y), start + gap[:h] + end))
    for a, b, path in arcs:
        u = evaluate(path)
        p = P[i[a-1]]
        r = u @ P[i[b-1]] @ adj(u)
        if not np.array_equal(p @ r, r @ p):
            return "crossing"
    return "fixed"


if __name__ == "__main__":
    from collections import Counter
    top = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    if top not in (2, 4, 6, 8):
        raise SystemExit("use 2, 4, 6 or 8")
    models = {
        "diagonal": model(2*I, 2*I, [s, t, z, I]),
        "gaps": model(q, 2*I, [I, I, z, I]),
        "crossings": model(I+s, I+t, [I, I, I, I]),
        "normal mixed": model(I+s, I+t, [s, I, t, I]),
        "shift": model(q, 2*I, [z, z, z, z]),
        "two shifts": model(q, 2*I, [z, z, t, I]),
        "reflections": model(I+s, I+t, [z, z, z, z]),
        "mixed": model(I+s, I+t, [z, s @ z, s, t @ s]),
    }
    for n in range(2, top+1, 2):
        for name, (U, P, V) in models.items():
            counts = Counter()
            for word in balanced(n):
                observed = fixed(word, U)
                status = tests(word, P, V)
                assert observed == (status == "fixed"), (name, word, status)
                counts[status] += 1
            print(n, name, sum(counts.values()), dict(counts), flush=True)

