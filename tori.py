"""Check the spelling lemma in Section 12 by counting directed edge passages.

A vertex of the Cayley graph of the free product of N cyclic groups of
order s is a tuple of (letter, exponent) pairs in free product normal form.
We count all positive words of length 2s and group them by their endpoints
and edge counts. We test all classes for collisions with different first letters.
"""
from collections import Counter
from itertools import product


def step(path, a, s):
    if not path or path[-1][0] != a:
        return path + ((a, 1),)
    k = path[-1][1] + 1
    return path[:-1] if k == s else path[:-1] + ((a, k),)


def key(word, s):
    point = ()
    counts = Counter()
    for a in word:
        counts[point, a] += 1
        point = step(point, a, s)
    return point, frozenset(counts.items())


def check(n, s):
    def words():
        return product(range(n), repeat=2*s)
    # Keep one representative for each set of edge counts and endpoint.
    seen = {}
    collisions = 0
    for word in words():
        k = key(word, s)
        first = seen.setdefault(k, word)
        if first[0] != word[0]:
            collisions += 1
            a, b = first[0], word[0]
            assert first == (a,)*s + (b,)*s
            assert word == (b,)*s + (a,)*s
    assert collisions == n*(n-1)//2
    return n**(2*s), collisions


if __name__ == "__main__":
    total = pairs = 0
    for n, bound in [(2, 8), (3, 5), (4, 4), (5, 3)]:
        for s in range(2, bound + 1):
            count, found = check(n, s)
            print("N =", n, "s =", s, "words =", count, "exchanged cycles =", found)
            total += count
            pairs += found
    print("All checks passed for", total, "words and", pairs, "exchanges.")
