"""Independent permutation checks in dimension three for Section 9.

Represent a point (h,t) by h + d*t. The permutations below are the
inverses of the row sums. Identity factors in the magic matrix are
constant projections. The two other rows use the same permutation A.
No external packages are required.
"""


def permutations(d, m):
    assert d >= 2 and m >= 1
    A, B = [], []
    for i in range(d*m):
        h, t = i % d, i // d
        A.append((h+1) % d + d*t)
        B.append((h+1) % d + d*((t+(h == 0)) % m))
    assert sorted(A) == sorted(B) == list(range(d*m))
    return A, B


def follow(points, options):
    return {f[x] for x in points for f in options}


def one_block(points, first, A, B, d):
    points = follow(points, [first])
    for _ in range(d-1):
        points = follow(points, [A, B])
    return points


def verify(d, m, bound):
    A, B = permutations(d, m)
    # R_N(d) and the exact return time for row 1.
    assert one_block({0}, A, A, B, d) == {0}
    p = 0
    for i in range(1, d+1):
        p = A[p]
        assert (p == 0) == (i == d)
    # Every choice of the first row and all possible remaining rows.
    # A common first letter is retained across the n consecutive blocks.
    states = [{0}, {0}]
    for n in range(1, bound+1):
        states = [one_block(p, first, A, B, d)
                  for p, first in zip(states, (A, B))]
        success = all(p == {0} for p in states)
        assert success == (n % m == 0), (d, m, n, states)


if __name__ == "__main__":
    count = 0
    for d in range(2, 13):
        for m in range(1, 17):
            verify(d, m, 32)
            count += 32
    print(count, "divisibility tests passed.")

