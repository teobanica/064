"""Exact membership for finite lists with free diagonal torus (Sections 4 and 6).

The input is a sequence of signed nonzero integers. Equal absolute values
are legs of the same block. Order and signs matter. The empty string is ().
Example: python3 free.py
No external packages are required. The relabeling step is exponential in
the number of different names in a generator, not in the queried length.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import product
from math import gcd


def inverse(word):
    return tuple(-a for a in reversed(word))


def reduce_word(word):
    out = []
    for a in word:
        if out and out[-1] == -a:
            out.pop()
        else:
            out.append(a)
    return tuple(out)


def neutral(a):
    return (a, -a)


def turn(a, w, start=1, end=1):
    w = tuple(w)
    return neutral(start*a) + w + neutral(end*a) + inverse(w)


def diamond(a, b, w=()):
    w = tuple(w)
    return (neutral(a) + w + neutral(b) + inverse(w)) * 2


def names(word):
    return tuple(sorted(set(map(abs, word))))


def readings(s):
    """The short crossing arcs in the row criterion suffice."""
    if any(type(x) is not int or x == 0 for x in s):
        raise ValueError("use signed nonzero integers")
    if reduce_word(s):
        raise ValueError("the free diagonal torus hypothesis fails")
    gaps, arcs = set(), set()
    for pos, sign in enumerate(s):
        a = abs(sign)
        suffix = s[pos+1:] + s[:pos]
        j = next(i for i, t in enumerate(suffix) if abs(t) == a)
        x = suffix[:j]
        prefix = (a,) if sign > 0 else ()
        last = (-a,) if suffix[j] < 0 else ()
        gaps.add((a, reduce_word(prefix + x + last)))
        exterior = set(names(suffix[j+1:]))
        for k, val in enumerate(x):
            b = abs(val)
            if b in exterior:
                last = (-b,) if val < 0 else ()
                arcs.add((a, b, reduce_word(prefix + x[:k] + last)))
                exterior.remove(b)
    return gaps, arcs


class Automaton:
    """A finite path automaton, with 0 for the empty transition."""
    def __init__(self):
        self.edges = []
        self.start = self.new()
        self.end = self.start

    def new(self):
        state = len(self.edges)
        self.edges.append(defaultdict(set))
        self.edges[-1][0].add(state)
        return state

    def path(self, i, w, j):
        if not w:
            self.edges[i][0].add(j)
        for k, x in enumerate(w):
            h = j if k+1 == len(w) else self.new()
            self.edges[i][x].add(h)
            i = h

    def subgroup(self, generators):
        for w in generators:
            self.path(self.end, w, self.end)
            self.path(self.end, inverse(w), self.end)

    def middle(self, words):
        old = self.end
        self.end = self.new()
        for w in words:
            self.path(old, w, self.end)

    def saturate(self):
        # Empty transitions encode paths reducible to the identity.
        edges = self.edges
        change = True
        while change:
            change = False
            for state in edges:
                add = set()
                for j in state[0]:
                    add.update(edges[j][0])
                for x, targets in state.items():
                    if x:
                        for j in targets:
                            for k in edges[j][0]:
                                add.update(edges[k].get(-x, ()))
                if not add <= state[0]:
                    state[0].update(add)
                    change = True
        return self

    def accepts(self, word):
        states = self.edges[self.start][0]
        for x in reduce_word(word):
            states = {k for i in states for j in self.edges[i].get(x, ())
                      for k in self.edges[j][0]}
        return self.end in states


def renamed(w, rho):
    return reduce_word(rho[abs(x)] if x > 0 else -rho[abs(x)] for x in w)


class Family:
    def __init__(self, generators=()):
        self.generators = tuple(tuple(w) for w in generators)
        self.rules = [(names(w), *readings(w)) for w in self.generators]

    @lru_cache(None)
    def data(self, alphabet):
        H = {a: set() for a in alphabet}
        E = defaultdict(set)
        for a in alphabet:
            E[a, a].add(())
        for domain, gaps, arcs in self.rules:
            for image in product(alphabet, repeat=len(domain)):
                rho = dict(zip(domain, image))
                for a, w in gaps:
                    g = renamed(w, rho)
                    if g:
                        H[rho[a]].add(g)
                for a, b, w in arcs:
                    g = renamed(w, rho)
                    E[rho[a], rho[b]].add(g)
                    E[rho[b], rho[a]].add(inverse(g))
        return H, E

    @lru_cache(None)
    def machine(self, alphabet, a, b=None):
        H, E = self.data(alphabet)
        m = Automaton()
        m.subgroup(H[a])
        if b is not None:
            m.middle(E.get((a, b), ()))
            m.subgroup(H[b])
        return m.saturate()

    def stabilizes(self, a, w):
        w = tuple(w)
        return self.machine(names((a,) + w), a).accepts(w)

    def commutes(self, a, b, w):
        w = tuple(w)
        return self.machine(names((a, b) + w), a, b).accepts(w)

    def contains(self, s):
        s = tuple(s)
        if reduce_word(s):
            return False
        gaps, arcs = readings(s)
        return (all(self.stabilizes(a, w) for a, w in gaps) and
                all(self.commutes(a, b, w) for a, b, w in arcs))

    def period(self):
        d = 0
        for _, gaps, _ in self.rules:
            for _, x in gaps:
                d = gcd(d, sum(1 if i>0 else -1 for i in x))
        return d

    def normal_part(self):
        """Intersect with K_N^+ by adjoining the normality block."""
        return Family(self.generators + tuple(upper(1)))

    def entry_period(self):
        """Entry period after imposing normality. End corrections only
        involve the marked letter, which is not counted here.
        """
        s = 0
        for _, gaps, _ in self.rules:
            for a, w in gaps:
                for b in names(w):
                    if b != a:
                        s = gcd(s, w.count(b)-w.count(-b))
        return s

    def equivalent(self, other):
        return (all(self.contains(w) for w in other.generators) and
                all(other.contains(w) for w in self.generators))



def upper(d):
    """The defining list of R_N(d) inside K_N^{++}."""
    return [turn(1, range(2, d+1), -1, 1)] if d else []


if __name__ == "__main__":
    large, normal, two, three = [Family(upper(d)) for d in range(4)]
    for d, G in enumerate((large, normal, two, three)):
        assert G.period() == d
        assert G.contains((1, -1, 1, -1))
        assert G.contains((1, 2, -2, -1))
        assert G.contains((1, 1, -1, -1)) == (d == 1)
        assert G.stabilizes(1, (1, 1, 1, 1, 1, 1)) == (d != 0)
        for t in upper(d):
            assert G.equivalent(Family([inverse(t[1:]+t[:1])]))
    assert two.stabilizes(1, (1, 2))
    assert not two.stabilizes(1, (2, 1))
    assert not two.stabilizes(1, (2, 2))
    assert two.commutes(1, 2, (1,))
    assert not two.commutes(1, 2, ())
    assert three.stabilizes(1, (1, 3, 2))
    assert not three.stabilizes(1, (1, 3))
    assert three.commutes(1, 2, (1, 3))
    assert not three.stabilizes(1, (2, 2, 2))
    # A commutation of range projections has no normality consequence.
    crossing = Family([diamond(1, 2)])
    assert crossing.commutes(1, 2, ())
    assert crossing.period() == 0
    assert not crossing.commutes(1, 2, (1,))
    print("All checks for the two supports, periods and commutations passed.")


    def normal_family(generators=()):
        return Family(generators).normal_part()

    free = normal_family()
    t = turn(1, (2, 2))
    two = normal_family([t])
    crossing = diamond(1, 2)
    inner = diamond(1, 2, (3,))
    assert free.contains((1, 2, -2, -1))
    assert not free.contains(crossing)
    assert two.contains(crossing) and not two.contains(inner)
    assert two.contains(turn(4, (-5,)*6))
    assert not two.contains(turn(1, (2,)))
    assert not two.stabilizes(1, (3, 2, 2, -3))
    assert two.stabilizes(1, (1, 2, 2, -1))
    assert two.equivalent(normal_family([t[2:]+t[:2], crossing]))
    assert normal_family([inner]).contains(crossing)
    assert not normal_family([inner]).contains(t)
    # Free cancellation through the middle word of a double coset.
    m = Automaton()
    m.subgroup([(1, 2)])
    m.middle([(-2, 3)])
    m.subgroup([(-3, 4)])
    assert m.saturate().accepts((1, 4)) and not m.accepts((1,))
    print("All subgroup, double coset and partition checks passed.")


    assert two.period() == 1 and two.entry_period() == 2
    assert large.period() == 0 and large.entry_period() == 0
    assert three.period() == 3 and three.entry_period() == 1
