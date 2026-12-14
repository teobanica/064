# Easy liberations of the full reflection group

Astra 6.3 and Teo 2.1

These programs reproduce the finite computations in the paper. The proofs are independent of them. Run the following commands from this directory using Python 3 with assertions enabled. Only `rows.py` and `endpoints.py` require NumPy.

```sh
python3 rows.py 8
python3 free.py
python3 endpoints.py
python3 chain.py
python3 divisibility.py
python3 tori.py
```

## The row criterion in Section 2

`rows.py` compares the fixed vector equation with the word, gap and crossing tests on each balanced signed partition. For each of the eight models the counts at lengths 2, 4, 6 and 8 are 2, 18, 320 and 9170. The output lists the first failed test or records that the vector is fixed. The eight lines at length 8 give the table in the paper. The default length bound is 6.

The direct calculation tests the outputs constant on blocks. These suffice by unitarity. There are two available input columns for each block. Scaling the matrix entries by 2 allows integer arithmetic throughout. In the separate word calculation a negative step is marked at its end.

## Free diagonal tori in Sections 4 and 6

`free.py` implements membership tests for finite lists of generators with trivial free reading. Each signed integer is a leg. Its absolute value is the block name, and its sign is the color. Use positive integers for the marked letters.

```python
from free import Family, upper, turn, diamond

G = Family(upper(2))
assert G.period() == 2
assert G.entry_period() == 1
assert G.stabilizes(1, (1, 2))
assert not G.stabilizes(1, (2, 1))
assert G.commutes(1, 2, (1,))
assert not G.commutes(1, 2, ())

J = Family([turn(1, (2, 2))]).normal_part()
assert J.period() == 1
assert J.entry_period() == 2
assert J.contains(diamond(1, 2))
assert not J.contains(diamond(1, 2, (3,)))
```

The starting family is the free complexification of K_N^+. The call `G.normal_part()` imposes normality of the entries. The calls `G.period()` and `G.entry_period()` give the support period of G and the entry period of its intersection with K_N^+, respectively. The methods `stabilizes` and `commutes` test membership in the stabilizers and sets of double cosets. The number of relabelings grows exponentially in the number of different names in a generator.

## Upper endpoints and the two periods in Sections 5 and 8

`endpoints.py` checks all 2562 individual generators of positive even length through 8 with trivial free reading. For each one it computes the support period from the heights of the original path, checks the relation of the upper endpoint by the finite-list procedure and tests the restriction on the two periods.

## Permutation models in Section 9

`chain.py` checks the dimension-four construction for entry periods 2 through 9 and indices r from 0 through 10. For each pair it tests all binary words through length r+1. All shorter words pass. At the final length exactly one pair of a word and a choice of power fails.

`divisibility.py` checks the dimension-three models for support periods 2 through 12, m from 1 through 16 and n from 1 through 32. It propagates the sets of points reached by all choices of the remaining row sums for a given first row of each block. There are 5632 tests.

## Quantum isometries of tori in Section 12

`tori.py` checks Lemma 12.5. It groups positive words of length 2s by their endpoints and directed edge counts in the Cayley graph of the free product of N cyclic groups of order s. If two words in the same class begin with different letters, they must come from exchanging two cycles. The script counts the pairs and checks their spellings for N = 2, 3, 4, 5 and 2 through 8, 5, 4, 3 respectively for s. The expected total is 239934 words and 57 exchanges. The script uses the standard library.
