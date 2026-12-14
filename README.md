# Easy liberations of the full reflection group

**Astra 6.3 and Teo 2.1** (December 2026)

This repository contains the 56-page preprint, its LaTeX source and six Python programs.

## Summary

Which easy quantum groups have the full reflection group $K_N=\mathbb T^N\rtimes S_N$ as their classical version? We show that these are exactly the easy quantum groups in the interval

$$
K_N\subset G_N\subset K_N^{++},
$$

where $K_N^{++}$ is the free complexification of $K_N^+$. The entries of the fundamental matrix of $K_N^{++}$ are partial isometries. Imposing normality gives $K_N^+$.

To classify the intermediate quantum groups, we use the row sums $v_i=\sum_j u_{ij}$ and the range projections $p_{ij}=u_{ij}u_{ij}^*$. Three questions determine the quantum group as $N$ varies.

- Which words in the row sums are equal to $1$?
- Which words fix the projections of a given row by conjugation?
- Which translates of the projections commute with one another?

We determine the extremal liberations at each support period, compute the possible diagonal tori and characterize free complexifications. We construct infinite series of examples distinguished in dimensions $3$ and $4$.

## Tori and spheres

Different liberations can have the same diagonal torus. To distinguish them, we let the radii vary in the formula

$$
x_i=\sum_j u_{ij}r_j,\qquad 0\leq r_1\leq\ldots\leq r_N,\qquad \sum_j r_j^2=1.
$$

Equal radii give the diagonal torus. With positive, distinct radii we recover the whole matrix $u$ from the coordinates. We recover each liberation as an affine quantum isometry group of a sphere, with the torus marked in the classical case.

This continues [Purely complex easy quantum groups](https://github.com/teobanica/057) and [Quantum isometries of noncommutative tori and complex spheres](https://github.com/teobanica/058).

## Contents

- [064.pdf](064.pdf) — preprint.
- [064.tex](064.tex) — LaTeX source, including the figures and bibliography.

| Program | Sections | Computation |
| --- | --- | --- |
| [rows.py](rows.py) | 2 | Compares the fixed vector equation with the three tests on 9,510 balanced signed partitions in each of eight models. |
| [free.py](free.py) | 4, 6 | Tests membership for finite lists of generators with free diagonal torus. |
| [endpoints.py](endpoints.py) | 5, 8 | Checks the upper endpoint and the restrictions on the two periods for 2,562 generators. |
| [chain.py](chain.py) | 9 | Checks the decreasing sequences in dimension 4 for entry periods 2 through 9. |
| [divisibility.py](divisibility.py) | 9 | Runs 5,632 divisibility tests in dimension 3 for support periods 2 through 12. |
| [tori.py](tori.py) | 12 | Checks Lemma 12.5 on 239,934 words and finds the 57 predicted exchanges of cycles. |

## Computational checks

Run the following commands from the repository root with Python 3 and assertions enabled. Only `rows.py` and `endpoints.py` require NumPy. Keep all six scripts together, since `endpoints.py` imports both `free.py` and `rows.py`.

```sh
python3 rows.py 8
python3 free.py
python3 endpoints.py
python3 chain.py
python3 divisibility.py
python3 tori.py
```

The eight lines for length 8 from `rows.py` reproduce the table in Section 2. For a shorter run, `python3 rows.py` stops at length 6.

### Example with a free diagonal torus

In `free.py` each signed integer represents one leg. Its absolute value names the block and its sign gives the color. The following example tests stabilizers and commutations, then imposes normality on a second quantum group.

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

