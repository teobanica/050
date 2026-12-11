# Hadamard matrices over noncommutative algebras

**Teo and Codex** (December 2026)

This repository contains the 86-page preprint, its LaTeX source and two Python scripts for the computational checks.

## Summary

Over a $C^*$-algebra we can divide one row of a Hadamard matrix by another in two ways. Already at order $4$ the two quotients can give different quantum permutation groups. We study three definitions of a Hadamard matrix according to the relations between the quotient vectors and their projections.

- **Diţă products.** We compute Hopf images for deformations of Fourier matrices. With free generators as parameters, the row and column groups are the corresponding free wreath products. Both groups remain unchanged when we impose order $q$ on each free generator, for any $q\geq 2$.
- **Small orders.** Suppose the entries commute along each row and each column. For a dephased matrix of order $N\leq 5$ all its entries then commute. At order $5$ we obtain a decomposition into permuted Fourier matrices, extending Haagerup’s classification. The same decomposition holds at order $7$ and level $7^r$ for every $r\geq 1$.
- **The Pauli–Weyl model.** At every order $4^m$ with $m\geq 2$ we realize the quantum group of the Pauli–Weyl model by a Hadamard matrix of level $6$. We characterize this group by a cubic invariant.
- **Real circulant matrices.** For type I we construct examples over $M_2(\mathbb C)$ at every order. Requiring equality of the quotient projections leaves exactly the orders $1,2,4$. Requiring equality of the quotient vectors leaves $1,4$.
- **Quantum colorings.** For $N\geq 3$ the sign cube admits a quantum clique of size $N$ if and only if the unit sphere $S^{N-1}$ admits a quantum $N$-coloring. In both graphs adjacency means orthogonality.

## Contents

[050.pdf](050.pdf) is the paper and [050.tex](050.tex) is its LaTeX source.

| File | Computational checks |
| --- | --- |
| [hadamard-checks.py](hadamard-checks.py) | Small orders, cyclic sign sequences, the Williamson identity at length 29, Pauli–Weyl directions and character moments. |
| [cancellations.py](cancellations.py) | The real matrix of order 64, the parity obstruction from 15 rectangles and the test for prescribed round-robin matchings. |

## Computational checks

Run both commands from the repository root with Python 3.10 or later. Both scripts use only the standard library.

```sh
python3 hadamard-checks.py
python3 cancellations.py
```
