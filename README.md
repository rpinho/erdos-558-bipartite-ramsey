# Erdos Problem #558: Five New Lower Bounds for Diagonal Complete Bipartite Ramsey Numbers

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25677478.svg)](https://doi.org/10.5281/zenodo.25677478)

This repository reports five new lower bounds for two-color diagonal complete bipartite Ramsey numbers $R_2(K_{s,t}) = R(K_{s,t}, K_{s,t})$, directly advancing [Erdos Problem #558](https://www.erdosproblems.com/558) ("Determine $R_k(K_{s,t})$").

Each witness is an explicit near-regular **2-block circulant** two-coloring of $K_N$ on $N = 2m$ vertices (with $m$ even) avoiding monochromatic $K_{s,t}$ in both color classes. All five lower bounds strictly improve the standing entries in Radziszowski's dynamic survey *Small Ramsey Numbers* (Electronic Journal of Combinatorics, DS1.18, 2026, Section 3.3.1(k), originally from Harborth and Krause, 2006).

## Summary of New Lower Bounds

| Ramsey Number | Prior Record (DS1.18, 2026) | New Lower Bound | Gain | Witness Order $N = 2m$ | Max Common Neighbors ($c_0, c_1$) | Witness File |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| $R_2(K_{3,7})$ | $\ge 42$ [HaKr2] | **$\ge 45$** | **+3** | $44 = 2 \times 22$ | $6, 6 < 7$ | `witnesses/K3_7_N44.txt` |
| $R_2(K_{3,8})$ | $\ge 43$ [HaKr2] | **$\ge 53$** | **+10** | $52 = 2 \times 26$ | $7, 7 < 8$ | `witnesses/K3_8_N52.txt` |
| $R_2(K_{4,5})$ | $\ge 42$ [HaKr2] | **$\ge 45$** | **+3** | $44 = 2 \times 22$ | $4, 4 < 5$ | `witnesses/K4_5_N44.txt` |
| $R_2(K_{4,6})$ | $\ge 43$ [HaKr2] | **$\ge 49$** | **+6** | $48 = 2 \times 24$ | $5, 5 < 6$ | `witnesses/K4_6_N48.txt` |
| $R_2(K_{4,7})$ | $\ge 54$ [HaKr2] | **$\ge 57$** | **+3** | $56 = 2 \times 28$ | $6, 6 < 7$ | `witnesses/K4_7_N56.txt` |

## Method (One-Sentence Summary)

We search balanced 2-block circulant two-colorings on $N = 2m$ vertices (with even block size $m$ so the involutive half-distance $m/2$ permits exact near-regularity $\deg \in \{m-1, m\}$) using $\mathbb{Z}_m$ orbit-reduced simulated annealing with 1-bit and 2-bit flips, then exhaustively verify all $\binom{N}{s}$ vertex $s$-subsets in both colors with an independent zero-shared-code script.

## Explicit 2-Block Circulant Generators

For each witness on $V = \{0, \dots, m-1\} \cup \{m, \dots, 2m-1\}$, color 0 consists of:
- Intra-block edges $\{i, (i+d) \bmod m\}$ for $d \in A \subseteq \{1, \dots, m/2\}$ inside block 0,
- Intra-block edges $\{m+i, m+((i+d) \bmod m)\}$ for $d \in C \subseteq \{1, \dots, m/2\}$ inside block 1,
- Cross-block edges $\{i, m+((i+d) \bmod m)\}$ for $d \in B \subseteq \{0, \dots, m-1\}$.

All remaining edges of $K_{2m}$ receive color 1.

- **$R_2(K_{3,7}) \ge 45$ ($m = 22$):**
  - $A = \{5, 7, 8, 9, 10\}$
  - $C = \{1, 2, 3, 4, 6, 11\}$
  - $B = \{2, 3, 4, 5, 8, 9, 11, 12, 17, 18, 21\}$
- **$R_2(K_{3,8}) \ge 53$ ($m = 26$):**
  - $A = \{4, 5, 7, 10, 11, 12\}$
  - $C = \{1, 2, 3, 6, 8, 9, 13\}$
  - $B = \{0, 2, 3, 11, 12, 14, 17, 18, 19, 20, 21, 22, 23\}$
- **$R_2(K_{4,5}) \ge 45$ ($m = 22$):**
  - $A = \{1, 2, 6, 7, 8, 11\}$
  - $C = \{3, 4, 5, 9, 10\}$
  - $B = \{4, 6, 7, 9, 10, 11, 12, 13, 14, 16, 19\}$
- **$R_2(K_{4,6}) \ge 49$ ($m = 24$):**
  - $A = \{1, 2, 3, 6, 7, 8\}$
  - $C = \{4, 5, 6, 9, 10, 11, 12\}$
  - $B = \{0, 2, 3, 5, 7, 9, 10, 13, 18, 20, 23\}$
- **$R_2(K_{4,7}) \ge 57$ ($m = 28$):**
  - $A = \{1, 6, 7, 9, 10, 11, 12, 14\}$
  - $C = \{2, 3, 4, 5, 7, 8, 13\}$
  - $B = \{0, 2, 3, 4, 6, 11, 12, 15, 21, 22, 23, 24, 27\}$

## Independent Verification

Run the standalone zero-shared-code verifier with Python optimizations enabled (the script contains zero `assert` statements):

```bash
python3 -O VERIFY.py
```

`VERIFY.py` independently checks:
1. SHA-256 integrity of every full adjacency matrix file in `witnesses/`.
2. Exact bit-for-bit agreement between each full adjacency matrix and its reconstruction from `(m, A, C, B)` in `witnesses/records.json`.
3. Symmetry, zero diagonal, and binary edge colors `{0, 1}`.
4. Exhaustive check over all $\binom{N}{s}$ $s$-subsets in both color 0 and color 1 verifying that every $s$-subset has strictly fewer than $t$ common neighbors (hence no monochromatic $K_{s,t}$ exists in either color).

## Reproducing the Search

```bash
clang++ -O3 -std=c++20 -Wall -Wextra -Werror -march=native -pthread src/kblock_circ_kst.cpp -o kblock_circ_kst
./kblock_circ_kst 2 52 3 8 30 out_K3_8_N52.txt 16
```

## AI Disclosure

The C++20 orbit-reduced simulated annealing search, verification scripts, and documentation were developed with AI-assisted coding tools under human direction and oversight. Every mathematical claim rests solely on the explicit finite graph colorings in `witnesses/`, which are independently and exhaustively verified by `VERIFY.py`.

## References

- T. F. Bloom, *Erdos Problem #558*, https://www.erdosproblems.com/558
- S. P. Radziszowski, *Small Ramsey Numbers*, Electronic Journal of Combinatorics, Dynamic Survey DS1.18 (2026), Section 3.3.1(k).
- H. Harborth and S. Krause, *Distance Ramsey Numbers*, Utilitas Mathematica 70 (2006), 197-200.

## License

Released under [CC-BY-4.0](LICENSE). Author: Ricardo Pinho (ORCID: `0009-0006-2744-2599`).
