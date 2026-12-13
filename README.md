# Six Record Quaternary Hermitian Self-Orthogonal Linear Codes Improving Open Dual-Distance & CRSS Stabilizer Bounds (Wave 2)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25142891.svg)](https://doi.org/10.5281/zenodo.25142891)

This release presents **six new explicit $\mathbb{F}_4$-linear Hermitian self-orthogonal codes** $C \subseteq C^{\perp_H}$ over $\mathbb{F}_4 = \mathbb{F}_2[\omega]/(\omega^2 + \omega + 1)$ whose Hermitian dual minimum distances $d(C^{\perp_H})$ strictly improve the open lower bounds recorded in Markus Grassl's online tables (`codetables.de`, accessed 2026-12-13) for the corresponding Calderbank–Rains–Shor–Sloane (CRSS) binary stabilizer parameters $[[n, n - 2m, d(C^{\perp_H})]]_2$.

Extending our previous five-code release (`133-record-hermitian-self-orthogonal-codes-gf4`), this Wave 2 collection introduces **bordered-row quasi-cyclic**, **double-bordered-row bordered quasi-cyclic**, **2-generator bordered-row quasi-cyclic**, and **2-generator $\omega$-quasi-twisted** Hermitian self-orthogonal constructions achieving dual distances up to **$d(C^{\perp_H}) = 8$**. Every code is supplied in both compact algebraic polynomial/border form and full explicit $m \times n$ generator matrix form in [`codes/`](codes/) and [`codes/index.json`](codes/index.json), together with exact complete primal weight enumerators $W_C(x, y)$, exact MacWilliams dual weight enumerators $W_{C^{\perp_H}}(x, y)$, explicit minimum-weight dual witness codewords $v^* \in C^{\perp_H} \setminus C$, a zero-dependency Python verifier ([`verify_hso_codes.py`](verify_hso_codes.py)), and an independent Magma CAS script ([`verify_magma.m`](verify_magma.m)).

## Mathematical Setting

Let $\mathbb{F}_4 = \{0, 1, \omega, \omega^2\}$ with $\omega^2 + \omega + 1 = 0$ and Frobenius conjugation $\bar{x} = x^2$. The Hermitian inner product on $\mathbb{F}_4^n$ is

$$\langle u, v \rangle_H = \sum_{j=0}^{n-1} u_j \bar{v}_j = \sum_{j=0}^{n-1} u_j v_j^2.$$

A linear $[n, m]_4$ code $C$ with full-rank generator matrix $G \in \mathbb{F}_4^{m \times n}$ is **Hermitian self-orthogonal** ($C \subseteq C^{\perp_H}$) if and only if $G G^\dagger = 0_{m \times m}$, where $(G^\dagger)_{j,i} = G_{i,j}^2$. Its Hermitian dual $C^{\perp_H} = \ker(G^{(2)})$ has dimension $n - m$ and minimum distance $d(C^{\perp_H})$.

By Theorem 2 of Calderbank, Rains, Shor, and Sloane (1998), any $\mathbb{F}_4$-linear Hermitian self-orthogonal $[n, m]_4$ code $C$ with $d(C) \ge d(C^{\perp_H}) = d^\perp$ yields a **pure** binary stabilizer code with parameters $[[n, n - 2m, d^\perp]]_2$. Every code below satisfies $d(C) > 2 d(C^{\perp_H})$, so every code is strictly pure ($d(C) > d(C^{\perp_H})$) and every codeword of $C$ has even Hamming weight ($A_{2j+1}(C) = 0$).

## Summary of New Verified Records

All metrics below are generated directly from [`codes/index.json`](codes/index.json) and verified independently by [`verify_hso_codes.py`](verify_hso_codes.py).

| Code ID | Primal HSO $C$ | Hermitian Dual $C^{\perp_H}$ | Dual Kissing $A_{d^\perp}(C^{\perp_H})$ | CRSS Corollary | Live `codetables.de` Prior Bound (Last Mod) | Gain |
|---|---|---|---|---|---|---|
| `hso_45_10_dperp6` | `[45, 10, 18]_4` | `[45, 35, 6]_4` | `6,615` | `[[45, 25, 6]]_2` | `5–7` (`2006-04-03`) | `+1` |
| `hso_49_15_dperp8` | `[49, 15, 18]_4` | `[49, 34, 8]_4` | `2,898` | `[[49, 19, 8]]_2` | `7–11` (`2006-04-03`) | `+1` |
| `hso_76_17_dperp8` | `[76, 17, 30]_4` | `[76, 59, 8]_4` | `7,380` | `[[76, 42, 8]]_2` | `7–11` (`2006-04-03`) | `+1` |
| `hso_77_15_dperp7` | `[77, 15, 36]_4` | `[77, 62, 7]_4` | `5,484` | `[[77, 47, 7]]_2` | `6–10` (`2006-04-03`) | `+1` |
| `hso_79_15_dperp7` | `[79, 15, 38]_4` | `[79, 64, 7]_4` | `5,031` | `[[79, 49, 7]]_2` | `6–10` (`2006-04-03`) | `+1` |
| `hso_81_18_dperp8` | `[81, 18, 34]_4` | `[81, 63, 8]_4` | `3,564` | `[[81, 45, 8]]_2` | `7–12` (`2006-04-03`) | `+1` |

### Notes on Prior Art and Table Entries

- **Baseline source:** Markus Grassl, *Bounds on the minimum distance of linear codes and quantum codes* (`https://www.codetables.de/QECC/`, accessed 2026-12-13). All six entries above carry a `last modified` timestamp of `2006-04-03` (over 20 years unchanged).
- **Distinction from nearby table entries:** On `codetables.de`, nearby parameters such as `[[46, 26, 6]]_2`, `[[50, 20, 8]]_2`, `[[78, 48, 7]]_2` (2024-06-07), `[[80, 50, 7]]_2`, and `[[82, 46, 8]]_2` exist, while the six entries above remain at their 2006 lower bounds because stabilizer shortening $[[n, k, d]]_2 \to [[n-1, k-1, \ge d]]_2$ does not hold unconditionally. Notably, for `[[76, 42, 8]]_2`, even both neighboring diagonal entries `[[75, 41]]_2` and `[[77, 43]]_2` remain at lower bound `7` on `codetables.de`. Every code presented here is strictly $\mathbb{F}_4$-linear and pure.
- **Disjoint from Wave 1:** None of the six parameter sets overlaps with our earlier Wave 1 release (`[[33, 11, 7]]_2`, `[[34, 12, 7]]_2`, `[[36, 18, 6]]_2`, `[[55, 33, 6]]_2`, `[[90, 60, 7]]_2`).
- **No global-optimality claim:** For all six parameter pairs, the newly achieved dual distance strictly improves the best-known lower bound while remaining below the published upper bound (`codetables.de`).

## Explicit Code Specifications

### `hso_45_10_dperp6` — `[45, 10, 18]_4` Hermitian Self-Orthogonal Code (`d(C^{\perp_H}) = 6`)

- **Structure:** 1-generator bordered-row quasi-cyclic (l=5, m0=9, border_rows=1, border_cols=0, twist=1)
- **Hermitian self-orthogonality:** $G G^\dagger = 0_{10 \times 10}$, $\operatorname{rank}_{\mathbb{F}_4}(G) = 10$
- **Primal minimum weight & kissing number:** $d(C) = 18$, $A_{18}(C) = 6$ (all $4^{10}$ codewords have even Hamming weight)
- **Hermitian dual minimum weight & kissing number:** $d(C^{\perp_H}) = 6$, $A_{6}(C^{\perp_H}) = 6,615$ (strictly pure: $d(C) = 18 > 6$)
- **CRSS stabilizer corollary:** pure `[[45, 25, 6]]_2` code (improves `codetables.de` lower bound `5` to `6`; upper bound `7`)
- **Matrix file:** [`codes/hso_45_10_dperp6.txt`](codes/hso_45_10_dperp6.txt)
- **Generator polynomials over $\mathbb{F}_4[x]/(x^{9} - 1)$:**
  - $a_{0}(x) = 1$
  - $a_{1}(x) = w^2*x + w*x^2 + x^3 + w^2*x^4 + w*x^5 + w*x^6 + w^2*x^8$
  - $a_{2}(x) = 1 + w*x^3 + w*x^5 + w*x^7 + x^8$
  - $a_{3}(x) = w^2*x^2 + w^2*x^3 + w^2*x^5 + w^2*x^6 + w*x^7$
  - $a_{4}(x) = w^2*x + w^2*x^3 + w^2*x^4 + w*x^5 + w^2*x^7 + x^8$
  - Constant border row #1 block scalars (each repeated $9$ times): `[0, 0, 0, w, w^2]`
- **Explicit minimum-weight dual codeword** $v^* \in C^{\perp_H} \setminus C$ (weight `6`): `(0: 1), (1: w^2), (2: w^2), (7: w^2), (13: 1), (26: w^2)`

### `hso_49_15_dperp8` — `[49, 15, 18]_4` Hermitian Self-Orthogonal Code (`d(C^{\perp_H}) = 8`)

- **Structure:** 2-generator bordered-row quasi-cyclic (l=7, m0=7, border_rows=1, border_cols=0, twist=1)
- **Hermitian self-orthogonality:** $G G^\dagger = 0_{15 \times 15}$, $\operatorname{rank}_{\mathbb{F}_4}(G) = 15$
- **Primal minimum weight & kissing number:** $d(C) = 18$, $A_{18}(C) = 21$ (all $4^{15}$ codewords have even Hamming weight)
- **Hermitian dual minimum weight & kissing number:** $d(C^{\perp_H}) = 8$, $A_{8}(C^{\perp_H}) = 2,898$ (strictly pure: $d(C) = 18 > 8$)
- **CRSS stabilizer corollary:** pure `[[49, 19, 8]]_2` code (improves `codetables.de` lower bound `7` to `8`; upper bound `11`)
- **Matrix file:** [`codes/hso_49_15_dperp8.txt`](codes/hso_49_15_dperp8.txt)
- **Generator polynomials over $\mathbb{F}_4[x]/(x^{7} - 1)$:**
  - $a_{0}(x) = 1$
  - $a_{1}(x) = 0$
  - $a_{2}(x) = w^2 + w*x + x^2 + w^2*x^3 + x^4 + w*x^5$
  - $a_{3}(x) = 1 + w^2*x + w*x^2 + w*x^3 + w^2*x^4 + w*x^5$
  - $a_{4}(x) = 1 + w^2*x + w*x^2 + w*x^3 + w*x^4 + w^2*x^5 + w*x^6$
  - $a_{5}(x) = w^2 + w*x^2 + x^3 + x^5 + w*x^6$
  - $a_{6}(x) = w + w^2*x + w*x^2 + w^2*x^3 + x^4 + w*x^5 + w^2*x^6$
  - $b_{0}(x) = 0$
  - $b_{1}(x) = 1$
  - $b_{2}(x) = w^2*x + w*x^2 + x^4 + w^2*x^5 + w^2*x^6$
  - $b_{3}(x) = w + w*x + x^2 + x^3 + w*x^4$
  - $b_{4}(x) = w^2 + x + w*x^2 + w^2*x^3$
  - $b_{5}(x) = 1 + x + w*x^2 + w^2*x^3 + w^2*x^5 + w*x^6$
  - $b_{6}(x) = w^2 + w^2*x + w^2*x^2 + w*x^3 + w^2*x^4 + x^5 + w*x^6$
  - Constant border row #1 block scalars (each repeated $7$ times): `[w, 0, w, w^2, w, w^2, 1]`
- **Explicit minimum-weight dual codeword** $v^* \in C^{\perp_H} \setminus C$ (weight `8`): `(0: 1), (1: 1), (2: w^2), (10: w), (17: w^2), (20: 1), (24: w^2), (35: 1)`

### `hso_76_17_dperp8` — `[76, 17, 30]_4` Hermitian Self-Orthogonal Code (`d(C^{\perp_H}) = 8`)

- **Structure:** 1-generator double-bordered-row bordered quasi-cyclic (l=5, m0=15, border_rows=2, border_cols=1, twist=1)
- **Hermitian self-orthogonality:** $G G^\dagger = 0_{17 \times 17}$, $\operatorname{rank}_{\mathbb{F}_4}(G) = 17$
- **Primal minimum weight & kissing number:** $d(C) = 30$, $A_{30}(C) = 3$ (all $4^{17}$ codewords have even Hamming weight)
- **Hermitian dual minimum weight & kissing number:** $d(C^{\perp_H}) = 8$, $A_{8}(C^{\perp_H}) = 7,380$ (strictly pure: $d(C) = 30 > 8$)
- **CRSS stabilizer corollary:** pure `[[76, 42, 8]]_2` code (improves `codetables.de` lower bound `7` to `8`; upper bound `11`)
- **Matrix file:** [`codes/hso_76_17_dperp8.txt`](codes/hso_76_17_dperp8.txt)
- **Generator polynomials over $\mathbb{F}_4[x]/(x^{15} - 1)$:**
  - $a_{0}(x) = 1$
  - $a_{1}(x) = 1 + w^2*x + w*x^2 + x^3 + w*x^4 + w^2*x^6 + x^8 + x^9 + w^2*x^10 + w^2*x^12 + w*x^13 + w^2*x^14$
  - $a_{2}(x) = w + w^2*x^2 + w*x^3 + w*x^4 + x^6 + x^7 + w^2*x^8 + x^10 + x^11 + w^2*x^13$
  - $a_{3}(x) = w + x + w^2*x^2 + w*x^4 + w*x^5 + x^6 + w*x^7 + w*x^8 + w^2*x^10 + w^2*x^11 + x^12 + w*x^13 + w^2*x^14$
  - $a_{4}(x) = 1 + w*x + w^2*x^5 + w*x^6 + w^2*x^7 + x^9 + x^10 + w*x^12 + x^13$
  - Constant border row #1 block scalars (each repeated $15$ times): `[0, w, 1, w, 0]`
  - Constant border row #2 block scalars (each repeated $15$ times): `[0, w, w^2, w^2, w^2]`
  - Border column #1 (col `75`): generator-block scalars `[1]` (each repeated $15$ times), border-row entries `[1, 0]`
- **Explicit minimum-weight dual codeword** $v^* \in C^{\perp_H} \setminus C$ (weight `8`): `(0: 1), (1: 1), (4: 1), (9: 1), (40: w), (43: w), (47: w^2), (59: w^2)`

### `hso_77_15_dperp7` — `[77, 15, 36]_4` Hermitian Self-Orthogonal Code (`d(C^{\perp_H}) = 7`)

- **Structure:** 2-generator bordered-row quasi-cyclic (l=11, m0=7, border_rows=1, border_cols=0, twist=1)
- **Hermitian self-orthogonality:** $G G^\dagger = 0_{15 \times 15}$, $\operatorname{rank}_{\mathbb{F}_4}(G) = 15$
- **Primal minimum weight & kissing number:** $d(C) = 36$, $A_{36}(C) = 210$ (all $4^{15}$ codewords have even Hamming weight)
- **Hermitian dual minimum weight & kissing number:** $d(C^{\perp_H}) = 7$, $A_{7}(C^{\perp_H}) = 5,484$ (strictly pure: $d(C) = 36 > 7$)
- **CRSS stabilizer corollary:** pure `[[77, 47, 7]]_2` code (improves `codetables.de` lower bound `6` to `7`; upper bound `10`)
- **Matrix file:** [`codes/hso_77_15_dperp7.txt`](codes/hso_77_15_dperp7.txt)
- **Generator polynomials over $\mathbb{F}_4[x]/(x^{7} - 1)$:**
  - $a_{0}(x) = 1$
  - $a_{1}(x) = 0$
  - $a_{2}(x) = x + w*x^2 + x^3 + x^4 + w^2*x^5$
  - $a_{3}(x) = w^2 + x^5$
  - $a_{4}(x) = w + w^2*x + w*x^2 + x^3 + w^2*x^5 + x^6$
  - $a_{5}(x) = w + x + w^2*x^3 + w*x^4 + x^5 + x^6$
  - $a_{6}(x) = w^2 + w*x + x^5 + w^2*x^6$
  - $a_{7}(x) = w + w^2*x^2 + w^2*x^3 + w^2*x^4 + w*x^5 + w*x^6$
  - $a_{8}(x) = w^2*x + w*x^4 + w*x^5 + w^2*x^6$
  - $a_{9}(x) = 1 + w^2*x^3 + w^2*x^4 + w^2*x^5 + x^6$
  - $a_{10}(x) = w + w^2*x + w*x^3 + x^4 + w*x^5$
  - $b_{0}(x) = 0$
  - $b_{1}(x) = 1$
  - $b_{2}(x) = w + x + w*x^2 + w^2*x^3 + x^4 + w^2*x^5$
  - $b_{3}(x) = w^2*x + x^2 + x^3 + x^4 + w^2*x^5 + w^2*x^6$
  - $b_{4}(x) = w^2 + x^2 + w*x^3 + x^4 + w*x^6$
  - $b_{5}(x) = w + w^2*x + w*x^2 + w*x^3 + w^2*x^5$
  - $b_{6}(x) = w + x + w*x^2 + w^2*x^3 + w*x^4 + w^2*x^5 + x^6$
  - $b_{7}(x) = w^2 + x + w^2*x^2 + x^4 + w^2*x^6$
  - $b_{8}(x) = 1 + w*x + w*x^3 + x^4 + x^5 + w*x^6$
  - $b_{9}(x) = 1 + x + x^2 + x^3 + x^4 + w^2*x^5 + w*x^6$
  - $b_{10}(x) = w^2 + w*x^2 + x^4 + w^2*x^6$
  - Constant border row #1 block scalars (each repeated $7$ times): `[w^2, 0, 0, w^2, 1, 0, w^2, 0, w, 0, w^2]`
- **Explicit minimum-weight dual codeword** $v^* \in C^{\perp_H} \setminus C$ (weight `7`): `(0: 1), (1: 1), (11: 1), (33: 1), (41: w), (43: w), (45: 1)`

### `hso_79_15_dperp7` — `[79, 15, 38]_4` Hermitian Self-Orthogonal Code (`d(C^{\perp_H}) = 7`)

- **Structure:** 1-generator double-bordered-row bordered quasi-cyclic (l=6, m0=13, border_rows=2, border_cols=1, twist=1)
- **Hermitian self-orthogonality:** $G G^\dagger = 0_{15 \times 15}$, $\operatorname{rank}_{\mathbb{F}_4}(G) = 15$
- **Primal minimum weight & kissing number:** $d(C) = 38$, $A_{38}(C) = 273$ (all $4^{15}$ codewords have even Hamming weight)
- **Hermitian dual minimum weight & kissing number:** $d(C^{\perp_H}) = 7$, $A_{7}(C^{\perp_H}) = 5,031$ (strictly pure: $d(C) = 38 > 7$)
- **CRSS stabilizer corollary:** pure `[[79, 49, 7]]_2` code (improves `codetables.de` lower bound `6` to `7`; upper bound `10`)
- **Matrix file:** [`codes/hso_79_15_dperp7.txt`](codes/hso_79_15_dperp7.txt)
- **Generator polynomials over $\mathbb{F}_4[x]/(x^{13} - 1)$:**
  - $a_{0}(x) = 1$
  - $a_{1}(x) = 1 + w*x + w^2*x^2 + x^5 + w*x^6 + w^2*x^9 + w*x^10 + w^2*x^11 + w*x^12$
  - $a_{2}(x) = w^2 + x + x^3 + w*x^4 + w^2*x^7 + w^2*x^9 + w^2*x^11 + w^2*x^12$
  - $a_{3}(x) = 1 + w*x^2 + w^2*x^3 + w^2*x^4 + w*x^5 + x^6 + x^7 + w^2*x^8 + w*x^9 + w*x^11 + w^2*x^12$
  - $a_{4}(x) = w + w*x + w^2*x^2 + w*x^3 + w^2*x^4 + w^2*x^6 + x^7 + w*x^8 + w^2*x^9 + w^2*x^11 + w*x^12$
  - $a_{5}(x) = x + w^2*x^2 + w*x^3 + x^4 + w*x^5 + x^6 + w^2*x^7 + w^2*x^9 + w^2*x^11 + x^12$
  - Constant border row #1 block scalars (each repeated $13$ times): `[1, 0, 1, 0, w, 0]`
  - Constant border row #2 block scalars (each repeated $13$ times): `[w^2, w^2, 1, w^2, 1, 0]`
  - Border column #1 (col `78`): generator-block scalars `[0]` (each repeated $13$ times), border-row entries `[1, 1]`
- **Explicit minimum-weight dual codeword** $v^* \in C^{\perp_H} \setminus C$ (weight `7`): `(0: 1), (1: 1), (5: w), (36: w^2), (41: 1), (53: w^2), (57: 1)`

### `hso_81_18_dperp8` — `[81, 18, 34]_4` Hermitian Self-Orthogonal Code (`d(C^{\perp_H}) = 8`)

- **Structure:** 2-generator omega-quasi-twisted (l=9, m0=9, border_rows=0, border_cols=0, twist=w)
- **Hermitian self-orthogonality:** $G G^\dagger = 0_{18 \times 18}$, $\operatorname{rank}_{\mathbb{F}_4}(G) = 18$
- **Primal minimum weight & kissing number:** $d(C) = 34$, $A_{34}(C) = 27$ (all $4^{18}$ codewords have even Hamming weight)
- **Hermitian dual minimum weight & kissing number:** $d(C^{\perp_H}) = 8$, $A_{8}(C^{\perp_H}) = 3,564$ (strictly pure: $d(C) = 34 > 8$)
- **CRSS stabilizer corollary:** pure `[[81, 45, 8]]_2` code (improves `codetables.de` lower bound `7` to `8`; upper bound `12`)
- **Matrix file:** [`codes/hso_81_18_dperp8.txt`](codes/hso_81_18_dperp8.txt)
- **Generator polynomials over $\mathbb{F}_4[x]/(x^{9} - w)$:**
  - $a_{0}(x) = 1$
  - $a_{1}(x) = 0$
  - $a_{2}(x) = x + x^2 + x^3 + x^4 + w^2*x^5 + w*x^6 + w*x^7 + w*x^8$
  - $a_{3}(x) = w^2 + w*x + w^2*x^2 + w^2*x^3 + w^2*x^5 + x^6 + x^7 + x^8$
  - $a_{4}(x) = x + w*x^2 + w^2*x^3 + w^2*x^4 + w*x^5 + w*x^6 + w*x^7 + w*x^8$
  - $a_{5}(x) = w + x + w^2*x^3 + x^4 + w*x^5 + x^6 + x^7 + w*x^8$
  - $a_{6}(x) = w*x^2 + w^2*x^3 + w*x^4 + w*x^6 + x^8$
  - $a_{7}(x) = x^2 + w^2*x^3 + x^4 + w*x^5 + x^6 + x^7$
  - $a_{8}(x) = w^2*x + x^2 + w*x^3 + x^4 + x^7 + x^8$
  - $b_{0}(x) = 0$
  - $b_{1}(x) = 1$
  - $b_{2}(x) = w^2*x + w*x^2 + w*x^4 + w^2*x^5 + w*x^6 + w^2*x^7 + w^2*x^8$
  - $b_{3}(x) = w^2 + x + w^2*x^3 + w*x^4 + x^5 + w*x^6 + x^8$
  - $b_{4}(x) = 1 + x + w^2*x^3 + w*x^4 + w^2*x^5 + w*x^6 + x^7$
  - $b_{5}(x) = w + w^2*x + w^2*x^2 + w*x^3 + w*x^4 + w*x^5 + x^6 + x^8$
  - $b_{6}(x) = 1 + w*x + x^2 + x^3 + w^2*x^5 + w*x^6 + w*x^7 + w*x^8$
  - $b_{7}(x) = 1 + w^2*x + w^2*x^3 + w*x^4 + x^5 + w^2*x^7 + w^2*x^8$
  - $b_{8}(x) = w + w^2*x^3 + w*x^4 + w^2*x^5 + w^2*x^8$
- **Explicit minimum-weight dual codeword** $v^* \in C^{\perp_H} \setminus C$ (weight `8`): `(0: 1), (1: 1), (2: w^2), (4: w^2), (25: w^2), (73: w^2), (79: 1), (80: w^2)`

## Independent Verification

### 1. Zero-Dependency Python Verification (~4s)

```bash
python3 verify_hso_codes.py
```

`verify_hso_codes.py` uses only the Python standard library and verifies:
1. Exact agreement between `codes/*.txt` and the compact algebraic specifications in `codes/index.json`.
2. Full row rank $\operatorname{rank}_{\mathbb{F}_4}(G) = m$ and exact Hermitian self-orthogonality $G G^\dagger = 0_{m \times m}$.
3. Direct verification on $G$ that the blockwise constacyclic monomial isometry $\sigma$ preserves $C$ (and $C^{\perp_H}$), followed by an exact parity-check proof that no nonzero vector in $C^{\perp_H} = \ker(G^{(2)})$ has Hamming weight $< d(C^{\perp_H})$.
4. Exact verification of the explicit minimum-weight dual witness $v^* \in C^{\perp_H} \setminus C$ of weight $d(C^{\perp_H})$ (both $G^{(2)} v^* = 0$ and $\operatorname{rank}(G \cup \{v^*\}) = m + 1$).
5. Exact MacWilliams identity verification on the complete primal weight enumerator $W_C(x, y)$ for all six codes (plus live exhaustive enumeration of all $4^{10} = 1{,}048{,}576$ codewords of `hso_45_10_dperp6`).
6. A must-fail mutation control verifying that perturbing a single entry of $G$ violates $G G^\dagger = 0$.

### 2. Independent Magma CAS Verification

```bash
magma verify_magma.m
```

### 3. File Integrity

```bash
sha256sum -c SHA256SUMS
```

## References

1. A. R. Calderbank, E. M. Rains, P. W. Shor, and N. J. A. Sloane, *"Quantum error correction via codes over GF(4)"*, IEEE Transactions on Information Theory, vol. 44, no. 4, pp. 1369–1387, 1998.
2. M. Grassl, *"Bounds on the minimum distance of linear codes and quantum codes"*, Online available at `https://www.codetables.de`, accessed 2026-12-13.
3. E. M. Rains, *"Nonbinary quantum codes"*, IEEE Transactions on Information Theory, vol. 45, no. 6, pp. 1827–1832, 1999.
4. C. Guan, R. Li, L. Lu, and Y. Yao, *"New Binary Quantum Codes Constructed from Quasi-Cyclic Codes"*, International Journal of Theoretical Physics, vol. 61, art. 172, 2022 (`arXiv:2112.07137`).
5. C. Guan, R. Li, L. Lu, Y. Liu, and H. Song, *"On construction of quantum codes with dual-containing quasi-cyclic codes"*, Quantum Information Processing, vol. 21, art. 263, 2022.
6. M. F. Ezerman, M. Grassl, S. Ling, F. Özbudak, and B. Özkaya, *"Characterization of Nearly Self-Orthogonal Quasi-Twisted Codes and Related Quantum Codes"*, `arXiv:2405.15057`, 2024.
7. M. Gao, Y. Sun, T. Yan, and C. Zhao, *"Construction of Self-Orthogonal Quasi-Cyclic Codes and Their Application to Quantum Error-Correcting Codes"*, `arXiv:2507.17319`, 2025.

## License

MIT License — see [`LICENSE`](LICENSE).
