#!/usr/bin/env python3
r"""Independent zero-dependency verifier for the six GF(4)-linear Hermitian
self-orthogonal codes in codes/index.json and codes/*.txt.

Verifies for every code C = [n, m]_4:
  1. Matrix file codes/*.txt matches the exact quasi-cyclic / quasi-twisted /
     bordered-row algebraic specification in codes/index.json.
  2. Exact rank_F4(G) = m (full row rank over GF(4)).
  3. Exact Hermitian self-orthogonality: G * G^dagger = 0_{m x m} over GF(4).
  4. Direct verification of the block constacyclic monomial isometry sigma
     preserving C (and hence C^{perp_H}), followed by an exact parity-check
     proof that no nonzero vector v in C^{perp_H} = ker(G^{(2)}) has Hamming
     weight < d_dual.
  5. Exact verification of the explicit minimum-weight dual witness v* in
     C^{perp_H} \ C with wt(v*) = d_dual (both G^{(2)} v* = 0 and v* not in
     rowspan(G), proving d(C^{perp_H}) = d_dual and d_Q = d_dual).
  6. Exact MacWilliams identity verification on the complete primal weight
     enumerator W_C(x, y): sum A_w = 4^m, all primal weights even (A_{2j+1}=0),
     strict purity d(C) > d(C^{perp_H}), and exact match of A_0^perp..A_10^perp.
  7. Live exhaustive enumeration of all 4^10 = 1,048,576 codewords of
     hso_45_10_dperp6 ([45, 10, 18]_4) to independently confirm W_C(x, y).
  8. Must-fail mutation control: perturbing the last entry of G breaks G*G^dagger = 0.
"""
import json, math, pathlib, time

MUL4 = (
    (0, 0, 0, 0),
    (0, 1, 2, 3),
    (0, 2, 3, 1),
    (0, 3, 1, 2),
)
CONJ4 = (0, 1, 3, 2)
INV4 = (0, 1, 3, 2)


def load_matrix_txt(path: pathlib.Path):
    rows = []
    for line in path.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        rows.append([int(tok) for tok in s.split()])
    return rows


def build_from_algebra(entry):
    alg = entry["algebra"]
    n_gen = alg["n_generators"]
    m0 = alg["m0"]
    l = alg["l"]
    lam = alg["twist"]
    brows = alg["border_rows"]
    bcols = alg["border_cols"]
    n = entry["n"]
    mh = entry["k_hso"]
    assert mh == n_gen * m0 + brows
    assert n == l * m0 + bcols

    G = [[0] * n for _ in range(mh)]
    for g in range(n_gen):
        polys = alg["generator_polys_int"][g]
        for b in range(l):
            cur = list(polys[b])
            for r in range(m0):
                for c in range(m0):
                    G[g * m0 + r][b * m0 + c] = cur[c]
                cur = [MUL4[lam][cur[-1]]] + cur[:-1]

    for br in range(brows):
        bvals = alg["border_row_block_scalars"][br]
        for b in range(l):
            for c in range(m0):
                G[n_gen * m0 + br][b * m0 + c] = bvals[b]

    for bc in range(bcols):
        spec = alg["border_col_specs"][bc]
        col_idx = l * m0 + bc
        for g in range(n_gen):
            val = spec["gen_block_scalars"][g]
            for r in range(m0):
                G[g * m0 + r][col_idx] = val
        for br in range(brows):
            G[n_gen * m0 + br][col_idx] = spec["border_row_scalars"][br]
    return G


def is_hermitian_self_orthogonal(G):
    m = len(G)
    n = len(G[0])
    for i in range(m):
        gi = G[i]
        for j in range(i, m):
            gj = G[j]
            acc = 0
            for c in range(n):
                acc ^= MUL4[gi[c]][CONJ4[gj[c]]]
            if acc != 0:
                return False
    return True


def rank_gf4(rows):
    m = len(rows)
    n = len(rows[0])
    M = [list(row) for row in rows]
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if M[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv_p = INV4[M[r][c]]
        if inv_p != 1:
            M[r] = [MUL4[x][inv_p] for x in M[r]]
        for i in range(m):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [M[i][j] ^ MUL4[f][M[r][j]] for j in range(n)]
        r += 1
        if r == m:
            break
    return r


def verify_monomial_automorphism(G, m0, l, lam):
    """Directly verify that blockwise lambda-constacyclic right shift sigma
    maps every row of G to a scalar multiple of a row of G, hence sigma(C) = C.
    Since lam * conj(lam) = 1, sigma is a Hermitian isometry, so sigma(C^{perp_H}) = C^{perp_H}.
    """
    assert MUL4[lam][CONJ4[lam]] == 1
    n = len(G[0])
    scaled_rows = {tuple(MUL4[s][x] for x in r) for r in G for s in (1, 2, 3)}
    for r in G:
        sr = [0] * n
        for blk in range(l):
            base = blk * m0
            sr[base] = MUL4[lam][r[base + m0 - 1]]
            for j in range(1, m0):
                sr[base + j] = r[base + j - 1]
        for j in range(l * m0, n):
            sr[j] = r[j]
        if tuple(sr) not in scaled_rows:
            return False
    return True


def prove_dual_distance_ge(G, m0, l, bcols, lam, d_target):
    """Exact parity-check proof that d(ker(G^{(2)})) >= d_target for d_target in {6, 7, 8}."""
    assert verify_monomial_automorphism(G, m0, l, lam), "Monomial automorphism check failed"
    assert bcols < 5
    m = len(G)
    n = len(G[0])
    cols = []
    for c in range(n):
        v = 0
        for r in range(m):
            v |= (CONJ4[G[r][c]] << (2 * r))
        cols.append(v)

    def scale(vec, sc):
        out = 0
        for r in range(m):
            x = (vec >> (2 * r)) & 3
            if x:
                out |= (MUL4[x][sc] << (2 * r))
        return out

    C1 = cols
    C2 = [scale(v, 2) for v in cols]
    C3 = [scale(v, 3) for v in cols]
    C = (None, C1, C2, C3)

    # Weight <= 4 (completely unsymmetrized)
    T2 = set()
    for i in range(n):
        if C1[i] == 0:
            return False
        for sc in (1, 2, 3):
            v = C[sc][i]
            if v in T2:
                return False
            T2.add(v)
    for i in range(n):
        for j in range(i + 1, n):
            for s1 in (1, 2, 3):
                v1 = C[s1][i]
                for s2 in (1, 2, 3):
                    v = v1 ^ C[s2][j]
                    if v == 0 or v in T2:
                        return False
                    T2.add(v)
    if d_target <= 5:
        return True

    # Weight == 5 (by verified isometry sigma, smallest support index shifts to b0*m0 with coeff 1)
    for b0 in range(l):
        i = b0 * m0
        vi = C1[i]
        for j in range(i + 1, n):
            for sj in (1, 2, 3):
                vij = vi ^ C[sj][j]
                for k in range(j + 1, n):
                    if (vij ^ C1[k]) in T2 or (vij ^ C2[k]) in T2 or (vij ^ C3[k]) in T2:
                        return False
    if d_target <= 6:
        return True

    # Weight == 6 (anchored 3-tuples L3 vs all 3-tuples)
    L3 = {}
    for b0 in range(l):
        i = b0 * m0
        bit = 1 << b0
        vi = C1[i]
        for j in range(i + 1, n):
            for sj in (1, 2, 3):
                vij = vi ^ C[sj][j]
                for k in range(j + 1, n):
                    for ck in (C1[k], C2[k], C3[k]):
                        v = vij ^ ck
                        L3[v] = L3.get(v, 0) | bit

    L3_get = L3.get
    for a in range(1, n):
        num_b0 = min(l, (a + m0 - 1) // m0)
        vmask = (1 << num_b0) - 1
        for sa in (1, 2, 3):
            va = C[sa][a]
            for bi in range(a + 1, n):
                for sb in (1, 2, 3):
                    vab = va ^ C[sb][bi]
                    for ci in range(bi + 1, n):
                        if ((L3_get(vab ^ C1[ci], 0) & vmask) or
                            (L3_get(vab ^ C2[ci], 0) & vmask) or
                            (L3_get(vab ^ C3[ci], 0) & vmask)):
                            return False
    if d_target <= 7:
        return True

    # Weight == 7: exact 4+3 split (i = b0*m0 < j < k < p < a < b < c)
    # T3 maps each 3-tuple syndrome to the maximum leading index a >= 4
    T3 = {}
    for a in range(4, n - 2):
        for sa in (1, 2, 3):
            va = C[sa][a]
            for bi in range(a + 1, n - 1):
                for sb in (1, 2, 3):
                    vab = va ^ C[sb][bi]
                    for ci in range(bi + 1, n):
                        T3[vab ^ C1[ci]] = a
                        T3[vab ^ C2[ci]] = a
                        T3[vab ^ C3[ci]] = a

    T3_get = T3.get
    for b0 in range(l):
        i = b0 * m0
        vi = C1[i]
        for j in range(i + 1, n - 5):
            for sj in (1, 2, 3):
                vij = vi ^ C[sj][j]
                for k in range(j + 1, n - 4):
                    for sk in (1, 2, 3):
                        vijk = vij ^ C[sk][k]
                        for p in range(k + 1, n - 3):
                            if (T3_get(vijk ^ C1[p], 0) > p or
                                T3_get(vijk ^ C2[p], 0) > p or
                                T3_get(vijk ^ C3[p], 0) > p):
                                return False
    return True


def krawtchouk(j, i, n):
    s = 0
    for r in range(min(j, i) + 1):
        if j - r <= n - i:
            term = math.comb(i, r) * math.comb(n - i, j - r) * (3 ** (j - r))
            s += -term if (r & 1) else term
    return s


def exhaustive_we_small(G):
    """Exact Gray-code enumeration of all 4^m codewords."""
    m = len(G)
    n = len(G[0])
    bit_lo = [0] * (2 * m)
    bit_hi = [0] * (2 * m)
    for r in range(m):
        for sc_idx, sc in enumerate((1, 2)):
            lo = hi = 0
            for c in range(n):
                val = MUL4[G[r][c]][sc]
                if val & 1:
                    lo |= (1 << c)
                if val & 2:
                    hi |= (1 << c)
            bit_lo[2 * r + sc_idx] = lo
            bit_hi[2 * r + sc_idx] = hi
    counts = {}
    cur_lo = cur_hi = 0
    counts[0] = 1
    total = 1 << (2 * m)
    for step in range(1, total):
        lsb = (step & -step).bit_length() - 1
        cur_lo ^= bit_lo[lsb]
        cur_hi ^= bit_hi[lsb]
        w = (cur_lo | cur_hi).bit_count()
        counts[w] = counts.get(w, 0) + 1
    return counts


def main():
    t0 = time.time()
    root = pathlib.Path(__file__).resolve().parent
    idx = json.loads((root / "codes" / "index.json").read_text())
    codes = idx["codes"]
    assert len(codes) == 6, f"Expected 6 codes, got {len(codes)}"

    for entry in codes:
        cid = entry["id"]
        n = entry["n"]
        m = entry["k_hso"]
        d_dual = entry["d_dual"]
        d_primal = entry["d_primal"]
        alg = entry["algebra"]

        G_txt = load_matrix_txt(root / entry["file"])
        G_alg = build_from_algebra(entry)
        assert G_txt == G_alg, f"{cid}: matrix file disagrees with algebraic specification"
        assert len(G_txt) == m and all(len(row) == n for row in G_txt)
        assert rank_gf4(G_txt) == m, f"{cid}: rank != {m}"
        assert is_hermitian_self_orthogonal(G_txt), f"{cid}: G * G^dagger != 0"

        # Exact parity-check proof of d(C^{perp_H}) >= d_dual
        assert prove_dual_distance_ge(
            G_txt, alg["m0"], alg["l"], alg["border_cols"], alg["twist"], d_dual
        ), f"{cid}: failed d_dual >= {d_dual}"

        # Explicit witness v* in C^{perp_H} \ C of exact weight d_dual
        supp = entry["dual_witness_support"]
        assert len(supp) == d_dual, f"{cid}: witness weight != {d_dual}"
        v_star = [0] * n
        for pos, val in supp:
            assert 0 <= pos < n and val in (1, 2, 3) and v_star[pos] == 0
            v_star[pos] = val
        for r in range(m):
            acc = 0
            for pos, val in supp:
                acc ^= MUL4[CONJ4[G_txt[r][pos]]][val]
            assert acc == 0, f"{cid}: witness not orthogonal to row {r}"
        assert rank_gf4(G_txt + [v_star]) == m + 1, f"{cid}: witness lies in C!"

        # Exact MacWilliams identity verification on complete primal weight enumerator
        we = {int(k): int(v) for k, v in entry["primal_weight_enumerator"].items()}
        assert sum(we.values()) == 4 ** m, f"{cid}: sum(A_w) != 4^{m}"
        assert all(w % 2 == 0 for w in we), f"{cid}: odd weight in Hermitian SO code"
        assert min(w for w in we if w > 0) == d_primal
        assert we[d_primal] == entry["A_d_primal"]
        assert d_primal > d_dual
        for j in range(11):
            num = sum(cnt * krawtchouk(j, w, n) for w, cnt in we.items())
            assert num % (4 ** m) == 0
            aj_dual = num // (4 ** m)
            assert aj_dual == entry["dual_low_weights"][str(j)], f"{cid}: MacWilliams mismatch at j={j}"
            if 1 <= j < d_dual:
                assert aj_dual == 0
        assert entry["dual_low_weights"][str(d_dual)] == entry["A_d_dual"] > 0

        # Live exhaustive enumeration for m == 10 (4^10 = 1,048,576 codewords)
        if m == 10:
            live_we = exhaustive_we_small(G_txt)
            assert live_we == we, f"{cid}: live exhaustive weight enumerator mismatch"

        print(
            f"[PASS] {cid:19s} | HSO [{n:2d},{m:2d},{d_primal:2d}]_4 "
            f"| d_dual={d_dual} (A_{d_dual}^perp={entry['A_d_dual']:,}) "
            f"| CRSS [[{n:2d},{entry['k_crss']:2d},{d_dual}]]_2 "
            f"(prior {entry['prior_codetables_lb']}-{entry['prior_codetables_ub']})"
        )

    # Must-fail mutation control: perturb last entry of last code's generator matrix
    G_mut = load_matrix_txt(root / codes[-1]["file"])
    G_mut[-1][-1] ^= 1
    assert not is_hermitian_self_orthogonal(G_mut), "MUTATION CONTROL FAILED"
    print(f"[PASS] Must-fail mutation control rejected single-entry perturbation of {codes[-1]['id']} (G*G^dagger != 0)")
    print(f"ALL {len(codes)} HERMITIAN SELF-ORTHOGONAL CODES VERIFIED IN {time.time() - t0:.2f}s.")


if __name__ == "__main__":
    main()
