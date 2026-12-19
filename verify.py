#!/usr/bin/env python3
"""Exact self-contained certificate verifier for PC-259.

Verifies:
1. The (108, 10; 1)-difference matrix D over GF(4)^+ x GF(27)^+ (isomorphic to
   Z_2^2 x Z_3^3) from Abel, Janiszczak, and Staszewski, Des. Codes Cryptogr.
   93(9), 3565-3573 (2025), doi:10.1007/s10623-025-01629-5 (arXiv:2412.00480v1).
2. Paley Type I real Hadamard matrix H_108 (q = 107 prime, 107 = 3 mod 4),
   checked exactly over Z: H_108 H_108^T = H_108^T H_108 = 108 I_108.
3. Exhaustive exact integer verification of ALL 45 * 5832^2 = 1,530,550,080
   cross-basis squared overlaps for {I_5832, A_1, ..., A_10} in C^5832,
   plus exact Z[omega] character orthogonality of F_G (G = Z_2 x Z_3^3).
4. Direct full 5832-term inner-product verification (without Theorem 1 shortcut)
   in exact Z[i, omega] AND independent 256-bit flint.acb ball arithmetic.
5. Exact cyclotomic verification of Theorem 1 for r = 1 (Z_2, d=2),
   r = 2 (Z_4 x Z_2, d=32, zeta_8), and r = 3 (Z_8, d=32, zeta_16).
6. Exhaustive non-extendibility diagnostic for a (108, 11; 1)-DM extension of
   the AJS matrix within the <V, W>-orbit ansatz with w_11 = x * v_11.
7. Exact factorization/comparison bounds for d = 5832 and d = 8 * 3^n
   (n = 6 and n >= 9), plus explicit caveats for n = 7, 8 and m = 23.
8. Mutation self-tests confirming every verifier rejects corrupted inputs.
"""

from decimal import Decimal, ROUND_CEILING, localcontext
import hashlib
import json
import math
import os

import numpy as np
from flint import acb, arb, ctx


# ---------- formatting helper ----------
def fmt_ceil(val_arb, digits=6):
    """Return a certified decimal upper bound string using ROUND_CEILING."""
    if not isinstance(val_arb, arb):
        raise TypeError("fmt_ceil expects flint.arb")
    u = val_arb.upper()
    if u == 0:
        return "0"
    m_f, e_f = u.man_exp()
    m = int(m_f)
    e = int(e_f)
    if m < 0:
        raise ValueError("fmt_ceil expects nonnegative arb upper bound")
    with localcontext() as lc:
        lc.prec = max(100, abs(e) + 100)
        lc.rounding = ROUND_CEILING
        if e >= 0:
            d = Decimal(m) * (Decimal(2) ** e)
        else:
            # 2^e = 5^(-e) * 10^e, exact in decimal!
            d = (Decimal(m) * (Decimal(5) ** (-e))).scaleb(e)
        if d < Decimal("1e-6"):
            exp = d.adjusted()
            scaled = d.scaleb(-exp).quantize(Decimal(10) ** (-digits), rounding=ROUND_CEILING)
            if scaled >= Decimal(10):
                scaled = (scaled / Decimal(10)).quantize(Decimal(10) ** (-digits), rounding=ROUND_CEILING)
                exp += 1
            return f"{scaled}e{exp}"
        return str(d.quantize(Decimal(10) ** (-digits), rounding=ROUND_CEILING))


# ---------- exact arithmetic in Z[i, omega] ----------
# Basis (1, i, omega, i*omega), i^2 = -1, omega^2 = -1 - omega
def ziw_mul(a, b):
    a0, a1, a2, a3 = a
    b0, b1, b2, b3 = b
    # (a0 + a1 i) + (a2 + a3 i) w
    # w^2 = -1 - w
    c00 = a0 * b0 - a1 * b1
    c01 = a0 * b1 + a1 * b0
    c10 = a0 * b2 - a1 * b3 + a2 * b0 - a3 * b1
    c11 = a0 * b3 + a1 * b2 + a2 * b1 + a3 * b0
    c20 = a2 * b2 - a3 * b3
    c21 = a2 * b3 + a3 * b2
    return (c00 - c20, c01 - c21, c10 - c20, c11 - c21)


def ziw_conj(a):
    # conj(i) = -i, conj(w) = w^2 = -1 - w, conj(i w) = -i(-1-w) = i + i w
    a0, a1, a2, a3 = a
    return (a0 - a2, -a1 + a3, -a2, a3)


def ziw_add(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3])


def ziw_norm2(a):
    p = ziw_mul(ziw_conj(a), a)
    assert p[1] == 0 and p[2] == 0 and p[3] == 0
    return p[0]


def ziw_phase(e_i, e_w):
    """Exact representation of i^{e_i} * omega^{e_w} in Z[i, omega]."""
    i_tab = [(1, 0, 0, 0), (0, 1, 0, 0), (-1, 0, 0, 0), (0, -1, 0, 0)]
    w_tab = [(1, 0, 0, 0), (0, 0, 1, 0), (-1, 0, -1, 0)]
    return ziw_mul(i_tab[e_i % 4], w_tab[e_w % 3])


def ziw_vec_inner(u, v):
    """Exact <u|v> = sum_k conj(u_k) * v_k in Z[i, omega]."""
    s0 = s1 = s2 = s3 = 0
    for uk, vk in zip(u, v):
        c = ziw_mul(ziw_conj(uk), vk)
        s0 += c[0]
        s1 += c[1]
        s2 += c[2]
        s3 += c[3]
    return (s0, s1, s2, s3)


# ---------- exact arithmetic in Z[zeta_{2m}] where zeta_{2m}^m = -1 ----------
def cyc_mul(a, b, m):
    r = [0] * (2 * m)
    for i in range(m):
        ai = a[i]
        if ai == 0:
            continue
        for j in range(m):
            r[i + j] += ai * b[j]
    out = [0] * m
    for k in range(m):
        out[k] = r[k] - r[k + m]
    return tuple(out)


def cyc_conj(a, m):
    # conj(zeta^k) = zeta^{-k} = -zeta^{m-k} for k > 0
    out = [0] * m
    out[0] = a[0]
    for k in range(1, m):
        out[m - k] = -a[k]
    return tuple(out)


def cyc_add(a, b, m):
    return tuple(a[k] + b[k] for k in range(m))


def cyc_phase(exp, m):
    exp %= (2 * m)
    out = [0] * m
    if exp < m:
        out[exp] = 1
    else:
        out[exp - m] = -1
    return tuple(out)


def cyc_norm2(a, m):
    p = cyc_mul(cyc_conj(a, m), a, m)
    assert all(p[k] == 0 for k in range(1, m))
    return p[0]


# ---------- GF(4) and GF(27) ----------
def gf27_add(p, q):
    return ((p[0] + q[0]) % 3, (p[1] + q[1]) % 3, (p[2] + q[2]) % 3)


def gf27_sub(p, q):
    return ((p[0] - q[0]) % 3, (p[1] - q[1]) % 3, (p[2] - q[2]) % 3)


def gf27_mul_x(p):
    # x^3 = x + 2 over GF(3)
    c0, c1, c2 = p
    return ((2 * c2) % 3, (c0 + c2) % 3, c1)


def gf27_mul(a, b):
    r = [0] * 5
    for i in range(3):
        for j in range(3):
            r[i + j] += a[i] * b[j]
    return ((r[0] + 2 * r[3]) % 3, (r[1] + r[3] + 2 * r[4]) % 3, (r[2] + r[4]) % 3)


def gf27_inv(a):
    assert a != (0, 0, 0)
    res = (1, 0, 0)
    cur = a
    e = 25
    while e:
        if e & 1:
            res = gf27_mul(res, cur)
        cur = gf27_mul(cur, cur)
        e >>= 1
    assert gf27_mul(a, res) == (1, 0, 0)
    return res


def check_dm_matrix(D):
    """Verify D (10 x 108 over Z_2^2 x Z_3^3) is an exact (108, 10; 1)-DM."""
    k = len(D)
    h = len(D[0])
    assert k == 10 and h == 108
    bad_pairs = 0
    for r1 in range(k):
        for r2 in range(r1 + 1, k):
            seen = set()
            for c in range(h):
                u = D[r1][c]
                v = D[r2][c]
                diff = (v[0] ^ u[0], v[1] ^ u[1], (v[2] - u[2]) % 3, (v[3] - u[3]) % 3, (v[4] - u[4]) % 3)
                seen.add(diff)
            if len(seen) != h:
                bad_pairs += 1
    return bad_pairs


def is_prime(n):
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1
    return True


def factorize(n):
    fs = {}
    d = 2
    m = n
    while d * d <= m:
        while m % d == 0:
            fs[d] = fs.get(d, 0) + 1
            m //= d
        d += 1
    if m > 1:
        fs[m] = fs.get(m, 0) + 1
    return fs


def tensor_bound_T(n):
    if n <= 1:
        raise ValueError("n must be >= 2")
    fs = factorize(n)
    return min(p ** e for p, e in fs.items()) + 1


def is_prime_power(n):
    return n >= 2 and len(factorize(n)) == 1


def check_hadamard(H, h):
    if H.shape != (h, h):
        return False
    if not np.all((H == 1) | (H == -1)):
        return False
    target = h * np.eye(h, dtype=np.int64)
    return bool(np.array_equal(H @ H.T, target) and np.array_equal(H.T @ H, target))


def build_paley_type1(q):
    assert is_prime(q) and q % 4 == 3
    leg = np.zeros(q, dtype=np.int64)
    for a in range(1, q):
        v = pow(a, (q - 1) // 2, q)
        leg[a] = 1 if v == 1 else -1
    # Verify quadratic-residue count and oddness
    assert int(np.sum(leg)) == 0
    assert all(leg[q - a] == -leg[a] for a in range(1, q))
    H = np.ones((q + 1, q + 1), dtype=np.int64)
    for i in range(q):
        for j in range(q):
            H[i + 1, j + 1] = -1 if i == j else leg[(j - i) % q]
    return H


def check_reduced_d5832(D, H):
    """Exact integer check of all 45 * 5832^2 overlaps via Theorem 1."""
    k = len(D)
    h = H.shape[0]
    assert k == 10 and h == 108
    # Precompute outer products? Compute per (c0, c1) pair directly in int64.
    # For each of 45 pairs (a, b) and each of 54 gamma in G = Z_2 x Z_3^3:
    # verify exactly 2 columns c0, c1 with opposite e1 parity, and exact |H_{c0,j}H_{c0,j'} + i*s*H_{c1,j}H_{c1,j'}|^2 == 2.
    # Also verify exact algebraic sign rule for all 4 cases of (e1_a, e1_b).
    pair_count = 0
    gamma_count = 0
    entry_count = 0
    for a in range(k):
        for b in range(a + 1, k):
            pair_count += 1
            buckets = {}
            for c in range(h):
                ua = D[a][c]
                ub = D[b][c]
                gamma = (ub[1] ^ ua[1], (ub[2] - ua[2]) % 3, (ub[3] - ua[3]) % 3, (ub[4] - ua[4]) % 3)
                de1_mod2 = ub[0] ^ ua[0]
                buckets.setdefault(gamma, []).append((c, de1_mod2, ua[0], ub[0]))
            if len(buckets) != 54:
                return False, 0
            for gamma, items in buckets.items():
                if len(items) != 2:
                    return False, 0
                items.sort(key=lambda t: t[1])
                c0, p0, ea0, eb0 = items[0]
                c1, p1, ea1, eb1 = items[1]
                if p0 != 0 or p1 != 1:
                    return False, 0
                # Exact phase ratio in Z[i]: conj(i^{ea}) * i^{eb}
                z0 = ziw_phase(eb0 - ea0, 0)
                z1 = ziw_phase(eb1 - ea1, 0)
                assert z0 == (1, 0, 0, 0)
                assert z1 in ((0, 1, 0, 0), (0, -1, 0, 0))
                s1 = z1[1]  # +1 or -1
                if s1 != (1 if ea1 == 0 else -1):
                    return False, 0
                re_part = np.outer(H[c0], H[c0])
                im_part = s1 * np.outer(H[c1], H[c1])
                mod2 = re_part * re_part + im_part * im_part
                if not np.all(mod2 == 2):
                    return False, 0
                gamma_count += 1
                entry_count += mod2.size
    assert pair_count == 45
    assert gamma_count == 45 * 54
    assert entry_count == 45 * 54 * 108 * 108
    return True, entry_count


def basis_vec_ziw(D, H, a, j, alpha):
    """Materialize unscaled vector v = sqrt(5832) * A_a |j, alpha> in exact Z[i, omega].
    Index order: (c, y0, y1, y2, y3) for c in 0..107, y0 in Z_2, y1..y3 in Z_3.
    """
    a0, a1, a2, a3 = alpha
    vec = []
    for c in range(108):
        e1, e2, t1, t2, t3 = D[a][c]
        hc = int(H[c, j])
        for y0 in range(2):
            e_i = (e1 + 2 * ((e2 + a0) * y0)) % 4
            for y1 in range(3):
                for y2 in range(3):
                    for y3 in range(3):
                        e_w = ((t1 + a1) * y1 + (t2 + a2) * y2 + (t3 + a3) * y3) % 3
                        ph = ziw_phase(e_i, e_w)
                        if hc == -1:
                            ph = (-ph[0], -ph[1], -ph[2], -ph[3])
                        vec.append(ph)
    return vec


def check_G_orthogonality():
    """Exact Z[omega] check of F_G^H F_G = 54 I_54 for G = Z_2 x Z_3^3."""
    G_el = [(y0, y1, y2, y3) for y0 in range(2) for y1 in range(3) for y2 in range(3) for y3 in range(3)]
    assert len(G_el) == 54
    for a in G_el:
        for b in G_el:
            s0 = s1 = s2 = s3 = 0
            for y in G_el:
                e_i = 2 * ((b[0] - a[0]) * y[0])
                e_w = (b[1] - a[1]) * y[1] + (b[2] - a[2]) * y[2] + (b[3] - a[3]) * y[3]
                ph = ziw_phase(e_i, e_w)
                s0 += ph[0]
                s1 += ph[1]
                s2 += ph[2]
                s3 += ph[3]
            expected = (54, 0, 0, 0) if a == b else (0, 0, 0, 0)
            assert (s0, s1, s2, s3) == expected
    return len(G_el) * len(G_el)


def check_theorem1_small_cyclotomic():
    """Exact cyclotomic checks of Theorem 1 for r = 1 (d=2), r = 2 (d=32), r = 3 (d=32)."""
    results = {}

    # Case r = 1: A = Z_2, h = 2, g = 1, d = 2, k = 2 -> 3 MUBs in C^2
    # H_2 = [[1, 1], [1, -1]], D = [[0, 0], [0, 1]]
    H2 = [[1, 1], [1, -1]]
    D2 = [[0, 0], [0, 1]]
    m = 2  # Z[zeta_4] = Z[i]
    bases = []
    # I_2
    B0 = [[cyc_phase(0, m) if r == c else (0, 0) for r in range(2)] for c in range(2)]
    bases.append(B0)
    for a in range(2):
        B = []
        for j in range(2):
            col = [cyc_phase(D2[a][c] + (0 if H2[c][j] == 1 else m), m) for c in range(2)]
            B.append(col)
        bases.append(B)
    for bi in range(3):
        for j in range(2):
            for jp in range(2):
                ip = (0, 0)
                for r in range(2):
                    ip = cyc_add(ip, cyc_mul(cyc_conj(bases[bi][j][r], m), bases[bi][jp][r], m), m)
                norm_target = 1 if bi == 0 else 2
                exp = (norm_target, 0) if j == jp else (0, 0)
                assert ip == exp
    for bi in range(3):
        for bj in range(bi + 1, 3):
            target = 1 if bi == 0 else 2  # I_2 unscaled (1), A_a scaled by sqrt(2)
            for j in range(2):
                for jp in range(2):
                    ip = (0, 0)
                    for r in range(2):
                        ip = cyc_add(ip, cyc_mul(cyc_conj(bases[bi][j][r], m), bases[bj][jp][r], m), m)
                    assert cyc_norm2(ip, m) == target
    results["r1_Z2_d2_3MUBs"] = "EXACT_PASS"

    # Case r = 2: A = Z_4 x Z_2, h = 8, g = 4, d = 32, k = 3 -> 4 MUBs in C^32 (zeta_8, m = 4)
    H8 = [[1]]
    for _ in range(3):
        H8 = [row + row for row in H8] + [row + [-x for x in row] for row in H8]
    A_el = [(a, b) for a in range(4) for b in range(2)]
    row2 = [(0, 0), (1, 0), (0, 1), (3, 0), (2, 1), (3, 1), (2, 0), (1, 1)]
    D_r2 = [[(0, 0)] * 8, A_el, row2]
    # Verify (Z_4 x Z_2, 3; 1)-DM
    for r1 in range(3):
        for r2 in range(r1 + 1, 3):
            diffs = {((D_r2[r2][c][0] - D_r2[r1][c][0]) % 4, (D_r2[r2][c][1] - D_r2[r1][c][1]) % 2) for c in range(8)}
            assert len(diffs) == 8
    m = 4  # Z[zeta_8], zeta_8^4 = -1, i = zeta_8^2, -1 = zeta_8^4
    G_idx = [(y0, y1) for y0 in range(2) for y1 in range(2)]
    bases_r2 = []
    # I_32
    B0 = [[cyc_phase(0, m) if r == c else (0,) * m for r in range(32)] for c in range(32)]
    bases_r2.append(B0)
    for a in range(3):
        B = []
        for j in range(8):
            for a0, a1 in G_idx:
                col = []
                for c in range(8):
                    e, x = D_r2[a][c]
                    eb = e % 2
                    sgn = 0 if H8[c][j] == 1 else 4  # zeta_8^4 = -1
                    for y0, y1 in G_idx:
                        # chi = (-1)^{(eb+a0)*y0 + (x+a1)*y1} = zeta_8^{4 * (...)}
                        p = (e + sgn + 4 * ((eb + a0) * y0 + (x + a1) * y1)) % 8
                        col.append(cyc_phase(p, m))
                B.append(col)
        bases_r2.append(B)
    for bi in range(4):
        norm_target = 1 if bi == 0 else 32
        for u in range(32):
            for v in range(32):
                ip = (0,) * m
                for r in range(32):
                    ip = cyc_add(ip, cyc_mul(cyc_conj(bases_r2[bi][u][r], m), bases_r2[bi][v][r], m), m)
                exp = (norm_target, 0, 0, 0) if u == v else (0, 0, 0, 0)
                assert ip == exp
    pair_entries_r2 = 0
    for bi in range(4):
        for bj in range(bi + 1, 4):
            target = 1 if bi == 0 else 32  # I_32 unscaled (1), A_a scaled by sqrt(32)
            for u in range(32):
                for v in range(32):
                    ip = (0,) * m
                    for r in range(32):
                        ip = cyc_add(ip, cyc_mul(cyc_conj(bases_r2[bi][u][r], m), bases_r2[bj][v][r], m), m)
                    assert cyc_norm2(ip, m) == target
                    pair_entries_r2 += 1
    assert pair_entries_r2 == 6 * 32 * 32
    results["r2_Z4xZ2_d32_4MUBs_entries"] = pair_entries_r2

    # Case r = 3: A = Z_8, h = 8, g = 4, d = 32, k = 2 -> 3 MUBs in C^32 (zeta_16, m = 8)
    D_r3 = [[0] * 8, list(range(8))]
    for c_set in [{(D_r3[1][c] - D_r3[0][c]) % 8 for c in range(8)}]:
        assert len(c_set) == 8
    m = 8  # Z[zeta_16], zeta_16^8 = -1, chi_alpha(y) = exp(2 pi i alpha y / 4) = zeta_16^{4 alpha y}
    bases_r3 = []
    B0 = [[cyc_phase(0, m) if r == c else (0,) * m for r in range(32)] for c in range(32)]
    bases_r3.append(B0)
    for a in range(2):
        B = []
        for j in range(8):
            for alpha in range(4):
                col = []
                for c in range(8):
                    e = D_r3[a][c]
                    eb = e % 4
                    sgn = 0 if H8[c][j] == 1 else 8
                    for y in range(4):
                        p = (e + sgn + 4 * ((eb + alpha) * y)) % 16
                        col.append(cyc_phase(p, m))
                B.append(col)
        bases_r3.append(B)
    for bi in range(3):
        norm_target = 1 if bi == 0 else 32
        for u in range(32):
            for v in range(32):
                ip = (0,) * m
                for r in range(32):
                    ip = cyc_add(ip, cyc_mul(cyc_conj(bases_r3[bi][u][r], m), bases_r3[bi][v][r], m), m)
                exp = (norm_target,) + (0,) * 7 if u == v else (0,) * 8
                assert ip == exp
    pair_entries_r3 = 0
    for bi in range(3):
        for bj in range(bi + 1, 3):
            target = 1 if bi == 0 else 32  # I_32 unscaled (1), A_a scaled by sqrt(32)
            for u in range(32):
                for v in range(32):
                    ip = (0,) * m
                    for r in range(32):
                        ip = cyc_add(ip, cyc_mul(cyc_conj(bases_r3[bi][u][r], m), bases_r3[bj][v][r], m), m)
                    assert cyc_norm2(ip, m) == target
                    pair_entries_r3 += 1
    assert pair_entries_r3 == 3 * 32 * 32
    results["r3_Z8_d32_3MUBs_entries"] = pair_entries_r3
    return results


def check_non_extendibility_orbit(F_cols, v_list):
    """Prove no (108, 11; 1)-DM extends AJS via <V, W> orbit with w_11 = x * v_11."""
    G4 = [[F_cols[r][c][0] * 2 + F_cols[r][c][1] for c in range(12)] for r in range(10)]
    G27 = [[tuple(F_cols[r][c][2:]) for c in range(12)] for r in range(10)]

    # Step 1: enumerate ALL length-12 GF(4) vectors with entry 0 = 0 (WLOG by constant shift)
    # whose difference with each of the 10 rows hits every element of GF(4) exactly 3 times.
    # (No balance constraint is imposed on row 11 itself, only on row 11 minus rows 0..9.)
    cnt_diff = [[0] * 4 for _ in range(10)]
    for r in range(10):
        cnt_diff[r][G4[r][0]] += 1
    cur = [0] * 12
    g4_sols = []

    def bt_g4(c):
        if c == 12:
            g4_sols.append(tuple(cur))
            return
        for val in range(4):
            ok = True
            for r in range(10):
                if cnt_diff[r][val ^ G4[r][c]] == 3:
                    ok = False
                    break
            if not ok:
                continue
            for r in range(10):
                cnt_diff[r][val ^ G4[r][c]] += 1
            cur[c] = val
            bt_g4(c + 1)
            for r in range(10):
                cnt_diff[r][val ^ G4[r][c]] -= 1

    bt_g4(1)
    assert len(g4_sols) == 2

    # Step 2: check all 17 v_11 not in v_list (note v_11 in v_list gives <= 12 differences vs that row).
    all_el = [(a, b, c) for a in range(3) for b in range(3) for c in range(3)]
    el2id = {u: i for i, u in enumerate(all_el)}
    v_set = set(v_list)
    assert len(v_set) == 10
    cands = [u for u in all_el if u not in v_set]
    assert len(cands) == 17

    ext_found = 0
    pairs_tested = 0
    for g4_ext in g4_sols:
        for v11 in cands:
            pairs_tested += 1
            # Linear functional L_r(u) = (inv(v11 - v_r) * u)[2] kills span{v11 - v_r, x(v11 - v_r)}.
            L = []
            for r in range(10):
                dv = gf27_sub(v11, v_list[r])
                iv = gf27_inv(dv)
                xdv = gf27_mul_x(dv)
                assert gf27_mul(iv, dv)[2] == 0
                assert gf27_mul(iv, xdv)[2] == 0
                L_r = [gf27_mul(iv, u)[2] for u in all_el]
                assert sum(1 for x in L_r if x == 0) == 9
                L.append(L_r)
            col_groups = [[] for _ in range(12)]
            grp_cols = {}
            masks = {}
            for r in range(10):
                for c in range(12):
                    g = g4_ext[c] ^ G4[r][c]
                    grp_cols.setdefault((r, g), []).append(c)
                    base = L[r][el2id[G27[r][c]]]
                    col_groups[c].append((r, g, base))
                    ms = [0, 0, 0]
                    for uid in range(27):
                        ms[(L[r][uid] - base) % 3] |= (1 << uid)
                    masks[(r, c)] = ms
            used = {(r, g): 0 for r in range(10) for g in range(4)}
            dom = [(1 << 27) - 1] * 12
            dom[0] = 1  # WLOG by adding constant in GF(27) to row 11
            chosen = [-1] * 12

            def solve(depth):
                if depth == 12:
                    return True
                best_c = -1
                best_cnt = 99
                for c in range(12):
                    if chosen[c] == -1:
                        cnt = dom[c].bit_count()
                        if cnt == 0:
                            return False
                        if cnt < best_cnt:
                            best_cnt = cnt
                            best_c = c
                c = best_c
                d = dom[c]
                while d:
                    lsb = d & -d
                    uid = lsb.bit_length() - 1
                    d ^= lsb
                    ok = True
                    toggled = []
                    saved = []
                    for r, g, base in col_groups[c]:
                        val = (L[r][uid] - base) % 3
                        if used[(r, g)] & (1 << val):
                            ok = False
                            break
                        used[(r, g)] |= (1 << val)
                        toggled.append((r, g, val))
                        for c2 in grp_cols[(r, g)]:
                            if c2 != c and chosen[c2] == -1:
                                nm = dom[c2] & ~masks[(r, c2)][val]
                                if nm != dom[c2]:
                                    saved.append((c2, dom[c2]))
                                    dom[c2] = nm
                                    if nm == 0:
                                        ok = False
                                        break
                        if not ok:
                            break
                    if ok:
                        chosen[c] = uid
                        if solve(depth + 1):
                            return True
                        chosen[c] = -1
                    for c2, old in reversed(saved):
                        dom[c2] = old
                    for r, g, val in toggled:
                        used[(r, g)] ^= (1 << val)
                return False

            if solve(0):
                ext_found += 1

    return {
        "valid_gf4_rows": [list(s) for s in g4_sols],
        "v11_candidates_tested": len(cands),
        "pairs_tested": pairs_tested,
        "extensions_found": ext_found,
    }


def check_bounds_and_factorizations():
    d = 5832
    assert d == 8 * (3 ** 6) == (108 ** 2) // 2
    assert factorize(d) == {2: 3, 3: 6}
    assert tensor_bound_T(d) == 9
    assert not is_prime_power(d)
    assert 76 * 76 == 5776 < d < 5929 == 77 * 77
    assert 75 * 76 == 5700 < d < 5852 == 76 * 77

    # Best known lower bounds (prime power d+1, arXiv:2609.40311, or AJS 2025 + Wocjan-Beth 2005)
    # for proper divisors of 5832. Note 2916 = 54^2 has N(2916) >= 8 + 2 = 10 via AJS 2025 Thm 1.
    known_bounds = {
        2: 3, 3: 4, 4: 5, 6: 3, 8: 9, 9: 10, 12: 5, 18: 3, 24: 4,
        27: 28, 36: 7, 54: 3, 72: 9, 81: 82, 108: 7, 162: 3, 216: 9,
        243: 244, 324: 7, 486: 3, 648: 10, 729: 730, 972: 7, 1458: 3,
        1944: 9, 2916: 10,
    }
    facs = []
    for d1 in range(2, int(math.isqrt(d)) + 1):
        if d % d1 == 0:
            d2 = d // d1
            assert d1 in known_bounds and d2 in known_bounds
            b = min(known_bounds[d1], known_bounds[d2])
            assert b <= 10
            facs.append([d1, d2, tensor_bound_T(d1), tensor_bound_T(d2), b])

    # Check d = 8 * 3^n for n in {6} U {9..30}
    checked_n = [6] + list(range(9, 31))
    for n in checked_n:
        dn = 8 * (3 ** n)
        assert tensor_bound_T(dn) == 9
        # Not a square (v_2(dn) = 3 is odd)
        assert math.isqrt(dn) ** 2 != dn
        # Not h(h-1): disc = 1 + 4*dn must be a square (impossible; checked directly + proof in proof.md)
        disc = 1 + 4 * dn
        assert math.isqrt(disc) ** 2 != disc
        # No prime power q = 3 mod 4 with q(q+1) | dn and v_2(dn/(q(q+1))) != 1
        # Since only odd prime factor is 3, q must be 3^{2j+1}, and v_2(3^{2j+1}+1) = 2
        q = 3
        while q <= dn:
            if dn % (q * (q + 1)) == 0:
                cof = dn // (q * (q + 1))
                assert (cof % 2 == 0) and (cof % 4 != 0)
            q *= 9

    # Check caveats explicitly
    # n = 7, 8: tensoring 5832 with 3 or 9 gives min(11, 4)=4 and min(11, 10)=10
    assert min(11, 3 + 1) == 4 and min(11, 9 + 1) == 10
    # m = 23: 5832 * 23 = 552 * 243, 552 = 23 * 24 (Paley q = 23 = 3 mod 4)
    assert 5832 * 23 == 552 * 243 and 552 == 23 * 24 and is_prime(23) and 23 % 4 == 3
    assert is_prime_power(243) and 243 == 3 ** 5

    # Check 648 = 36^2 / 2 baseline
    assert 648 == 8 * (3 ** 4) == (36 ** 2) // 2 and tensor_bound_T(648) == 9

    return {
        "d": d,
        "factorization": "2^3 * 3^6",
        "T_5832": 9,
        "prior_2609_40311_5832": 10,
        "our_bound_5832": 11,
        "nontrivial_factor_pairs": len(facs),
        "max_factor_pair_bound": max(x[4] for x in facs),
        "family_n_checked": len(checked_n),
    }


def main():
    ctx.prec = 256
    here = os.path.dirname(os.path.abspath(__file__))
    dm_path = os.path.join(here, "dm_108_10_1.json")
    with open(dm_path, "rb") as f:
        raw = f.read()
    dm_sha256 = hashlib.sha256(raw).hexdigest()
    data = json.loads(raw.decode("utf-8"))

    # --- Check 1: GF(27) field and (108, 10; 1)-DM ---
    # Irreducibility of f(x) = x^3 - x - 2 over F_3: check no root in {0, 1, 2}
    for a in range(3):
        assert (a ** 3 - a - 2) % 3 != 0
    cur = (1, 0, 0)
    pows = {}
    for e in range(26):
        pows[e] = cur
        cur = gf27_mul_x(cur)
    assert cur == (1, 0, 0)
    assert len(set(pows.values())) == 26

    v_list = [tuple(x) for x in data["V"]]
    w_list = [tuple(x) for x in data["W"]]
    v_exps = data["v_exponents"]
    assert len(v_list) == 10 and len(w_list) == 10 and len(v_exps) == 10
    for r, e in enumerate(v_exps):
        expected_v = (0, 0, 0) if e is None else pows[e]
        assert v_list[r] == expected_v
        assert w_list[r] == gf27_mul_x(v_list[r])

    F_cols = data["F_cols_12"]
    assert len(F_cols) == 10 and all(len(row) == 12 for row in F_cols)
    # Build 10 x 108 matrix D by adding a*V + b*W (a, b in Z_3) to each column of F
    D = [[None] * 108 for _ in range(10)]
    col = 0
    for j in range(12):
        for a in range(3):
            for b in range(3):
                for r in range(10):
                    e1, e2, t1, t2, t3 = F_cols[r][j]
                    vr = v_list[r]
                    wr = w_list[r]
                    D[r][col] = (
                        e1,
                        e2,
                        (t1 + a * vr[0] + b * wr[0]) % 3,
                        (t2 + a * vr[1] + b * wr[1]) % 3,
                        (t3 + a * vr[2] + b * wr[2]) % 3,
                    )
                col += 1
    assert col == 108
    bad_dm = check_dm_matrix(D)
    assert bad_dm == 0

    # --- Check 2: Paley Type I H_108 ---
    H108 = build_paley_type1(107)
    assert check_hadamard(H108, 108)

    # --- Check 3: Exhaustive reduced check of all 45 * 5832^2 overlaps ---
    g_orth_checks = check_G_orthogonality()
    red_ok, red_entries = check_reduced_d5832(D, H108)
    assert red_ok

    # --- Check 4: Direct full 5832-term Z[i, omega] and flint.acb cross-check ---
    # Precompute 256-bit flint.acb phase table for i^{e_i} * omega^{e_w}
    pi_arb = arb.pi()
    i_acb = [acb(1), acb(0, 1), acb(-1), acb(0, -1)]
    w_base = (pi_arb * arb(2) / arb(3)).cos() + acb(0, 1) * (pi_arb * arb(2) / arb(3)).sin()
    w_acb = [acb(1), w_base, w_base * w_base]
    target_arb = arb(1) / arb(5832)
    inv_5832_sq = arb(1) / arb(5832 * 5832)
    max_ball_rad = arb(0)

    # Verify exact Z[i, omega] table matches flint.acb
    for ei in range(4):
        for ew in range(3):
            z = ziw_phase(ei, ew)
            z_acb = acb(z[0], z[1]) + acb(z[2], z[3]) * w_base
            diff_abs = abs(z_acb - i_acb[ei] * w_acb[ew])
            assert diff_abs < arb("1e-70")

    # Cache 10 primary vectors (one per basis) and 10 secondary vectors
    vecs_A = []
    vecs_B = []
    for a in range(10):
        jA = (a + 7) % 108
        alA = (a % 2, a % 3, (2 * a + 1) % 3, (a + 2) % 3)
        vA = basis_vec_ziw(D, H108, a, jA, alA)
        assert len(vA) == 5832
        # Every entry has modulus^2 == 1 -> unbiased to I_5832!
        assert all(ziw_norm2(x) == 1 for x in vA)
        assert ziw_vec_inner(vA, vA) == (5832, 0, 0, 0)
        jB = (3 * a + 19) % 108
        alB = ((a + 1) % 2, (a + 1) % 3, a % 3, (2 * a + 1) % 3)
        vB = basis_vec_ziw(D, H108, a, jB, alB)
        assert len(vB) == 5832
        assert all(ziw_norm2(x) == 1 for x in vB)
        assert ziw_vec_inner(vB, vB) == (5832, 0, 0, 0)
        # Orthogonality inside the same basis
        assert (jA, alA) != (jB, alB)
        assert ziw_vec_inner(vA, vB) == (0, 0, 0, 0)
        vecs_A.append(vA)
        vecs_B.append(vB)

    direct_pairs = 0
    for a in range(10):
        for b in range(a + 1, 10):
            ip = ziw_vec_inner(vecs_A[a], vecs_B[b])
            assert ziw_norm2(ip) == 5832
            # Independent flint.acb 256-bit evaluation of full 5832-term inner product
            s_acb = acb(0)
            for uk, vk in zip(vecs_A[a], vecs_B[b]):
                u_c = acb(uk[0], uk[1]) + acb(uk[2], uk[3]) * w_base
                v_c = acb(vk[0], vk[1]) + acb(vk[2], vk[3]) * w_base
                s_acb += u_c.conjugate() * v_c
            sq_ball = (s_acb.real ** 2 + s_acb.imag ** 2) * inv_5832_sq
            assert target_arb in sq_ball
            rad = sq_ball.rad()
            assert rad < arb("1e-60")
            if rad > max_ball_rad:
                max_ball_rad = rad
            direct_pairs += 1
    assert direct_pairs == 45

    # --- Check 5: General Theorem 1 cyclotomic checks for r = 1, 2, 3 ---
    small_res = check_theorem1_small_cyclotomic()

    # --- Check 6: Non-extendibility diagnostic in <V, W>-orbit ansatz ---
    ext_diag = check_non_extendibility_orbit(F_cols, v_list)
    assert ext_diag["extensions_found"] == 0

    # --- Check 7: Bounds & factorization checks ---
    bounds_res = check_bounds_and_factorizations()

    # --- Check 8: Mutation self-tests ---
    # 8a: DM mutation
    D_mut = [list(row) for row in D]
    e1, e2, t1, t2, t3 = D_mut[0][0]
    D_mut[0][0] = (e1 ^ 1, e2, t1, t2, t3)
    assert check_dm_matrix(D_mut) > 0
    # 8b: Hadamard sign mutation
    H_mut = H108.copy()
    H_mut[0, 0] = -H_mut[0, 0]
    assert not check_hadamard(H_mut, 108)
    # 8c: Basis vector phase mutation in Z[i, omega]
    v_mut = list(vecs_B[1])
    v_mut[0] = ziw_mul(v_mut[0], (0, 1, 0, 0))
    assert ziw_norm2(ziw_vec_inner(vecs_A[0], v_mut)) != 5832
    # 8d: Reduced overlap parity mutation
    D_mut2 = [list(row) for row in D]
    e1, e2, t1, t2, t3 = D_mut2[1][0]
    D_mut2[1][0] = (e1 ^ 1, e2, t1, t2, t3)
    ok_mut, _ = check_reduced_d5832(D_mut2, H108)
    assert not ok_mut

    summary = {
        "problem": "PC-259",
        "status": "PASS",
        "dm_file": "dm_108_10_1.json",
        "dm_sha256": dm_sha256,
        "dm_bad_pairs": bad_dm,
        "dm_pairs_checked": 45,
        "paley_h108_exact_Z": True,
        "G_orthogonality_entries": g_orth_checks,
        "reduced_exact_entries_checked": red_entries,
        "total_cross_basis_overlaps_certified": 45 * 5832 * 5832,
        "direct_5832_ziw_and_acb_pairs_checked": direct_pairs,
        "acb_max_ball_rad_ceil": fmt_ceil(max_ball_rad, digits=6),
        "general_theorem1_cyclotomic": small_res,
        "orbit_ansatz_11th_row_diagnostic": ext_diag,
        "bounds": bounds_res,
        "mutation_self_tests_passed": 4,
    }
    print(json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
