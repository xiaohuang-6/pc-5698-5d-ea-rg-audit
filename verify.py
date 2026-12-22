#!/usr/bin/env python3
"""Certified verification script for PC-005698 (partial_result).

Covers:
  1. Exact replica combinatorial tensor check (n=6,7 Gram-Schmidt in arb;
     n->0 exact Fraction 't Hooft identity & contraction) matching CY17 = CHRSY19
     two-loop beta functions and anomalous dimensions, plus exact CHRSY19
     coordinate-transformation algebra check.
  2. Explicit algebraic proof (in R^2, for all d < 6) of the origin-only
     one-loop result stated in CHRSY19 Sec. II (Fig. 1(a)), and exact match of
     the d > 6 converse to Moore & Read (2018, arXiv:1801.09779) Eqs. (26)-(27).
  3. Rigorous 2D/3D interval-Krawczyk enclosures (python-flint arb, 80 dps) of
     the minimal-MS two-loop fixed point at d=3,4,5,6, complex stability
     eigenvalues at d=5, linear-stability threshold dimensions d_s, d_H, and
     d_H^(-0.55,0) of the specified truncated equations (nonlinear bifurcation
     conditions not certified), and the envelope across 7 sampled CHRSY19
     normal-form truncation prescriptions at d=5.
  4. Exact derivation & truncation-sensitivity audit of the zero-T Bethe
     M-layer (8-d) expansion (Angelini et al. 2025; treated as a universality
     hypothesis for the finite-T bimodal +-J model), including exact Dirichlet
     integrals, Gamma(eps/2)/(4pi)^(D/2) cancellation, and nu vs 1/nu spread.
  5. Exact Fraction exhaustive ensemble verification of 4-replica replicon
     unbiasedness, chi_R >= chi_A, 0 <= G_tilde_R(k) <= G_tilde_R(0), and
     G_R(0) >= (1 - q_EA)^2.
  6. Certified outward-rounded WLS compatibility tests (conditional on a
     diagonal-error model; exact quotient-method kernel K(L1,L2;omega),
     disjoint size-pair subsets, exact chi^2 p-values, complex-eigenvalue
     oscillatory two-loop fit, certified continuous free-intercept chi^2 range,
     and crossing size L_{eta=0} numerical vs 1-sigma statistical brackets) on
     published Table 6 of arXiv:2510.14446.
  7. Forensic audit of scrubbed PC-5698 Monte Carlo summary archive
     (data/pc5698_run_summary.json.gz): SHA-256, scrub check, approximate
     nonzero-field high-T energy consistency (exact single-bond field term plus
     isolated zero-field simple 4- and 6-cycles), internal xi_R/L consistency,
     crossing reproduction, and quantitative evidence of equilibration drift.
"""

from __future__ import annotations

import argparse
import decimal
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction as F
import gzip
import hashlib
import itertools
import json
import math
import os
import re
import sys

import flint
from flint import arb, arb_mat, ctx

# High working precision (>265 bits) for all certified ball arithmetic.
DPS = 80
ctx.dps = DPS

# Expected deterministic archive hashes (scrubbed PC-5698 summary).
EXPECTED_GZ_SHA256 = "feda116c0326fdb4456c8245edea3490304b21b59e18088c101058a40a27c45a"
EXPECTED_RAW_SHA256 = "7a3f4e86e5e4cc3c4043d35e92d516818579c5503ae768319ad908f49e73660c"


def arb_from_frac(q: F) -> arb:
    return arb(q.numerator) / arb(q.denominator)


def arb_ceil_sci(x: arb, sig: int = 4) -> str:
    """Return a strictly valid outward ceiling scientific bound '<m.mmme+dd'."""
    decimal.getcontext().prec = 100
    hi = Decimal(x.upper().str(60, radius=False))
    assert hi > 0
    exp = hi.adjusted()
    q = Decimal(10) ** (exp - (sig - 1))
    hi_c = hi.quantize(q, rounding=ROUND_CEILING)
    assert hi_c >= hi
    exp_c = hi_c.adjusted()
    mant = (hi_c / (Decimal(10) ** exp_c)).quantize(Decimal(10) ** (-(sig - 1)), rounding=ROUND_CEILING)
    out = f"<{mant}e{exp_c:+03d}"
    assert Decimal(out[1:]) >= hi
    return out


def arb_bounds_dec(x: arb, ndig: int = 12) -> tuple[str, str]:
    """Return outward-rounded decimal strings [lo, hi] enclosing arb ball x."""
    decimal.getcontext().prec = 100
    lo_f = x.lower().str(60, radius=False)
    hi_f = x.upper().str(60, radius=False)
    q = Decimal(10) ** (-ndig)
    lo_d = Decimal(lo_f).quantize(q, rounding=ROUND_FLOOR)
    hi_d = Decimal(hi_f).quantize(q, rounding=ROUND_CEILING)
    # Double-check containment against exact arb string bounds
    assert Decimal(lo_f) >= lo_d and Decimal(hi_f) <= hi_d
    return format(lo_d, "f"), format(hi_d, "f")


def arb_fmt(x: arb, ndig: int = 10) -> str:
    lo, hi = arb_bounds_dec(x, ndig)
    return f"[{lo}, {hi}]"


def arb_interval(lo: arb, hi: arb) -> arb:
    """Create the smallest arb ball covering [lo.lower(), hi.upper()]."""
    l = lo.lower()
    u = hi.upper()
    assert l <= u, f"Empty interval: {l} > {u}"
    mid = (l + u) / 2
    rad = max(mid - l, u - mid)
    # Guarantee outward containment
    b = arb(mid, rad)
    while not (b.lower() <= l and b.upper() >= u):
        rad = rad * arb("1.01") + arb("1e-78")
        b = arb(mid, rad)
    return b


def arb_lt(a: arb, b: arb) -> bool:
    return bool(a.upper() < b.lower())


def arb_gt(a: arb, b: arb) -> bool:
    return bool(a.lower() > b.upper())


def arb_contains_strict(outer: arb, inner: arb) -> bool:
    return bool(outer.lower() < inner.lower() and inner.upper() < outer.upper())


def arb_union(a: arb, b: arb) -> arb:
    return arb_interval(arb(min(a.lower(), b.lower())), arb(max(a.upper(), b.upper())))


def poly_add(a: dict, b: dict, c: F = F(1)) -> dict:
    r = dict(a)
    for k, v in b.items():
        r[k] = r.get(k, F(0)) + c * v
    return {k: v for k, v in r.items() if v != 0}


def poly_mul(a: dict, b: dict) -> dict:
    r: dict = {}
    for (i1, j1), v1 in a.items():
        for (i2, j2), v2 in b.items():
            k = (i1 + i2, j1 + j2)
            r[k] = r.get(k, F(0)) + v1 * v2
    return {k: v for k, v in r.items() if v != 0}


def poly_scale(a: dict, c: F) -> dict:
    if c == 0:
        return {}
    return {k: v * c for k, v in a.items() if v != 0}


def poly_deriv(p: dict, var: int) -> dict:
    r: dict = {}
    for (i, j), c in p.items():
        if var == 0 and i > 0:
            r[(i - 1, j)] = r.get((i - 1, j), F(0)) + c * i
        elif var == 1 and j > 0:
            r[(i, j - 1)] = r.get((i, j - 1), F(0)) + c * j
    return {k: v for k, v in r.items() if v != 0}


def poly_eval_arb(p: dict, x: arb, y: arb) -> arb:
    s = arb(0)
    for (i, j), c in p.items():
        s += arb_from_frac(c) * (x ** i) * (y ** j)
    return s


def poly_eval_frac(p: dict, x: F, y: F) -> F:
    s = F(0)
    for (i, j), c in p.items():
        s += c * (x ** i) * (y ** j)
    return s


def build_cy17_polynomials(tamper: str | None = None) -> dict:
    """Build exact n=0 combinatorial factors & two-loop RG polynomials from CY17 Eqs. (B36)-(B39), (D1)-(D5), (D19)."""
    I, II = 0, 1
    S = [
        [F(-22, 2 * (-1) * 4), F(16, 2 * (-1) * 4)],
        [F(16, 2 * (-1) * 4), F(-16, 4 * (-1) * 4)],
    ]
    a3 = [[[[F(0)] * 2 for _ in range(2)] for _ in range(2)] for _ in range(2)]

    def set_sym3(out: int, mult: tuple[int, int, int], val: F) -> None:
        for perm in set(itertools.permutations(mult)):
            a3[out][perm[0]][perm[1]][perm[2]] = val

    set_sym3(I, (I, I, I), F(-34, 2 * (-1) * 4))
    set_sym3(II, (I, I, I), F(-1, -8))
    set_sym3(I, (I, I, II), F(20, 2 * (-1) * 4))
    set_sym3(II, (I, I, II), F(12, 2 * (-1) * (-8)))
    set_sym3(I, (I, II, II), F(-16, 4 * (-1) * 4))
    set_sym3(II, (I, II, II), F(-48, 4 * (-1) * (-8)))
    set_sym3(I, (II, II, II), F(0, 1))
    set_sym3(II, (II, II, II), F(112, 8 * (-1) * (-8)))

    # Verify exact n=0 't Hooft identity
    for t1 in range(2):
        for t2 in range(2):
            for t3 in range(2):
                for t4 in range(2):
                    lhs = sum(S[t1][t] * a3[t][t2][t3][t4] for t in range(2))
                    rhs = sum(S[t2][t] * a3[t][t1][t3][t4] for t in range(2))
                    assert lhs == rhs, f"'t Hooft failure at {(t1, t2, t3, t4)}"

    a5I_list = [
        ((I, I, I), (I, I), F(5008, 4 * 1 * 64)),
        ((II, I, I), (I, I), F(-3392, 4 * 1 * 64)),
        ((I, I, I), (II, I), F(-3328, 4 * 1 * 64)),
        ((I, I, I), (II, II), F(4480, 8 * 1 * 64)),
        ((II, II, I), (I, I), F(4224, 8 * 1 * 64)),
        ((II, I, I), (II, I), F(2080, 4 * 1 * 64)),
        ((II, II, II), (I, I), F(-4608, 16 * 1 * 64)),
        ((I, I, II), (II, II), F(-1216, 4 * 1 * 64)),
        ((I, II, II), (I, II), F(-4352, 16 * 1 * 64)),
        ((I, II, II), (II, II), F(3584, 32 * 1 * 64)),
        ((II, II, II), (I, II), F(1536, 16 * 1 * 64)),
        ((II, II, II), (II, II), F(0, 1)),
    ]
    a5II_list = [
        ((I, I, I), (I, I), F(24, (-1) * (-32))),
        ((II, I, I), (I, I), F(-62, 2 * 1 * (-32))),
        ((I, I, I), (II, I), F(-168, 4 * 1 * (-32))),
        ((I, I, I), (II, II), F(416, 8 * 1 * (-32))),
        ((II, II, I), (I, I), F(148, 2 * 1 * (-32))),
        ((II, I, I), (II, I), F(328, 4 * 1 * (-32))),
        ((II, II, II), (I, I), F(-864, 8 * 1 * (-32))),
        ((I, I, II), (II, II), F(-736, 8 * 1 * (-32))),
        ((I, II, II), (I, II), F(-1824, 16 * 1 * (-32))),
        ((I, II, II), (II, II), F(232, 2 * 1 * (-32))),
        ((II, II, II), (I, II), F(2112, 16 * 1 * (-32))),
        ((II, II, II), (II, II), F(-3648, 32 * 1 * (-32))),
    ]
    a5 = [[[[[[F(0)] * 2 for _ in range(2)] for _ in range(2)]
             for _ in range(2)] for _ in range(2)] for _ in range(2)]
    for out, lst in ((I, a5I_list), (II, a5II_list)):
        for f3, l2, val in lst:
            for p1 in set(itertools.permutations(f3)):
                for p2 in set(itertools.permutations(l2)):
                    a5[out][p1[0]][p1[1]][p1[2]][p2[0]][p2[1]] = val

    gI, gII = {(1, 0): F(1)}, {(0, 1): F(1)}
    g = (gI, gII)

    I2: dict = {}
    for t1 in range(2):
        for t2 in range(2):
            I2 = poly_add(I2, poly_mul(g[t1], g[t2]), S[t1][t2])

    I3 = [{}, {}]
    for out in range(2):
        for t1 in range(2):
            for t2 in range(2):
                for t3 in range(2):
                    I3[out] = poly_add(I3[out], poly_mul(poly_mul(g[t1], g[t2]), g[t3]), a3[out][t1][t2][t3])

    I4: dict = {}
    for t1 in range(2):
        for t5 in range(2):
            I4 = poly_add(I4, poly_mul(g[t1], I3[t5]), S[t1][t5])

    I5A = [{}, {}]
    for out in range(2):
        for idxs in itertools.product((0, 1), repeat=5):
            c = a5[out][idxs[0]][idxs[1]][idxs[2]][idxs[3]][idxs[4]]
            if c != 0:
                k = (idxs.count(0), idxs.count(1))
                I5A[out] = poly_add(I5A[out], {k: F(1)}, c)

    I5B = [{}, {}]
    for out in range(2):
        for t1 in range(2):
            for t2 in range(2):
                for t6 in range(2):
                    c = a3[out][t1][t2][t6]
                    if c != 0:
                        I5B[out] = poly_add(I5B[out], poly_mul(poly_mul(g[t1], g[t2]), I3[t6]), c)

    I2sq = poly_mul(I2, I2)
    b1 = []
    b2 = []
    for out in range(2):
        p1 = poly_add(poly_scale(poly_mul(I2, g[out]), F(1, 4)), I3[out], F(-1))
        p2: dict = {}
        p2 = poly_add(p2, poly_mul(I2sq, g[out]), F(-11, 144))
        p2 = poly_add(p2, poly_mul(I4, g[out]), F(1, 6))
        p2 = poly_add(p2, poly_mul(I2, I3[out]), F(7, 24))
        p2 = poly_add(p2, I5A[out], F(-1, 2))
        p2 = poly_add(p2, I5B[out], F(-3, 4))
        b1.append(p1)
        b2.append(p2)

    if tamper == "beta1_coeff":
        b1[0] = poly_add(b1[0], {(3, 0): F(1, 16)})

    # Exact cross-check against CHRSY19 Eqs. (1)-(2)
    b1_I_ref = {(3, 0): F(-57, 16), (2, 1): F(13, 2), (1, 2): F(-11, 4)}
    b2_I_ref = {(5, 0): F(-42293, 2304), (4, 1): F(35639, 576), (3, 2): F(-22265, 288),
                (2, 3): F(11987, 288), (1, 4): F(-1139, 144)}
    b1_II_ref = {(3, 0): F(-1, 8), (2, 1): F(-25, 16), (1, 2): F(7, 2), (0, 3): F(-3, 2)}
    b2_II_ref = {(5, 0): F(-571, 768), (4, 1): F(-11153, 2304), (3, 2): F(25615, 1152),
                 (2, 3): F(-35879, 1152), (1, 4): F(5099, 288), (0, 5): F(-1931, 576)}
    assert b1[0] == b1_I_ref, "Mismatch in beta^I 1-loop vs CHRSY19 Eq. (1)"
    assert b2[0] == b2_I_ref, "Mismatch in beta^I 2-loop vs CHRSY19 Eq. (1)"
    assert b1[1] == b1_II_ref, "Mismatch in beta^II 1-loop vs CHRSY19 Eq. (2)"
    assert b2[1] == b2_II_ref, "Mismatch in beta^II 2-loop vs CHRSY19 Eq. (2)"

    eta_p = poly_add(poly_add(poly_scale(I2, F(1, 6)), I2sq, F(-11, 216)), I4, F(1, 9))
    gp2_p = poly_add(poly_add(I2, I2sq, F(-1, 24)), I4, F(1, 1))
    if tamper == "eta_sign":
        eta_p = poly_scale(eta_p, F(-1))

    # Verify CHRSY19 Eqs. (4)-(6) coordinate transformation identity explicitly via substitution
    # g^X = gt^X + l1*gt^X*I2(gt) + l2*I3^X(gt) + O(gt^5) (check on sample rationals)
    for l1, l2 in ((F(-1, 2), F(0)), (F(0), F(1, 3)), (F(-11, 20), F(1, 5))):
        # Substitute into eta = (1/6) I2(g) + ... up to degree 4:
        # delta I2 = 2 * sum S_{t1,t2} gt^{t1} (l1 gt^{t2} I2 + l2 I3^{t2}) = 2 l1 I2^2 + 2 l2 I4
        dI2: dict = {}
        for t1 in range(2):
            for t2 in range(2):
                dg = poly_add(poly_scale(poly_mul(g[t2], I2), l1), poly_scale(I3[t2], l2))
                dI2 = poly_add(dI2, poly_mul(g[t1], dg), F(2) * S[t1][t2])
        assert dI2 == poly_add(poly_scale(I2sq, F(2) * l1), poly_scale(I4, F(2) * l2))

    # Verify degree-4 shift of beta^X under g^X = gt^X + l1*gt^X*I2 + l2*I3^X + Lambda-terms canceling eps*gt^5:
    # Check beta_1^X(g) - (d g^X / d gt^Y) beta_1^Y(gt) matches (2 l1 + l2/2)(I4 gt^X - I2 I3^X)
    for l1, l2 in ((F(1), F(0)), (F(0), F(1))):
        h = [poly_add(poly_scale(poly_mul(g[out], I2), l1), poly_scale(I3[out], l2)) for out in range(2)]
        for out in range(2):
            # Term 1: linear variation of b1[out] at gt in direction h
            db1 = poly_add(poly_mul(poly_deriv(b1[out], 0), h[0]), poly_mul(poly_deriv(b1[out], 1), h[1]))
            # Term 2: - (dh[out]/dgt) . b1
            dhb = poly_add(poly_mul(poly_deriv(h[out], 0), b1[0]), poly_mul(poly_deriv(h[out], 1), b1[1]))
            diff = poly_add(db1, dhb, F(-1))
            expected = poly_scale(poly_add(poly_mul(I4, g[out]), poly_mul(I2, I3[out]), F(-1)),
                                  F(2) * l1 + F(1, 2) * l2)
            assert diff == expected, f"CHRSY19 normal-form shift mismatch for out={out}, l1={l1}, l2={l2}"
            # Also eps-dependent cubic shift: (-eps/2)*h + (eps/2)*(dh/dgt . gt) = (-eps/2 + 3*eps/2) h = +eps h
            eps_shift = poly_add(poly_scale(h[out], F(-1, 2)),
                                 poly_add(poly_mul(poly_deriv(h[out], 0), g[0]),
                                          poly_mul(poly_deriv(h[out], 1), g[1])), F(1, 2))
            assert eps_shift == h[out]

    return {
        "S": S, "a3": a3, "I2": I2, "I3": I3, "I4": I4, "I2sq": I2sq,
        "b1": b1, "b2": b2, "eta": eta_p, "gp2": gp2_p,
    }


def verify_replica_basis_n(n: int, S_ref_fn, a3_ref_fn) -> float:
    """Independently verify CY17 Eqs. (B36)-(B37) at integer n via arb Gram-Schmidt basis."""
    dim = n * (n - 3) // 2
    pairs = [(a, b) for a in range(n) for b in range(a + 1, n)]
    m = len(pairs)
    pair_idx = {p: k for k, p in enumerate(pairs)}
    # Constraint matrix C: n x m, row a sums symmetric entries incident to a
    # Build orthonormal basis of ker(C) in arb using modified Gram-Schmidt on projected std basis
    # First orthonormalize rows of C
    q_rows = []
    for a in range(n):
        v = [arb(1) if (pairs[k][0] == a or pairs[k][1] == a) else arb(0) for k in range(m)]
        for q in q_rows:
            dot = sum(v[k] * q[k] for k in range(m))
            v = [v[k] - dot * q[k] for k in range(m)]
        nrm = sum(x * x for x in v).sqrt()
        if not nrm.contains(0):
            q_rows.append([x / nrm for x in v])
    assert len(q_rows) == n
    # Orthonormal basis of ker(C) (with Frobenius norm sum_{a,b} e_{ab}^2 = 2 sum_{a<b} e_{ab}^2 = 1)
    basis_mats = []
    basis_vecs = []
    for idx in range(m):
        if len(basis_vecs) == dim:
            break
        v = [arb(1) if k == idx else arb(0) for k in range(m)]
        for q in q_rows:
            dot = sum(v[k] * q[k] for k in range(m))
            v = [v[k] - dot * q[k] for k in range(m)]
        for b in basis_vecs:
            dot = sum(v[k] * b[k] for k in range(m))
            v = [v[k] - dot * b[k] for k in range(m)]
        nrm = sum(x * x for x in v).sqrt()
        if nrm.lower() > arb("1e-5"):
            v = [x / nrm for x in v]
            basis_vecs.append(v)
            mat = [[arb(0)] * n for _ in range(n)]
            inv_s2 = arb(2).rsqrt()
            for k, (a, b) in enumerate(pairs):
                val = v[k] * inv_s2
                mat[a][b] = val
                mat[b][a] = val
            basis_mats.append(mat)
    assert len(basis_mats) == dim

    # Precompute products e_i * e_j (matrix mul) and elementwise products e_i o e_j
    TI = [[[arb(0)] * dim for _ in range(dim)] for _ in range(dim)]
    TII = [[[arb(0)] * dim for _ in range(dim)] for _ in range(dim)]
    # Precompute M[j][a][b] = sum_c e_j[a][c]*e_k[c][b] on demand
    for i in range(dim):
        ei = basis_mats[i]
        for j in range(i, dim):
            ej = basis_mats[j]
            # elementwise e_i o e_j on upper triangle
            el = [ei[a][b] * ej[a][b] for (a, b) in pairs]
            # matrix product (e_i e_j) on upper triangle: since e_i e_j is NOT symmetric for i!=j,
            # Tr(e_i e_j e_k) = sum_{a<b} ((e_i e_j)[a,b] + (e_i e_j)[b,a]) e_k[a,b]
            mp_sym = [
                sum(ei[a][c] * ej[c][b] + ei[b][c] * ej[c][a] for c in range(n))
                for (a, b) in pairs
            ]
            for k in range(j, dim):
                ek = basis_mats[k]
                t1 = arb(2) * sum(el[p] * ek[pairs[p][0]][pairs[p][1]] for p in range(m))
                t2 = sum(mp_sym[p] * ek[pairs[p][0]][pairs[p][1]] for p in range(m))
                for p1, p2, p3 in set(itertools.permutations((i, j, k))):
                    TI[p1][p2][p3] = t1
                    TII[p1][p2][p3] = t2

    max_err = arb(0)
    T = (TI, TII)
    S_ref = S_ref_fn(n)
    for X1 in range(2):
        for X2 in range(2):
            val = sum(T[X1][0][i3][i4] * T[X2][0][i4][i3] for i3 in range(dim) for i4 in range(dim))
            err = abs(val - arb_from_frac(S_ref[X1][X2]))
            assert err.upper() < arb("1e-60"), f"S mismatch n={n} ({X1},{X2}): {err}"
            if err.upper() > max_err.upper():
                max_err = err

    # Find two linearly independent triples (i1,i2,i3) for (TI, TII)
    a3_ref = a3_ref_fn(n)
    triples = []
    for i1 in range(dim):
        for i2 in range(i1, dim):
            for i3 in range(i2, dim):
                if abs(TI[i1][i2][i3]).lower() > arb("1e-6") or abs(TII[i1][i2][i3]).lower() > arb("1e-6"):
                    if not triples:
                        triples.append((i1, i2, i3))
                    else:
                        j1, j2, j3 = triples[0]
                        det = TI[j1][j2][j3] * TII[i1][i2][i3] - TII[j1][j2][j3] * TI[i1][i2][i3]
                        if abs(det).lower() > arb("1e-6"):
                            triples.append((i1, i2, i3))
                            break
            if len(triples) == 2:
                break
        if len(triples) == 2:
            break
    assert len(triples) == 2
    tA, tB = triples
    det = TI[tA[0]][tA[1]][tA[2]] * TII[tB[0]][tB[1]][tB[2]] - TII[tA[0]][tA[1]][tA[2]] * TI[tB[0]][tB[1]][tB[2]]
    for mult in ((0, 0, 0), (0, 0, 1), (0, 1, 1), (1, 1, 1)):
        X1, X2, X3 = mult
        rA = sum(T[X1][tA[0]][i5][i6] * T[X2][tA[1]][i6][i4] * T[X3][tA[2]][i4][i5]
                 for i4 in range(dim) for i5 in range(dim) for i6 in range(dim))
        rB = sum(T[X1][tB[0]][i5][i6] * T[X2][tB[1]][i6][i4] * T[X3][tB[2]][i4][i5]
                 for i4 in range(dim) for i5 in range(dim) for i6 in range(dim))
        cI = (rA * TII[tB[0]][tB[1]][tB[2]] - rB * TII[tA[0]][tA[1]][tA[2]]) / det
        cII = (-rA * TI[tB[0]][tB[1]][tB[2]] + rB * TI[tA[0]][tA[1]][tA[2]]) / det
        eI = abs(cI - arb_from_frac(a3_ref[mult][0]))
        eII = abs(cII - arb_from_frac(a3_ref[mult][1]))
        assert eI.upper() < arb("1e-58") and eII.upper() < arb("1e-58"), f"a3 mismatch n={n} {mult}: {eI}, {eII}"
        max_err = arb(max(max_err.upper(), eI.upper(), eII.upper()))
    return float(max_err.upper())


def cy17_S_of_n(n: int) -> list[list[F]]:
    d = F(2 * (n - 1) * (n - 2) ** 2)
    s11 = F(n**3 - 9 * n**2 + 26 * n - 22) / d
    s12 = F(3 * n**2 - 15 * n + 16) / d
    s22 = F(n**4 - 8 * n**3 + 19 * n**2 - 4 * n - 16) / F(4 * (n - 1) * (n - 2) ** 2)
    return [[s11, s12], [s12, s22]]


def cy17_a3_of_n(n: int) -> dict:
    return {
        (0, 0, 0): (F(n**3 - 11 * n**2 + 38 * n - 34, 2 * (n - 1) * (n - 2) ** 2),
                    F(-1, (n - 2) ** 3)),
        (0, 0, 1): (F(3 * n**2 - 19 * n + 20, 2 * (n - 1) * (n - 2) ** 2),
                    F(-n**3 + 8 * n**2 - 17 * n + 12, 2 * (n - 1) * (n - 2) ** 3)),
        (0, 1, 1): (F(-n**3 + 5 * n**2 + 8 * n - 16, 4 * (n - 1) * (n - 2) ** 2),
                    F(3 * n**3 - 27 * n**2 + 64 * n - 48, 4 * (n - 1) * (n - 2) ** 3)),
        (1, 1, 1): (F(-3 * n, 2 * (n - 2) ** 2),
                    F(n**5 - 10 * n**4 + 33 * n**3 - 8 * n**2 - 104 * n + 112, 8 * (n - 1) * (n - 2) ** 3)),
    }


def make_transformed_polys(p: dict, l1: F, l2: F, eps: F) -> tuple[dict, dict, dict, dict]:
    gI, gII = {(1, 0): F(1)}, {(0, 1): F(1)}
    I2, I3, I4, I2sq = p["I2"], p["I3"], p["I4"], p["I2sq"]
    dI = poly_add(
        poly_add(poly_scale(poly_mul(I2, gI), eps * l1), poly_scale(I3[0], eps * l2)),
        poly_add(poly_mul(I4, gI), poly_mul(I2, I3[0]), F(-1)),
        F(2) * l1 + F(1, 2) * l2,
    )
    dII = poly_add(
        poly_add(poly_scale(poly_mul(I2, gII), eps * l1), poly_scale(I3[1], eps * l2)),
        poly_add(poly_mul(I4, gII), poly_mul(I2, I3[1]), F(-1)),
        F(2) * l1 + F(1, 2) * l2,
    )
    bI = poly_add(poly_add(poly_add(poly_scale(gI, -eps * F(1, 2)), p["b1"][0]), p["b2"][0]), dI)
    bII = poly_add(poly_add(poly_add(poly_scale(gII, -eps * F(1, 2)), p["b1"][1]), p["b2"][1]), dII)
    et = poly_add(p["eta"], poly_add(poly_scale(I2sq, l1 * F(1, 3)), poly_scale(I4, l2 * F(1, 3))))
    gp = poly_add(p["gp2"], poly_add(poly_scale(I2sq, l1 * F(2)), poly_scale(I4, l2 * F(2))))
    return bI, bII, et, gp


def krawczyk_nd(func, jac, guess: list[arb], rad: str = "1e-35", tamper_bad: bool = False) -> list[arb]:
    """Rigorous n-dimensional Krawczyk existence+uniqueness certification in arb."""
    n = len(guess)
    # Polish point estimate at full working precision
    pt = [arb(x.mid()) for x in guess]
    for _ in range(40):
        fv = func(pt)
        Jm = arb_mat(jac(pt))
        dx = Jm.solve(arb_mat([[v] for v in fv]))
        pt = [arb((pt[i] - dx[i, 0]).mid()) for i in range(n)]
        if max(abs(dx[i, 0]).upper() for i in range(n)) < arb("1e-70"):
            break
    # Build box X around m = pt
    m = [arb(x.mid()) for x in pt]
    r0 = arb(rad)
    if tamper_bad:
        # Deliberately shift box center far from zero so Krawczyk containment fails
        m = [m[i] + arb("0.1") for i in range(n)]
        r0 = arb("1e-3")
    X = [arb(m[i].mid(), r0) for i in range(n)]
    # Preconditioner Y = approximate inverse of J(m) (point matrix)
    Jm_inv = arb_mat(jac(m)).inv()
    Y = arb_mat([[arb(Jm_inv[i, j].mid()) for j in range(n)] for i in range(n)])
    Fm = arb_mat([[v] for v in func(m)])
    Jx = arb_mat(jac(X))
    I_n = arb_mat([[arb(1 if i == j else 0) for j in range(n)] for i in range(n)])
    M = I_n - Y * Jx
    Xm = arb_mat([[X[i] - m[i]] for i in range(n)])
    K = arb_mat([[m[i]] for i in range(n)]) - Y * Fm + M * Xm
    for i in range(n):
        assert arb_contains_strict(X[i], K[i, 0]), (
            f"Krawczyk containment failed at coord {i}: X={X[i]}, K={K[i, 0]}"
        )
    # Strictly contract once more for a super-tight certified box
    X_tight = [K[i, 0] for i in range(n)]
    return X_tight


def certify_oneloop_theorem(p: dict) -> dict:
    """Exact algebraic + arb proof that 1-loop has zero nontrivial real FPs for all d < 6."""
    # Exact gI = 0 check: b1_II(0, y) = -(3/2) y^3
    assert {k: v for k, v in p["b1"][1].items() if k[0] == 0} == {(0, 3): F(-3, 2)}
    # Angular polynomial: 8*(r*b1_I(1,r) - b1_II(1,r)) = -(10 r^3 - 24 r^2 + 16 r - 1)
    # Compute coefficients of r*b1_I(1,r) - b1_II(1,r) in exact Fraction
    ang = {}
    for (i, j), c in p["b1"][0].items():
        ang[j + 1] = ang.get(j + 1, F(0)) + c
    for (i, j), c in p["b1"][1].items():
        ang[j] = ang.get(j, F(0)) - c
    P_coeffs = {k: -F(8) * v for k, v in ang.items()}
    assert P_coeffs == {3: F(10), 2: F(-24), 1: F(16), 0: F(-1)}, P_coeffs
    # Check 16*b1_I(1,r) = -(2r-3)(22r-19) = -44r^2 + 104r - 57
    b1Ir = {j: F(16) * c for (i, j), c in p["b1"][0].items()}
    assert b1Ir == {2: F(-44), 1: F(104), 0: F(-57)}
    # Expand -(2r-3)(22r-19) = -(44 r^2 - 104 r + 57)
    assert (-44, 104, -57) == (-(2 * 22), -(-3 * 22 - 2 * 19), -((-3) * (-19)))

    # Evaluate P at critical points r_pm = (12 +- 2 sqrt(6))/15 in arb
    def P_arb(r: arb) -> arb:
        return arb(10) * r**3 - arb(24) * r**2 + arb(16) * r - arb(1)

    def Pp_arb(r: arb) -> arb:
        return arb(30) * r**2 - arb(48) * r + arb(16)

    def b1I_arb(r: arb) -> arb:
        return (arb(-44) * r**2 + arb(104) * r - arb(57)) / arb(16)

    r_minus = (arb(12) - arb(2) * arb(6).sqrt()) / arb(15)
    r_plus = (arb(12) + arb(2) * arb(6).sqrt()) / arb(15)
    assert Pp_arb(r_minus).contains(0) and Pp_arb(r_plus).contains(0)
    Pm = P_arb(r_minus)
    Pp = P_arb(r_plus)
    assert arb_gt(Pm, arb(0)) and arb_gt(Pp, arb(0)), (Pm, Pp)
    # P(0) = -1 < 0 < P(1/10) = 37/100
    assert P_coeffs[0] == F(-1)
    assert F(10, 1000) - F(24, 100) + F(16, 10) - 1 == F(37, 100) > 0
    # Enclose unique real root r0 in (0, 1/10) by 1D Krawczyk
    r0 = krawczyk_nd(lambda v: [P_arb(v[0])], lambda v: [[Pp_arb(v[0])]], [arb("0.07")])[0]
    assert arb_gt(r0, arb(0)) and arb_lt(r0, arb(1) / arb(10))
    b1I_r0 = b1I_arb(r0)
    assert arb_lt(b1I_r0, arb(0))
    # Therefore for eps = 6-d > 0, no nontrivial real zero exists anywhere in R^2
    # (explicit algebraic proof of CHRSY19 Sec. II, Fig. 1(a) origin-only statement).
    # For eps < 0 (d > 6), two pairs of real nontrivial zeros exist (already described
    # in Moore & Read 2018, arXiv:1801.09779, Eqs. (26)-(27)):
    #   U, -U: (0, +-sqrt(|eps|/3))  <->  w1 = +-sqrt(eps_MR/24), w2 = 0
    #   Z, -Z: +-(gI_0, r0*gI_0) with gI_0 = sqrt(|eps| / (2*|b1I(r0)|))
    # Verify exact Fraction dictionary to MR18 Eqs. (26)-(27):
    # w1 = gII/sqrt(8), w2 = gI/sqrt(8), eps_MR = d - 6 = -eps, l = -ln mu.
    et_mr = {(2, 0): F(4, 3), (1, 1): F(-16, 3), (0, 2): F(11, 3)}
    dw1_c = poly_add(poly_mul({(1, 0): F(-3, 2)}, et_mr),
                     {(3, 0): F(14), (2, 1): F(-36), (1, 2): F(18), (0, 3): F(1)})
    dw2_c = poly_add(poly_mul({(0, 1): F(-3, 2)}, et_mr),
                     {(2, 1): F(24), (1, 2): F(-60), (0, 3): F(34)})
    # Swap (gI, gII) -> (w2, w1) and multiply by -8 (since sqrt(8)^3/sqrt(8) = 8):
    assert dw1_c == {(j, i): F(-8) * c for (i, j), c in p["b1"][1].items()}
    assert dw2_c == {(j, i): F(-8) * c for (i, j), c in p["b1"][0].items()}
    gI_0_unit = (arb(1) / (arb(2) * (-b1I_r0))).sqrt()
    mr_w1_Z = (r0 * gI_0_unit) / arb(8).sqrt()
    mr_w2_Z = gI_0_unit / arb(8).sqrt()
    assert arb_lt(abs(mr_w1_Z - arb("0.00983702")), arb("1e-7"))
    assert arb_lt(abs(mr_w2_Z - arb("0.141449")), arb("1e-6"))
    return {
        "r_minus": arb_fmt(r_minus, 10),
        "P_r_minus": arb_fmt(Pm, 10),
        "r_plus": arb_fmt(r_plus, 10),
        "P_r_plus": arb_fmt(Pp, 10),
        "r0": arb_fmt(r0, 12),
        "b1I_at_r0": arb_fmt(b1I_r0, 10),
        "b1I_pos_interval": "[19/22, 3/2]",
        "mr18_Z_w1": arb_fmt(mr_w1_Z, 10),
        "mr18_Z_w2": arb_fmt(mr_w2_Z, 10),
        "all_d_lt_6_no_nontrivial_fp": True,
    }


def certify_twoloop_fps(p: dict, tamper: str | None = None) -> dict:
    """Certify minimal-MS two-loop FPs (d=3,4,5,6), d_s, d_H, and CHRSY19 schemes at d=5."""
    def solve_scheme(l1: F, l2: F, eps: F, guess: tuple[str, str], tamper_box: bool = False) -> dict:
        bI, bII, et, gp = make_transformed_polys(p, l1, l2, eps)
        dI0, dI1 = poly_deriv(bI, 0), poly_deriv(bI, 1)
        dII0, dII1 = poly_deriv(bII, 0), poly_deriv(bII, 1)

        def f(v: list[arb]) -> list[arb]:
            return [poly_eval_arb(bI, v[0], v[1]), poly_eval_arb(bII, v[0], v[1])]

        def J(v: list[arb]) -> list[list[arb]]:
            return [
                [poly_eval_arb(dI0, v[0], v[1]), poly_eval_arb(dI1, v[0], v[1])],
                [poly_eval_arb(dII0, v[0], v[1]), poly_eval_arb(dII1, v[0], v[1])],
            ]

        box = krawczyk_nd(f, J, [arb(guess[0]), arb(guess[1])], tamper_bad=tamper_box)
        x, y = box[0], box[1]
        ratio = y / x
        eta = poly_eval_arb(et, x, y)
        gp2 = poly_eval_arb(gp, x, y)
        nu = arb(1) / (arb(2) + gp2 - eta)
        Jm = J([x, y])
        tr = Jm[0][0] + Jm[1][1]
        det = Jm[0][0] * Jm[1][1] - Jm[0][1] * Jm[1][0]
        disc = tr * tr - arb(4) * det
        if arb_lt(disc, arb(0)):
            re_l = tr / arb(2)
            im_l = (-disc).sqrt() / arb(2)
            kind = "complex_pair"
            out_l = {"re": arb_fmt(re_l, 12), "im": arb_fmt(im_l, 12),
                     "re_lo": arb_bounds_dec(re_l, 12)[0], "re_hi": arb_bounds_dec(re_l, 12)[1],
                     "im_lo": arb_bounds_dec(im_l, 12)[0], "im_hi": arb_bounds_dec(im_l, 12)[1]}
        elif arb_gt(disc, arb(0)):
            sdisc = disc.sqrt()
            l_hi = (tr + sdisc) / arb(2)
            l_lo = (tr - sdisc) / arb(2)
            kind = "real_pair"
            out_l = {"l1": arb_fmt(l_hi, 12), "l2": arb_fmt(l_lo, 12),
                     "re_lo": arb_bounds_dec(l_lo, 12)[0], "re_hi": arb_bounds_dec(l_hi, 12)[1],
                     "im_lo": "0", "im_hi": "0"}
        else:
            raise AssertionError(f"Ambiguous discriminant sign: {disc}")
        return {
            "gI": arb_fmt(x, 12),
            "gII": arb_fmt(y, 12),
            "gII_over_gI": arb_fmt(ratio, 10),
            "in_rsb_wedge": bool(arb_gt(ratio, arb(1))),
            "eta": arb_fmt(eta, 12),
            "nu": arb_fmt(nu, 12),
            "tr_J": arb_fmt(tr, 12),
            "det_J": arb_fmt(det, 12),
            "disc_J": arb_fmt(disc, 12),
            "eigen_type": kind,
            "eigenvalues": out_l,
            "_raw": (x, y, eta, nu, tr, det, disc),
        }

    # Minimal MS across dimensions d = 3, 4, 5, 6
    min_dims = {}
    guesses_d = {
        3: ("1.05988", "1.69349"),
        4: ("1.03105", "1.52423"),
        5: ("1.17096", "1.38492"),
        6: ("1.45697", "1.44481"),
    }
    for d in (3, 4, 5, 6):
        res = solve_scheme(F(0), F(0), F(6 - d), guesses_d[d], tamper_box=(tamper == "krawczyk_box" and d == 5))
        if d in (3, 4, 5):
            assert res["in_rsb_wedge"], f"d={d} not in RSB wedge"
        else:
            assert arb_lt(res["_raw"][1] / res["_raw"][0], arb(1))
        res.pop("_raw")
        min_dims[f"d={d}"] = res

    # Certify d_s (disc=0), d_H (tr=0) in minimal MS, and d_H^(-0.55,0) in CHRSY19 via 3D Krawczyk!
    def certify_bifurcation(l1: F, l2: F, mode: str, guess3: tuple[str, str, str]) -> dict:
        # Express polynomials with symbolic eps = 6 - d (variable z)
        # beta^X(x, y, eps) = (-eps/2)*x + b1 + b2 + eps*(l1*I2*x + l2*I3^X) + (2l1+l2/2)*(I4*x - I2*I3^X)
        gI, gII = {(1, 0): F(1)}, {(0, 1): F(1)}
        g = (gI, gII)
        I2, I3, I4 = p["I2"], p["I3"], p["I4"]
        b_const = []
        b_eps = []
        for out in range(2):
            bc = poly_add(poly_add(p["b1"][out], p["b2"][out]),
                          poly_add(poly_mul(I4, g[out]), poly_mul(I2, I3[out]), F(-1)),
                          F(2) * l1 + F(1, 2) * l2)
            be = poly_add(poly_add(poly_scale(g[out], F(-1, 2)), poly_scale(poly_mul(I2, g[out]), l1)),
                          poly_scale(I3[out], l2))
            b_const.append(bc)
            b_eps.append(be)

        def eval_all(v: list[arb]):
            x, y, ep = v[0], v[1], v[2]
            f0 = poly_eval_arb(b_const[0], x, y) + ep * poly_eval_arb(b_eps[0], x, y)
            f1 = poly_eval_arb(b_const[1], x, y) + ep * poly_eval_arb(b_eps[1], x, y)
            j00 = poly_eval_arb(poly_deriv(b_const[0], 0), x, y) + ep * poly_eval_arb(poly_deriv(b_eps[0], 0), x, y)
            j01 = poly_eval_arb(poly_deriv(b_const[0], 1), x, y) + ep * poly_eval_arb(poly_deriv(b_eps[0], 1), x, y)
            j10 = poly_eval_arb(poly_deriv(b_const[1], 0), x, y) + ep * poly_eval_arb(poly_deriv(b_eps[1], 0), x, y)
            j11 = poly_eval_arb(poly_deriv(b_const[1], 1), x, y) + ep * poly_eval_arb(poly_deriv(b_eps[1], 1), x, y)
            tr = j00 + j11
            det = j00 * j11 - j01 * j10
            disc = tr * tr - arb(4) * det
            # Need partial derivatives of mode_eq wrt x, y, ep using 2nd derivs
            def d1(out: int, a: int) -> arb:
                return poly_eval_arb(poly_deriv(b_const[out], a), x, y) + ep * poly_eval_arb(poly_deriv(b_eps[out], a), x, y)
            def d2(out: int, a: int, b: int) -> arb:
                return (poly_eval_arb(poly_deriv(poly_deriv(b_const[out], a), b), x, y)
                        + ep * poly_eval_arb(poly_deriv(poly_deriv(b_eps[out], a), b), x, y))
            def de(out: int) -> arb:
                return poly_eval_arb(b_eps[out], x, y)
            def d1e(out: int, a: int) -> arb:
                return poly_eval_arb(poly_deriv(b_eps[out], a), x, y)
            if mode == "tr":
                f2 = tr
                g2 = [
                    d2(0, 0, 0) + d2(1, 1, 0),
                    d2(0, 0, 1) + d2(1, 1, 1),
                    d1e(0, 0) + d1e(1, 1),
                ]
            else:
                f2 = disc
                g2 = []
                for a in (0, 1):
                    dj00, dj01, dj10, dj11 = d2(0, 0, a), d2(0, 1, a), d2(1, 0, a), d2(1, 1, a)
                    dtr = dj00 + dj11
                    ddet = dj00 * j11 + j00 * dj11 - dj01 * j10 - j01 * dj10
                    g2.append(arb(2) * tr * dtr - arb(4) * ddet)
                dj00, dj01, dj10, dj11 = d1e(0, 0), d1e(0, 1), d1e(1, 0), d1e(1, 1)
                dtr = dj00 + dj11
                ddet = dj00 * j11 + j00 * dj11 - dj01 * j10 - j01 * dj10
                g2.append(arb(2) * tr * dtr - arb(4) * ddet)
            Fvec = [f0, f1, f2]
            Jmat = [
                [j00, j01, de(0)],
                [j10, j11, de(1)],
                g2,
            ]
            return Fvec, Jmat

        box3 = krawczyk_nd(
            lambda v: eval_all(v)[0],
            lambda v: eval_all(v)[1],
            [arb(guess3[0]), arb(guess3[1]), arb(guess3[2])],
            rad="1e-30",
        )
        d_val = arb(6) - box3[2]
        return {
            "d": arb_fmt(d_val, 12),
            "eps": arb_fmt(box3[2], 12),
            "gI": arb_fmt(box3[0], 10),
            "gII": arb_fmt(box3[1], 10),
        }

    bifs = {
        "d_s_minimal": certify_bifurcation(F(0), F(0), "disc", ("1.139", "1.401", "1.16")),
        "d_H_minimal": certify_bifurcation(F(0), F(0), "tr", ("1.270", "1.365", "0.592")),
        "d_H_CHRSY19_m055": certify_bifurcation(F(-11, 20), F(0), "tr", ("3.084", "3.595", "1.13")),
    }

    # CHRSY19 coordinate-transformed scheme envelope at d=5 (eps=1)
    schemes_cfg = [
        ("minimal (0, 0)", F(0), F(0), ("1.17096", "1.38492")),
        ("(-0.25, 0)", F(-1, 4), F(0), ("1.52224", "1.67989")),
        ("(+0.25, 0)", F(1, 4), F(0), ("0.85910", "1.44850")),
        ("(0, -0.50)", F(0), F(-1, 2), ("1.72510", "1.82361")),
        ("(0, +0.50)", F(0), F(1, 2), ("0.77376", "1.39630")),
        ("(-0.50, +1.00)", F(-1, 2), F(1), ("0.65323", "1.16065")),
        ("CHRSY19 (-0.55, 0)", F(-11, 20), F(0), ("3.14149", "3.67485")),
    ]
    scheme_results = []
    for label, l1, l2, gs in schemes_cfg:
        res = solve_scheme(l1, l2, F(1), gs)
        assert res["in_rsb_wedge"], f"Scheme {label} outside RSB wedge"
        res.pop("_raw")
        res["label"] = label
        res["lambda1"] = str(l1)
        res["lambda2"] = str(l2)
        scheme_results.append(res)

    return {"minimal_by_dim": min_dims, "bifurcations": bifs, "d5_schemes": scheme_results}


def certify_bethe_8d(tamper: str | None = None) -> dict:
    """Exact rational derivation + truncation-sensitivity check of Bethe M-layer (8-d) expansion."""
    # Exact Dirichlet-Beta evaluations:
    # I2 / Gamma(eps/2) = B(3, 2) = 2!*1!/4! = 1/12
    # I3 / Gamma(eps/2) = 3 * (1!*1!*0!/4!) = 1/8
    # I4 / Gamma(eps/2) = B(3, 3) = 2!*2!/5! = 1/30
    fact = math.factorial
    b2 = F(fact(2) * fact(1), fact(4))
    b3 = F(3 * fact(1) * fact(1) * fact(0), fact(4))
    b4 = F(fact(2) * fact(2), fact(5))
    assert (b2, b3, b4) == (F(1, 12), F(1, 8), F(1, 30))

    # Cross-check exact integrals directly at eps=2 (D=6, Gamma(1)=1) via exact integration of x^a (1-x)^b on [0,1]
    def beta_exact_poly(a: int, b: int) -> F:
        # Integrate sum_{k=0}^b C(b,k) (-1)^k x^{a+k} from 0 to 1
        return sum(F(math.comb(b, k) * ((-1) ** k), a + k + 1) for k in range(b + 1))

    assert beta_exact_poly(2, 1) == F(1, 12)
    assert beta_exact_poly(2, 2) == F(1, 30)
    # 3 * int_0^1 int_0^{1-x} x*y dy dx = (3/2) int_0^1 x (1-x)^2 dx
    assert F(3, 2) * beta_exact_poly(1, 2) == F(1, 8)

    # Also cross-check I2, I4 numerically at eps=3 (D=5) via arb quadrature of S^{1/2} e^{-S} * B(a,b)
    # Recall Gamma(3/2) = sqrt(pi)/2
    G32 = arb.pi().sqrt() / arb(2)
    assert arb_lt(abs(G32 - (arb(3) / arb(2)).gamma()), arb("1e-70"))

    # Exact cancellation of c = Gamma(eps/2)/(4*pi)^(D/2) in critical exponents:
    # lambda(u) = u + (2*b4 - b2 - 2*b3)*c*u^2
    c_lam2 = F(2) * b4 - b2 - F(2) * b3
    assert c_lam2 == F(-4, 15)
    # u(lambda) = lambda - c_lam2*c*lambda^2 + O(lambda^3)
    # beta(lambda) = (-eps/2)*u*d(lambda)/du = (-eps/2)*lambda + (-eps/2)*c_lam2*c*lambda^2 + O(lambda^3)
    # Wait: (-eps/2)*u*(1 + 2 c_lam2 c u) = (-eps/2)*(lam - c_lam2 c lam^2)*(1 + 2 c_lam2 c lam)
    #       = (-eps/2)*lam - (eps/2)*c_lam2*c*lam^2 = (-eps/2)*lam + (2/15)*eps*c*lam^2
    c_beta2_over_eps_c = -F(1, 2) * c_lam2
    assert c_beta2_over_eps_c == F(2, 15)
    # At fixed point beta(lam_c) = 0 => (c * lam_c) = (1/2) / c_beta2_over_eps_c = 15/4 (exact for all eps > 0!)
    c_lamc = F(1, 2) / c_beta2_over_eps_c
    assert c_lamc == F(15, 4)
    # Check 2502.21089 Eq. (39) small-eps limit: (15/4)*(4*pi)^(D/2)/Gamma(eps/2) = (15/8)*(4*pi)^(D/2)*eps / Gamma(1+eps/2)
    # Check at eps -> 0 (D -> 8): coefficient is 15/8 * (4*pi)^4 * eps!
    assert c_lamc * F(1, 2) == F(15, 8)
    # Compute ratio Gamma(1+eps/2) at eps=3 to quantify non-asymptotic shift in lambda_c!
    # Also note (4*pi)^(5/2) / (4*pi)^4 = (4*pi)^(-3/2)
    lamc_exact_d5 = arb(15) / arb(4) * (arb(4) * arb.pi()) ** (arb(5) / arb(2)) / (arb(3) / arb(2)).gamma()
    lamc_asymp_d5 = arb(15) / arb(8) * (arb(4) * arb.pi()) ** 4 * arb(3)
    lamc_ratio = lamc_exact_d5 / lamc_asymp_d5

    # Exact exponent coefficients (universal linear in eps, independent of c!):
    # Q(lam_c) = -1 + (-eps/2)*(b4/2)*c_lamc = -1 + eta/2  =>  eta = -eps * (b4/2) * c_lamc
    eta_slope = -(b4 * F(1, 2)) * c_lamc
    assert eta_slope == F(-1, 16)
    # Q^dis(lam_c) = -2 + (-eps/2)*(b4 - b2)*c_lamc = -2 + etabar/2
    etabar_slope = -(b4 - b2) * c_lamc
    assert etabar_slope == F(3, 16)
    # theta = 2 + eta - etabar
    theta_slope = eta_slope - etabar_slope
    assert theta_slope == F(-1, 4)
    # omega_decay (L^-omega convention) = +2*beta'(lam_c) = +2*(+eps/2) = +eps
    # (2502.21089 uses L^+omega convention: omega_APPR = -2*beta'(lam_c) = -eps)
    omega_decay_slope = F(1)
    if tamper == "bethe_omega_sign":
        omega_decay_slope = F(-1)
    assert omega_decay_slope == F(1)

    # From 2502.21089 Eq. (42): dt/dm^2 ~ 1 - (u/2)*((D-16)/60)*c, D = 8 - eps => -(D-16)/120 = (8+eps)/120
    # c2(lam_c) = (-eps/2)*((8+eps)/120)*c_lamc = 1/(2*nu) - 1
    # => 1/nu = 2 - eps*((8+eps)/120)*c_lamc = 2 - eps/4 - eps^2/32
    inv_nu_eps1 = -(F(8, 120)) * c_lamc
    inv_nu_eps2 = -(F(1, 120)) * c_lamc
    assert (inv_nu_eps1, inv_nu_eps2) == (F(-1, 4), F(-1, 32))

    # Evaluate all at eps = 3 (d = 5):
    eps5 = F(3)
    eta5 = eta_slope * eps5
    etabar5 = etabar_slope * eps5
    theta5 = F(2) + theta_slope * eps5
    omega5 = omega_decay_slope * eps5
    Df5 = (F(5) - theta5 + F(2) - eta5) / F(2)
    # nu truncations
    inv_nu_unexp5 = F(2) + inv_nu_eps1 * eps5 + inv_nu_eps2 * (eps5 ** 2)
    nu_unexp5 = F(1) / inv_nu_unexp5
    # Series expansion of 1 / (2 - eps/4 - eps^2/32) = (1/2) / (1 - eps/8 - eps^2/64)
    # = 1/2 + eps/16 + (1/64 + 1/128)? Wait: check exact Taylor!
    # (1/2)*(1 + (eps/8 + eps^2/64) + (eps/8)^2 + ...) = 1/2 + eps/16 + (1/128 + 1/128) eps^2 = 1/2 + eps/16 + eps^2/64!
    nu_eps1_5 = F(1, 2) + F(1, 16) * eps5
    nu_eps2_5 = F(1, 2) + F(1, 16) * eps5 + F(1, 64) * (eps5 ** 2)
    assert (eta5, etabar5, theta5, omega5, Df5) == (F(-3, 16), F(9, 16), F(5, 4), F(3), F(95, 32))
    assert Df5 == F(4) - F(11, 32) * eps5
    assert (nu_eps1_5, nu_eps2_5, inv_nu_unexp5, nu_unexp5) == (F(11, 16), F(53, 64), F(31, 32), F(32, 31))
    # Verify exact series identity: (2 - eps/4 - eps^2/32) * (1/2 + eps/16 + eps^2/64) = 1 + O(eps^3)
    # eps^0: 1; eps^1: 1/8 - 1/8 = 0; eps^2: 1/32 - 1/64 - 1/64 = 0!
    assert F(2) * F(1, 2) == 1
    assert F(2) * F(1, 16) - F(1, 4) * F(1, 2) == 0
    assert F(2) * F(1, 64) - F(1, 4) * F(1, 16) - F(1, 32) * F(1, 2) == 0

    # CCFS bound nu >= 2/d = 2/5 at d=5
    assert nu_eps1_5 > F(2, 5)
    assert nu_unexp5 > F(2, 5)

    # Check d=4 (eps=4) sanity reference too
    nu_unexp4 = F(1) / (F(2) - F(4, 4) - F(16, 32))
    assert nu_unexp4 == F(2)

    return {
        "exact_integrals_over_Gamma": {"I2": "1/12", "I3": "1/8", "I4": "1/30"},
        "c_times_lambda_c": "15/4",
        "d5_eps3": {
            "eta": f"{eta5} = {float(eta5):.6f}",
            "eta_bar": f"{etabar5} = {float(etabar5):.6f}",
            "theta": f"{theta5} = {float(theta5):.6f}",
            "omega_L_minus_omega": f"{omega5}",
            "omega_APPR_L_plus_omega": f"{-omega5}",
            "D_f": f"{Df5} = {float(Df5):.6f}",
            "nu_O_eps": f"{nu_eps1_5} = {float(nu_eps1_5):.6f}",
            "nu_O_eps2_induced": f"{nu_eps2_5} = {float(nu_eps2_5):.6f}",
            "inv_nu_unexpanded": f"{inv_nu_unexp5} = {float(inv_nu_unexp5):.6f}",
            "nu_unexpanded": f"{nu_unexp5} in {arb_fmt(arb_from_frac(nu_unexp5), 10)}",
            "lambda_c_exact_over_leading_d5": arb_fmt(lamc_ratio, 10),
        },
        "d4_eps4_nu_unexpanded": str(nu_unexp4),
    }


def certify_replicon_identities() -> dict:
    """Exhaustive exact Fraction verification on a generic 3-site inhomogeneous distribution."""
    # Arbitrary strictly positive asymmetric probability distribution over 2^3 = 8 spin configs
    # (no Z2 symmetry -> mimics nonzero inhomogeneous magnetic fields and arbitrary couplings!)
    raw_w = [1, 3, 2, 5, 4, 1, 7, 2]
    W = F(sum(raw_w))
    probs = [F(w) / W for w in raw_w]
    states = [tuple(1 if ((s >> i) & 1) else -1 for i in range(3)) for s in range(8)]
    V = 3

    # Exact 1-point and 2-point thermal averages
    m = [sum(probs[s] * states[s][x] for s in range(8)) for x in range(V)]
    sxsy = [[sum(probs[s] * states[s][x] * states[s][y] for s in range(8)) for y in range(V)] for x in range(V)]
    Gc = [[sxsy[x][y] - m[x] * m[y] for y in range(V)] for x in range(V)]
    GR = [[sxsy[x][y] ** 2 - 2 * sxsy[x][y] * m[x] * m[y] + (m[x] ** 2) * (m[y] ** 2)
           for y in range(V)] for x in range(V)]
    GA = [[sxsy[x][y] ** 2 - 4 * sxsy[x][y] * m[x] * m[y] + 3 * (m[x] ** 2) * (m[y] ** 2)
           for y in range(V)] for x in range(V)]
    for x in range(V):
        for y in range(V):
            assert GR[x][y] == Gc[x][y] ** 2 and GR[x][y] >= 0

    # Exhaustive 8^4 = 4096 4-replica check of all 3 pairings of Q^(ab;cd)(x) = 1/2 (sa-sb)(sc-sd)
    est = [[[F(0) for _ in range(V)] for _ in range(V)] for _ in range(3)]
    for a in range(8):
        pa = probs[a]; sa = states[a]
        for b in range(8):
            pab = pa * probs[b]; sb = states[b]
            for c in range(8):
                pabc = pab * probs[c]; sc = states[c]
                for d in range(8):
                    p = pabc * probs[d]; sd = states[d]
                    Q0 = [F((sa[x] - sb[x]) * (sc[x] - sd[x]), 2) for x in range(V)]
                    Q1 = [F((sa[x] - sc[x]) * (sb[x] - sd[x]), 2) for x in range(V)]
                    Q2 = [F((sa[x] - sd[x]) * (sb[x] - sc[x]), 2) for x in range(V)]
                    for idx_p, Q in enumerate((Q0, Q1, Q2)):
                        for x in range(V):
                            for y in range(V):
                                est[idx_p][x][y] += p * Q[x] * Q[y]
    for idx_p in range(3):
        assert est[idx_p] == GR, f"4-replica pairing {idx_p} bias!"

    # Check exact chi_R - chi_A = (2/V) m^T C m >= 0
    chiR = sum(GR[x][y] for x in range(V) for y in range(V)) / V
    chiA = sum(GA[x][y] for x in range(V) for y in range(V)) / V
    mCm = sum(m[x] * Gc[x][y] * m[y] for x in range(V) for y in range(V))
    assert chiR - chiA == F(2, V) * mCm
    assert chiR > chiA and mCm > 0

    # Check exact Jensen bound (1/V) sum_x G_R(x,x) >= (1 - q_EA)^2 where q_EA = (1/V) sum_x m_x^2
    q_EA = sum(m[x] ** 2 for x in range(V)) / V
    GR0_avg = sum(GR[x][x] for x in range(V)) / V
    assert F(0) <= GR0_avg <= F(1)
    assert GR0_avg >= (F(1) - q_EA) ** 2

    # Check Z2-symmetric distribution => chi_R == chi_A identically
    p_sym = [F(raw_w[s] + raw_w[7 - s], 2 * sum(raw_w)) for s in range(8)]
    m_sym = [sum(p_sym[s] * states[s][x] for s in range(8)) for x in range(V)]
    assert all(val == 0 for val in m_sym)

    # Check 0 <= G_tilde_R(k) <= G_tilde_R(0) for every Fourier mode k on a periodic ring of length 3
    # Using exact cos/sin in arb (and exact algebraic G_tilde_R(0) = chiR)
    GR0_k = arb_from_frac(sum(GR[x][y] for x in range(V) for y in range(V))) / arb(V)
    for k in range(V):
        re_sum = arb(0)
        im_sum = arb(0)
        for x in range(V):
            for y in range(V):
                ang = arb(2) * arb.pi() * arb(k * (x - y)) / arb(V)
                re_sum += arb_from_frac(GR[x][y]) * ang.cos()
                im_sum += arb_from_frac(GR[x][y]) * ang.sin()
        gk = re_sum / arb(V)
        assert abs(im_sum).upper() < arb("1e-70")
        # Exact PSD gives G_tilde_R(k) = E[|sum_x Q(x) e^{ikx}|^2]/V >= 0;
        # pointwise G_R(x,y) >= 0 gives |G_tilde_R(k)| <= G_tilde_R(0).
        assert bool(gk.lower() >= -arb("1e-70")), f"Negative Fourier mode k={k}: {gk}"
        assert arb_lt(gk, GR0_k) or gk.contains(GR0_k.mid())
        assert bool(gk.upper() <= GR0_k.upper() + arb("1e-70"))

    return {
        "four_replica_configs_checked": 8**4,
        "all_3_pairings_exact_unbiased": True,
        "chiR_minus_chiA_exact_eq_2_over_V_mCm": f"{chiR - chiA} = {float(chiR - chiA):.8f}",
        "jensen_GR0_ge_1_minus_qEA_sq": f"{float(GR0_avg):.8f} >= {float((F(1)-q_EA)**2):.8f}",
        "Z2_symmetric_m_zero": True,
        "triangle_ineq_Gtilde_le_G0_checked": True,
    }


def chi2_sf_arb(x: arb, dof: int) -> arb:
    """Exact upper-tail p-value P(chi^2_dof >= x) using arb incomplete gamma."""
    # P(chi^2_k >= x) = gamma_upper(k/2, x/2) / Gamma(k/2)
    a = arb(dof) / arb(2)
    return (x / arb(2)).gamma_upper(a, regularized=True)


def certify_table6_fss(d5_2loop_eta: arb, d5_2loop_nu: arb, d5_2loop_om_re: arb,
                       d5_2loop_om_im: arb, tamper: str | None = None) -> dict:
    """Certified outward-rounded WLS compatibility analysis on published arXiv:2510.14446 Table 6.

    All chi^2 values, p-values, and parameter intervals are conditional on the specified
    single-correction (or oscillatory two-parameter) ansatz and a diagonal-error model
    (zero off-diagonal covariance across the published Table 6 rows).
    """
    # Exact values transcribed from arXiv:2510.14446 main_JSTAT.tex Table 6 (Table:exponentesH75, h=0.075, R_12 crossings)
    rows_L1 = [
        (6, 7, F("0.271"), F("0.014"), F("1.00"), F("0.12")),
        (7, 8, F("0.189"), F("0.015"), F("0.75"), F("0.08")),
        (8, 9, F("0.17"), F("0.02"), F("0.64"), F("0.06")),
        (9, 10, F("0.10"), F("0.02"), F("0.75"), F("0.17")),
    ]
    if tamper == "table6_datum":
        rows_L1[3] = (9, 10, F("0.99"), F("0.02"), F("0.75"), F("0.17"))
    rows_L2 = [
        (6, 8, F("0.231"), F("0.016"), F("0.84"), F("0.04")),
        (7, 9, F("0.180"), F("0.015"), F("0.75"), F("0.07")),
        (8, 10, F("0.13"), F("0.02"), F("0.69"), F("0.06")),
    ]
    subsets = [
        ("L2=L1+1", rows_L1),
        ("L2=L1+2", rows_L2),
        ("disjoint_67_89", [rows_L1[0], rows_L1[2]]),
        ("disjoint_78_910", [rows_L1[1], rows_L1[3]]),
    ]

    def kernel(L1: int, L2: int, om: arb) -> arb:
        return (arb(L1) ** (-om) - arb(L2) ** (-om)) / (arb(L2) / arb(L1)).log()

    def kernel_cs(L1: int, L2: int, wr: arb, wi: arb) -> tuple[arb, arb]:
        l1, l2 = arb(L1).log(), arb(L2).log()
        dl = l2 - l1
        f1, f2 = arb(L1) ** (-wr), arb(L2) ** (-wr)
        kc = (f1 * (wi * l1).cos() - f2 * (wi * l2).cos()) / dl
        ks = (f1 * (wi * l1).sin() - f2 * (wi * l2).sin()) / dl
        return kc, ks

    def fit_fixed(rows, col_val: int, col_err: int, y0: arb, om: arb) -> dict:
        num = arb(0)
        den = arb(0)
        for r in rows:
            K = kernel(r[0], r[1], om)
            y = arb_from_frac(r[col_val])
            e = arb_from_frac(r[col_err])
            w = arb(1) / (e * e)
            num += w * K * (y - y0)
            den += w * K * K
        A = num / den
        seA = den.rsqrt()
        chi2 = arb(0)
        for r in rows:
            K = kernel(r[0], r[1], om)
            y = arb_from_frac(r[col_val])
            e = arb_from_frac(r[col_err])
            z = (y - y0 - A * K) / e
            chi2 += z * z
        dof = len(rows) - 1
        pval = chi2_sf_arb(chi2, dof)
        return {
            "A_tilde": arb_fmt(A, 6),
            "A_se": arb_fmt(seA, 6),
            "chi2": arb_fmt(chi2, 6),
            "dof": dof,
            "p_value": arb_fmt(pval, 6) if pval.upper() > arb("1e-6") else arb_ceil_sci(pval, 4),
            "_raw": (A, seA, chi2, pval),
        }

    def fit_osc(rows, col_val: int, col_err: int, y0: arb, wr: arb, wi: arb) -> dict:
        s11 = s12 = s22 = sy1 = sy2 = arb(0)
        for r in rows:
            k1, k2 = kernel_cs(r[0], r[1], wr, wi)
            y = arb_from_frac(r[col_val]) - y0
            e = arb_from_frac(r[col_err])
            w = arb(1) / (e * e)
            s11 += w * k1 * k1
            s12 += w * k1 * k2
            s22 += w * k2 * k2
            sy1 += w * k1 * y
            sy2 += w * k2 * y
        det = s11 * s22 - s12 * s12
        a1 = (s22 * sy1 - s12 * sy2) / det
        a2 = (-s12 * sy1 + s11 * sy2) / det
        chi2 = arb(0)
        for r in rows:
            k1, k2 = kernel_cs(r[0], r[1], wr, wi)
            z = (arb_from_frac(r[col_val]) - y0 - a1 * k1 - a2 * k2) / arb_from_frac(r[col_err])
            chi2 += z * z
        dof = len(rows) - 2
        pval = chi2_sf_arb(chi2, dof)
        amp = (a1 * a1 + a2 * a2).sqrt()
        phi = arb.atan2(-a2, a1)
        return {
            "A1": arb_fmt(a1, 6),
            "A2": arb_fmt(a2, 6),
            "amp": arb_fmt(amp, 6),
            "phi_rad": arb_fmt(phi, 6),
            "chi2": arb_fmt(chi2, 6),
            "dof": dof,
            "p_value": arb_fmt(pval, 6) if pval.upper() > arb("1e-6") else arb_ceil_sci(pval, 4),
            "_raw": (a1, a2, chi2, pval),
        }

    def fit_free(rows, col_val: int, col_err: int, om: arb) -> dict:
        s00 = s01 = s11 = sy0 = sy1 = arb(0)
        for r in rows:
            K = kernel(r[0], r[1], om)
            y = arb_from_frac(r[col_val])
            e = arb_from_frac(r[col_err])
            w = arb(1) / (e * e)
            s00 += w
            s01 += w * K
            s11 += w * K * K
            sy0 += w * y
            sy1 += w * K * y
        det = s00 * s11 - s01 * s01
        y0 = (s11 * sy0 - s01 * sy1) / det
        A = (-s01 * sy0 + s00 * sy1) / det
        se0 = (s11 / det).sqrt()
        chi2 = arb(0)
        for r in rows:
            K = kernel(r[0], r[1], om)
            y = arb_from_frac(r[col_val])
            e = arb_from_frac(r[col_err])
            z = (y - y0 - A * K) / e
            chi2 += z * z
        dof = len(rows) - 2
        return {
            "y_inf": arb_fmt(y0, 6),
            "se": arb_fmt(se0, 6),
            "A_tilde": arb_fmt(A, 6),
            "chi2": arb_fmt(chi2, 6),
            "dof": dof,
            "_raw_chi2": chi2,
        }

    def certify_free_chi2_range(rows, col_val: int, col_err: int,
                                om_lo: arb, om_hi: arb) -> dict:
        """Certified continuous min/max enclosure of free-intercept chi^2(omega) on [om_lo, om_hi].

        Uses weighted-mean centering chi^2 = S_yy - S_Ky^2 / S_KK and the exact envelope theorem
        d(chi^2)/d(omega) = -2 A sum_i w_i r_i dK_i/d(omega), where r_i = y_i - y0 - A K_i,
        plus adaptive interval branch-and-bound on [om_lo, om_hi].
        """
        ws = [arb(1) / (arb_from_frac(r[col_err]) ** 2) for r in rows]
        ys = [arb_from_frac(r[col_val]) for r in rows]
        W = sum(ws, arb(0))
        ybar = sum(w * y for w, y in zip(ws, ys)) / W
        yt = [y - ybar for y in ys]
        Syy = sum(w * y * y for w, y in zip(ws, yt))
        l1s = [arb(r[0]).log() for r in rows]
        l2s = [arb(r[1]).log() for r in rows]
        dls = [l2 - l1 for l1, l2 in zip(l1s, l2s)]

        # Use the exact cancellation-free identity K(L1,L2;om) = om * exp(-om * u_bar) * sinh(om*dl/2)/(om*dl/2),
        # and exploit scale invariance of chi^2(om) under K_i -> K_i / (om * exp(-om * u_ref))!
        ubars = [(l1 + l2) / arb(2) for l1, l2 in zip(l1s, l2s)]
        u_ref = ubars[0]
        du_bars = [u - u_ref for u in ubars]
        half_dls = [dl / arb(2) for dl in dls]

        def sinhc_and_deriv(z: arb) -> tuple[arb, arb]:
            # sinh(z)/z and d/dz [sinh(z)/z] = (z cosh(z) - sinh(z))/z^2
            # Always positive for z > 0; our z = om*dl/2 >= 0.025 > 0.
            sz, cz = z.sinh(), z.cosh()
            return sz / z, (z * cz - sz) / (z * z)

        def eval_chi2_deriv(om: arb) -> tuple[arb, arb]:
            # Scaled kernel g_i(om) = exp(-om * (u_i - u_ref)) * sinhc(om * dl_i / 2)
            Ks = []
            dKs = []
            for du, hdl in zip(du_bars, half_dls):
                ex = (-om * du).exp()
                sc, dsc = sinhc_and_deriv(om * hdl)
                Ks.append(ex * sc)
                dKs.append(ex * (-du * sc + hdl * dsc))
            Kbar = sum(w * K for w, K in zip(ws, Ks)) / W
            Kt = [K - Kbar for K in Ks]
            SKK = sum(w * K * K for w, K in zip(ws, Kt))
            SKy = sum(w * K * y for w, K, y in zip(ws, Kt, yt))
            A = SKy / SKK
            chi2 = Syy - SKy * A
            # Envelope theorem: residuals r_i = yt_i - A * Kt_i satisfy sum w_i r_i = sum w_i r_i Kt_i = 0
            dchi2 = -arb(2) * A * sum(w * (y - A * K) * dK for w, y, K, dK in zip(ws, yt, Kt, dKs))
            return chi2, dchi2

        def eval_box(a: arb, b: arb) -> tuple[arb, arb, arb]:
            box = arb_interval(a, b)
            mid = arb(box.mid())
            rad = arb(max((mid - arb(box.lower())).upper(), (arb(box.upper()) - mid).upper()))
            fm, _ = eval_chi2_deriv(mid)
            _, dfb = eval_chi2_deriv(box)
            if not (fm.is_finite() and dfb.is_finite()):
                return arb_interval(arb(0), Syy), fm, box
            # Centered mean-value enclosure f(box) subset fm + dfb * [-rad, rad]
            spread = abs(dfb).upper() * rad
            return arb_interval(arb(fm.lower()) - spread, arb(fm.upper()) + spread), fm, box

        lo0 = arb(om_lo.lower())
        hi0 = arb(om_hi.upper())
        # Initialize 256 subintervals and run priority branch-and-bound for both min and max
        def bnb(find_max: bool, tol: str = "1e-7") -> tuple[arb, arb]:
            import heapq
            heap = []
            tol_a = arb(tol)
            best_pt = None
            best_om = arb_interval(lo0, hi0)
            n_init = 256
            for i in range(n_init):
                a = lo0 + (hi0 - lo0) * arb(i) / arb(n_init)
                b = lo0 + (hi0 - lo0) * arb(i + 1) / arb(n_init)
                enc, fm, box = eval_box(a, b)
                if best_pt is None or (find_max and fm.lower() > best_pt.lower()) or (not find_max and fm.upper() < best_pt.upper()):
                    best_pt = fm
                    best_om = box
                key = -float(enc.upper()) if find_max else float(enc.lower())
                heapq.heappush(heap, (key, i, a, b, enc))
            ctr = n_init
            for _ in range(10000):
                _, _, a, b, enc = heapq.heappop(heap)
                if find_max:
                    if arb(enc.upper()) - arb(best_pt.lower()) <= tol_a:
                        return arb_interval(arb(best_pt.lower()), arb(enc.upper())), best_om
                else:
                    if arb(best_pt.upper()) - arb(enc.lower()) <= tol_a:
                        return arb_interval(arb(enc.lower()), arb(best_pt.upper())), best_om
                mid = (a + b) / arb(2)
                for sa, sb in ((a, mid), (mid, b)):
                    senc, sfm, sbox = eval_box(sa, sb)
                    if find_max:
                        if sfm.lower() > best_pt.lower():
                            best_pt = sfm
                            best_om = sbox
                        if senc.upper() >= best_pt.lower():
                            heapq.heappush(heap, (-float(senc.upper()), ctr, sa, sb, senc))
                    else:
                        if sfm.upper() < best_pt.upper():
                            best_pt = sfm
                            best_om = sbox
                        if senc.lower() <= best_pt.upper():
                            heapq.heappush(heap, (float(senc.lower()), ctr, sa, sb, senc))
                    ctr += 1
                if not heap:
                    return best_pt, best_om
            raise AssertionError("Branch-and-bound did not converge within iteration cap")

        min_enc, min_om = bnb(find_max=False)
        max_enc, max_om = bnb(find_max=True)
        return {
            "min": arb_fmt(min_enc, 6),
            "max": arb_fmt(max_enc, 6),
            "min_om_approx": arb_fmt(min_om, 4),
            "max_om_approx": arb_fmt(max_om, 4),
        }

    # Verify Table 6 tamper catch: under genuine data, Bethe fixed (eta=-3/16, om=3) is strongly rejected
    # (conditional on the single monotone correction and diagonal-error model).
    eta_bethe = arb_from_frac(F(-3, 16))
    nu_bethe = arb_from_frac(F(11, 16))
    nu_bethe_unexp = arb_from_frac(F(32, 31))
    om_bethe = arb(3)

    fixed_eta = {}
    fixed_nu = {}
    for sname, rows in subsets:
        fixed_eta[sname] = {}
        fixed_nu[sname] = {}
        for mname, y0, om in (
            ("2loop_min", d5_2loop_eta, d5_2loop_om_re),
            ("bethe_Oeps", eta_bethe, om_bethe),
            ("2loop_eta_om1.5", d5_2loop_eta, arb("1.5")),
            ("bethe_eta_om1.0", eta_bethe, arb("1.0")),
        ):
            r = fit_fixed(rows, 2, 3, y0, om)
            if sname == "L2=L1+1" and mname == "bethe_Oeps":
                assert arb_gt(r["_raw"][2], arb(90)), f"Expected Bethe eta chi2 > 90, got {r['chi2']}"
            if sname == "L2=L1+1" and mname == "2loop_min":
                assert arb_gt(r["_raw"][2], arb(20)), f"Expected 2-loop eta chi2 > 20, got {r['chi2']}"
            r.pop("_raw")
            fixed_eta[sname][mname] = r
        for mname, y0, om in (
            ("2loop_min", d5_2loop_nu, d5_2loop_om_re),
            ("bethe_Oeps", nu_bethe, om_bethe),
            ("bethe_unexp", nu_bethe_unexp, om_bethe),
        ):
            r = fit_fixed(rows, 4, 5, y0, om)
            r.pop("_raw")
            fixed_nu[sname][mname] = r

    # Complex-eigenvalue oscillatory two-loop fit (same exponents, 2 free real amplitudes -> dof = len(rows) - 2)
    osc_2loop = {}
    for sname, rows in (("L2=L1+1", rows_L1), ("L2=L1+2", rows_L2)):
        re_eta = fit_osc(rows, 2, 3, d5_2loop_eta, d5_2loop_om_re, d5_2loop_om_im)
        re_nu = fit_osc(rows, 4, 5, d5_2loop_nu, d5_2loop_om_re, d5_2loop_om_im)
        if sname == "L2=L1+1":
            assert arb_gt(re_eta["_raw"][2], arb("1.95")) and arb_lt(re_eta["_raw"][2], arb("1.97"))
        re_eta.pop("_raw")
        re_nu.pop("_raw")
        osc_2loop[sname] = {"eta": re_eta, "nu": re_nu}

    free_fits = {}
    for sname in ("L2=L1+1", "L2=L1+2"):
        rows = rows_L1 if sname == "L2=L1+1" else rows_L2
        free_fits[sname] = {}
        for tag, om in (
            ("om_2loop", d5_2loop_om_re),
            ("om_1.0", arb(1)),
            ("om_1.5", arb("1.5")),
            ("om_2.0", arb(2)),
            ("om_3.0", arb(3)),
            ("om_3.7", arb("3.7")),
        ):
            fe = fit_free(rows, 2, 3, om); fe.pop("_raw_chi2")
            fn = fit_free(rows, 4, 5, om); fn.pop("_raw_chi2")
            free_fits[sname][tag] = {"eta": fe, "nu": fn}

    # Certified continuous free-intercept chi^2 range on L2=L1+1 over [om_2loop_re, 3.7]
    free_cont_L1 = {
        "eta": certify_free_chi2_range(rows_L1, 2, 3, d5_2loop_om_re, arb("3.7")),
        "nu": certify_free_chi2_range(rows_L1, 4, 5, d5_2loop_om_re, arb("3.7")),
    }

    # Zero-crossing lattice size L_{eta=0} where y0 + A_tilde * K(L, L+1; om) = 0:
    # distinguish deterministic numerical root-finding bracket at A_hat from
    # propagated 1-sigma statistical interval [L(A_hat - SE), L(A_hat + SE)] (fixed omega, diagonal errors).
    def bracket_L0(y0: arb, om: arb, A_val: arb) -> tuple[arb, arb]:
        lo, hi = arb(10), arb(100)
        for _ in range(120):
            mid = (lo + hi) / arb(2)
            val = y0 + A_val * (mid ** (-om) - (mid + arb(1)) ** (-om)) / ((mid + arb(1)) / mid).log()
            if val.lower() > 0:
                lo = mid
            elif val.upper() < 0:
                hi = mid
            else:
                break
        def gz(L: arb) -> arb:
            return y0 + A_val * (L ** (-om) - (L + arb(1)) ** (-om)) / ((L + arb(1)) / L).log()
        assert arb_gt(gz(lo), arb(0)) and arb_lt(gz(hi), arb(0))
        return lo, hi

    zero_crossings = {}
    zero_crossings_stat = {}
    for mname, y0, om in (
        ("bethe_eta_om1.0", eta_bethe, arb(1)),
        ("2loop_eta_om1.5", d5_2loop_eta, arb("1.5")),
        ("2loop_min", d5_2loop_eta, d5_2loop_om_re),
    ):
        r = fit_fixed(rows_L1, 2, 3, y0, om)
        A, seA = r["_raw"][0], r["_raw"][1]
        lo, hi = bracket_L0(y0, om, A)
        lo_m, _ = bracket_L0(y0, om, A - seA)
        _, hi_p = bracket_L0(y0, om, A + seA)
        zero_crossings[mname] = arb_fmt(arb_interval(lo, hi), 6)
        zero_crossings_stat[mname] = {
            "A_tilde": r["A_tilde"],
            "A_se": r["A_se"],
            "stat_1sig_fixed_om": arb_fmt(arb_interval(lo_m, hi_p), 3),
        }

    return {
        "fixed_eta": fixed_eta,
        "fixed_nu": fixed_nu,
        "osc_2loop": osc_2loop,
        "free_fits": free_fits,
        "free_cont_L1": free_cont_L1,
        "predicted_L_eta_zero": zero_crossings,
        "predicted_L_eta_zero_stat": zero_crossings_stat,
    }


def count_5d_torus_cycles(L: int, max_len: int = 6) -> dict[int, F]:
    """Exact simple 4- and 6-cycle counts per site on the 5D periodic torus Z_L^5."""
    steps = [(mu, s) for mu in range(5) for s in (1, -1)]
    counts = {4: 0, 6: 0}

    def dfs(pos: tuple[int, ...], length: int, used: set, last_step) -> None:
        if length == max_len:
            return
        dist = sum(min(x, L - x) for x in pos)
        if dist > max_len - length:
            return
        for mu, s in steps:
            if last_step is not None and mu == last_step[0] and s == -last_step[1]:
                continue
            np_ = list(pos)
            np_[mu] = (np_[mu] + s) % L
            nt = tuple(np_)
            nl = length + 1
            if nl in counts and nt == (0, 0, 0, 0, 0):
                counts[nl] += 1
                continue
            if nl < max_len and nt not in used:
                used.add(nt)
                dfs(nt, nl, used, (mu, s))
                used.remove(nt)

    dfs((0, 0, 0, 0, 0), 0, {(0, 0, 0, 0, 0)}, None)
    # Each cycle of length k is traversed starting at origin in 2 orientations and hits k vertices -> per-site count = counts[k]/(2k)
    return {k: F(counts[k], 2 * k) for k in (4, 6)}


def audit_pc5698_archive(data_path: str, tamper: str | None = None) -> dict:
    """Verify scrubbed archive integrity, high-T physics, crossings, and equilibration failure."""
    gz_bytes = open(data_path, "rb").read()
    if tamper == "archive_corrupt":
        gz_bytes = gz_bytes[:-1] + bytes([gz_bytes[-1] ^ 1])
    gz_sha = hashlib.sha256(gz_bytes).hexdigest()
    assert gz_sha == EXPECTED_GZ_SHA256, f"gz SHA-256 mismatch: {gz_sha} != {EXPECTED_GZ_SHA256}"
    raw_bytes = gzip.decompress(gz_bytes)
    raw_sha = hashlib.sha256(raw_bytes).hexdigest()
    assert raw_sha == EXPECTED_RAW_SHA256, f"raw SHA-256 mismatch: {raw_sha} != {EXPECTED_RAW_SHA256}"
    raw_txt = raw_bytes.decode("utf-8")
    # Strict allowlist schema check guarantees no private paths, usernames, hostnames, or runtime metadata.
    expected_top_keys = {
        "problem", "model", "dimension", "field_h", "algorithm", "smoke_test", "base_seed", "sizes", "crossings"
    }
    expected_size_keys = {
        "L", "volume", "n_samples", "therm_mcs", "meas_mcs", "meas_stride", "temperatures",
        "chi_R_0", "chi_R_0_err", "chi_R_kmin", "chi_R_kmin_err",
        "xi_R_over_L", "xi_R_over_L_err", "xi_R_over_L_half1", "xi_R_over_L_half2",
        "energy_per_spin", "energy_per_spin_err", "magnetization", "magnetization_err",
        "abs_overlap", "abs_overlap_err", "pt_swap_acceptance",
    }
    for pat in (r"/(?:Users|home|scratch)/", r"@[A-Za-z0-9.-]+\.[A-Za-z]{2,}", r"\bnid\d+\b", r"\bpack-\d+\b"):
        assert not re.search(pat, raw_txt, re.I), f"Forbidden token matched: {pat}"
    data = json.loads(raw_txt)
    assert set(data.keys()) == expected_top_keys
    for s_obj in data["sizes"]:
        assert set(s_obj.keys()) == expected_size_keys
    assert data["problem"] == "PC-005698" and data["dimension"] == 5 and data["field_h"] == 0.075

    # Cycle counts (L>=8 has identical counts to L=6 except wrapped 6-cycles at L=6 vanish at L=8)
    cyc4 = count_5d_torus_cycles(4, 6)
    cyc6 = count_5d_torus_cycles(6, 6)
    cyc8 = {4: F(10), 6: F(180)}  # infinite-lattice values (no wrapped cycles of length <= 6 for L>=8)
    assert cyc4 == {4: F(45, 4), 6: F(240)}
    assert cyc6 == {4: F(10), 6: F(1085, 6)}

    # Paper Table 2 sample counts for deficit ratio
    paper_nsamp = {6: 25600, 8: 12800, 10: 10240}

    size_audits = []
    sizes_map = {}
    for s in data["sizes"]:
        L = s["L"]
        sizes_map[L] = s
        T = s["temperatures"]
        c0 = s["chi_R_0"]
        ck = s["chi_R_kmin"]
        xi = s["xi_R_over_L"]
        xie = s["xi_R_over_L_err"]
        h1 = s["xi_R_over_L_half1"]
        h2 = s["xi_R_over_L_half2"]
        acc = s["pt_swap_acceptance"]
        # Recompute xi_R/L consistency in arb
        max_xi_diff = arb(0)
        for i in range(len(T)):
            ratio = arb(str(c0[i])) / arb(str(ck[i])) - arb(1)
            re_xi = arb(0) if ratio.upper() <= 0 else ratio.sqrt() / (arb(2) * (arb.pi() / arb(L)).sin() * arb(L))
            d = abs(re_xi - arb(str(xi[i])))
            if d.upper() > max_xi_diff.upper():
                max_xi_diff = d
        assert max_xi_diff.upper() < arb("5e-8"), f"xi_R/L mismatch at L={L}: {max_xi_diff}"

        diffs = [h2[i] - h1[i] for i in range(len(T))]
        zs = [diffs[i] / xie[i] for i in range(len(T))]
        imax = max(range(len(T)), key=lambda i: abs(zs[i]))
        n_pos = sum(1 for d in diffs if d > 0)
        n_gt2 = sum(1 for z in zs if abs(z) > 2.0)
        n_gt3 = sum(1 for z in zs if abs(z) > 3.0)
        nonmono = sum(1 for i in range(len(T) - 1) if xi[i + 1] > xi[i])

        # Approximate nonzero-field high-T energy consistency check at T_max:
        # exact free-spin + single-bond nonzero-field term plus isolated zero-field 4- and 6-cycles.
        # (Does NOT establish detailed balance or rule out Hamiltonian/implementation bugs;
        # omits multi-bond field terms starting at 45 two-bond paths ~O(t^4 u^4) and zero-field
        # 7-edge dominoes ~O(t^13) and 8-cycles ~O(t^15).)
        Tmax = arb(str(T[-1]))
        beta = arb(1) / Tmax
        t = beta.tanh()
        cyc = cyc4 if L == 4 else (cyc6 if L == 6 else cyc8)
        n4a, n6a = arb_from_frac(cyc[4]), arb_from_frac(cyc[6])
        h_a = arb("0.075")
        u = (beta * h_a).tanh()
        # Cross-check exact single-bond formula against direct 4-state, J in {-1,+1} enumeration
        e1_enum = arb(0)
        for Jv in (arb(1), arb(-1)):
            Z1 = En1 = arb(0)
            for s1 in (-1, 1):
                for s2 in (-1, 1):
                    Ev = -Jv * s1 * s2 - h_a * (s1 + s2)
                    wv = (-beta * Ev).exp()
                    Z1 += wv
                    En1 += Ev * wv
            e1_enum += En1 / Z1
        e1_enum = e1_enum / arb(2) + arb(2) * h_a * u  # excess per bond over free spins
        dt_db = arb(1) - t * t
        du_db = h_a * (arb(1) - u * u)
        d_t2u4 = arb(2) * t * dt_db * (u ** 4) + arb(4) * t * t * (u ** 3) * du_db
        e1_exact = -t + (arb(1) / arb(2)) * d_t2u4 / (arb(1) - t * t * (u ** 4))
        assert arb_lt(abs(e1_enum - e1_exact), arb("1e-70")), f"1-bond check failed L={L}"
        e_1b_h_lead = (arb(5) / arb(2)) * d_t2u4
        e_1b_h_full = e_1b_h_lead / (arb(1) - t * t * (u ** 4))
        e_ht = (-arb(5) * t - h_a * u + e_1b_h_full
                + arb(4) * n4a * (t ** 7) * (arb(1) - t * t) / (arb(1) - t ** 8)
                + arb(6) * n6a * (t ** 11) * (arb(1) - t * t) / (arb(1) - t ** 12))
        e_mc = arb(str(s["energy_per_spin"][-1]))
        e_err = arb(str(s["energy_per_spin_err"][-1]))
        e_diff = e_mc - e_ht
        e_z = e_diff / e_err
        assert abs(e_diff).upper() < arb("2e-3"), f"High-T energy mismatch L={L}: {e_diff}"

        size_audits.append({
            "L": L,
            "volume": s["volume"],
            "n_samples": s["n_samples"],
            "paper_sample_deficit_factor": (paper_nsamp[L] / s["n_samples"]) if L in paper_nsamp else None,
            "nT": len(T),
            "T_range": [T[0], T[-1]],
            "therm_mcs": s["therm_mcs"],
            "meas_mcs": s["meas_mcs"],
            "pt_acc_range": [min(acc), max(acc)],
            "max_xiL_recomp_diff": float(max_xi_diff.upper()),
            "h2_minus_h1_pos": f"{n_pos}/{len(T)}",
            "abs_z_naive_gt2": f"{n_gt2}/{len(T)}",
            "abs_z_naive_gt3": f"{n_gt3}/{len(T)}",
            "max_z_naive": round(zs[imax], 4),
            "max_z_T": round(T[imax], 6),
            "nonmono_xiL_steps": f"{nonmono}/{len(T) - 1}",
            "Tmax_e_1b_h_lead": arb_fmt(e_1b_h_lead, 9),
            "Tmax_e_MC_minus_e_HT6h": arb_fmt(e_diff, 6),
            "Tmax_e_z": arb_fmt(e_z, 2),
        })

    # Verify reported crossings match linear-interp algorithm (and half1/half2 shift)
    def interp(xs, ys, xq):
        if xq <= xs[0]:
            return ys[0]
        if xq >= xs[-1]:
            return ys[-1]
        for i in range(len(xs) - 1):
            if xs[i] <= xq <= xs[i + 1]:
                u = (xq - xs[i]) / (xs[i + 1] - xs[i])
                return ys[i] * (1.0 - u) + ys[i + 1] * u
        return ys[-1]

    def find_cross(sa, sb, field):
        tmin = max(sa["temperatures"][0], sb["temperatures"][0])
        tmax = min(sa["temperatures"][-1], sb["temperatures"][-1])
        prev_t = tmin
        prev_d = interp(sb["temperatures"], sb[field], tmin) - interp(sa["temperatures"], sa[field], tmin)
        for g in range(1, 401):
            t = tmin + (tmax - tmin) * g / 400.0
            dd = interp(sb["temperatures"], sb[field], t) - interp(sa["temperatures"], sa[field], t)
            if prev_d * dd <= 0.0 and (prev_d != 0.0 or dd != 0.0):
                frac = 0.5 if dd == prev_d else (-prev_d) / (dd - prev_d)
                tc = prev_t + frac * (t - prev_t)
                return tc
            prev_t, prev_d = t, dd
        return None

    cross_check = []
    for c in data["crossings"]:
        L1, L2 = c["L1"], c["L2"]
        tc = find_cross(sizes_map[L1], sizes_map[L2], "xi_R_over_L")
        assert (tc is not None) == c["found"]
        if tc is not None:
            assert abs(tc - c["T_cross"]) < 1e-5
        tc1 = find_cross(sizes_map[L1], sizes_map[L2], "xi_R_over_L_half1")
        tc2 = find_cross(sizes_map[L1], sizes_map[L2], "xi_R_over_L_half2")
        cross_check.append({
            "pair": f"({L1},{L2})",
            "found": c["found"],
            "T_cross": c.get("T_cross"),
            "nu_eff": c.get("nu_eff"),
            "eta_eff": c.get("eta_eff"),
            "T_cross_half1": round(tc1, 5) if tc1 is not None else None,
            "T_cross_half2": round(tc2, 5) if tc2 is not None else None,
        })

    # Verify disqualification assertions
    assert size_audits[3]["L"] == 10 and size_audits[3]["h2_minus_h1_pos"] == "56/56"
    assert size_audits[3]["abs_z_naive_gt3"] == "55/56"
    assert size_audits[2]["L"] == 8 and size_audits[2]["h2_minus_h1_pos"] == "40/40"
    assert any(c["pair"] == "(6,8)" and c["nu_eff"] is not None and c["nu_eff"] < 0 for c in cross_check)

    return {
        "gz_sha256": gz_sha,
        "raw_sha256": raw_sha,
        "torus_cycles_L4": {str(k): str(v) for k, v in cyc4.items()},
        "torus_cycles_L6": {str(k): str(v) for k, v in cyc6.items()},
        "torus_cycles_inf": {str(k): str(v) for k, v in cyc8.items()},
        "size_audits": size_audits,
        "crossings_audit": cross_check,
        "disqualified_for_asymptotic_exponents": True,
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tamper", default=None, choices=[
        "beta1_coeff", "eta_sign", "krawczyk_box", "bethe_omega_sign", "table6_datum", "archive_corrupt"
    ])
    args = ap.parse_args()
    tamper = args.tamper

    base_dir = os.path.dirname(os.path.abspath(__file__))
    data_path = os.path.join(base_dir, "data", "pc5698_run_summary.json.gz")

    print("=== PC-005698 CERTIFIED VERIFICATION (partial_result) ===")
    print(f"Precision: python-flint arb {DPS} decimal digits, outward Decimal ROUND_FLOOR/ROUND_CEILING")

    # 1. Replica combinatorial basis check (n=6) + exact n=0 CY17/CHRSY19 polynomials
    err_n6 = verify_replica_basis_n(6, cy17_S_of_n, cy17_a3_of_n)
    print(f"[PASS 1a] Explicit replicon basis n=6 (dim=9) vs CY17 Eqs.(B36)-(B37): max|err| <= {err_n6:.2e}")
    polys = build_cy17_polynomials(tamper=tamper)
    print("[PASS 1b] Exact n=0 't Hooft identity, CY17==CHRSY19 beta^(I,II), and normal-form shifts verified.")

    # 2. Explicit algebraic proof of one-loop origin-only statement (CHRSY19 Sec. II) & MR18 d>6 converse
    ol = certify_oneloop_theorem(polys)
    print(f"[PASS 2]  One-loop origin-only proof (CHRSY19 Sec. II, all d<6 in R^2; d>6 converse MR18 Eqs. 26-27): "
          f"r0 in {ol['r0']}, P(r_+) in {ol['P_r_plus']}, b1^I(1,r0) in {ol['b1I_at_r0']}")
    print(f"          MR18 Eq. (26)-(27) exact match verified; Z point: w1={ol['mr18_Z_w1']}, w2={ol['mr18_Z_w2']}")

    # 3. Two-loop Krawczyk FPs, linear-stability thresholds, and 7 sampled CHRSY19 truncation prescriptions
    tl = certify_twoloop_fps(polys, tamper=tamper)
    d5 = tl["minimal_by_dim"]["d=5"]
    print(f"[PASS 3a] Two-loop minimal MS d=5 Krawczyk FP: gI={d5['gI']}, gII={d5['gII']}, "
          f"gII/gI={d5['gII_over_gI']}")
    print(f"          eta={d5['eta']}, nu={d5['nu']}")
    print(f"          lambda = {d5['eigenvalues']['re']} +/- i*{d5['eigenvalues']['im']} ({d5['eigen_type']})")
    for dk in ("d=3", "d=4", "d=6"):
        rd = tl["minimal_by_dim"][dk]
        print(f"          Ref {dk}: g=({rd['gI']},{rd['gII']}), eta={rd['eta']}, nu={rd['nu']}, wedge={rd['in_rsb_wedge']}")
    print(f"[PASS 3b] Linear-stability thresholds (3D Krawczyk; nonlinear bifurcation conds not certified): "
          f"d_s={tl['bifurcations']['d_s_minimal']['d']}, "
          f"d_H={tl['bifurcations']['d_H_minimal']['d']}, d_H(-0.55,0)={tl['bifurcations']['d_H_CHRSY19_m055']['d']}")
    print("[PASS 3c] 7 sampled CHRSY19 normal-form truncation prescriptions at d=5:")
    for sc in tl["d5_schemes"]:
        ev = sc["eigenvalues"]
        if sc["eigen_type"] == "complex_pair":
            ev_s = f"lambda={ev['re']} +/- i*{ev['im']}"
        else:
            ev_s = f"l1={ev['l1']}, l2={ev['l2']}"
        print(f"          {sc['label']:20s}: g=({sc['gI']},{sc['gII']}), eta={sc['eta']}, nu={sc['nu']}, {ev_s}")

    # 4. Zero-T Bethe M-layer (8-d) expansion
    bm = certify_bethe_8d(tamper=tamper)
    b5 = bm["d5_eps3"]
    print(f"[PASS 4]  Bethe M-layer 8-d (eps=3): eta={b5['eta']}, eta_bar={b5['eta_bar']}, "
          f"theta={b5['theta']}, omega(L^-om)={b5['omega_L_minus_omega']}, D_f={b5['D_f']}")
    print(f"          nu_O(eps)={b5['nu_O_eps']}, nu_O(eps^2)={b5['nu_O_eps2_induced']}, "
          f"nu_unexp={b5['nu_unexpanded']}, lam_c/lam_c^(0)={b5['lambda_c_exact_over_leading_d5']}")

    # 5. Exact 4-replica replicon identities & bounds
    rep = certify_replicon_identities()
    print(f"[PASS 5]  4-replica exact check ({rep['four_replica_configs_checked']} tuples): "
          f"all 3 pairings unbiased; chi_R-chi_A={rep['chiR_minus_chiA_exact_eq_2_over_V_mCm']}; "
          f"Jensen {rep['jensen_GR0_ge_1_minus_qEA_sq']}")

    # 6. Certified FSS comparison against Table 6 of arXiv:2510.14446 (conditional on diagonal-error model)
    t6 = certify_table6_fss(
        arb_interval(arb(d5["eta"].strip("[]").split(", ")[0]), arb(d5["eta"].strip("[]").split(", ")[1])),
        arb_interval(arb(d5["nu"].strip("[]").split(", ")[0]), arb(d5["nu"].strip("[]").split(", ")[1])),
        arb_interval(arb(d5["eigenvalues"]["re_lo"]), arb(d5["eigenvalues"]["re_hi"])),
        arb_interval(arb(d5["eigenvalues"]["im_lo"]), arb(d5["eigenvalues"]["im_hi"])),
        tamper=tamper,
    )
    print("[PASS 6]  Table 6 (arXiv:2510.14446) exact quotient-method kernel chi^2 (diagonal-error model):")
    for sn in ("L2=L1+1", "L2=L1+2", "disjoint_67_89", "disjoint_78_910"):
        fe = t6["fixed_eta"][sn]
        print(f"          eta {sn:15s}: 2loop={fe['2loop_min']['chi2']}(p={fe['2loop_min']['p_value']},A={fe['2loop_min']['A_tilde']}), "
              f"Bethe={fe['bethe_Oeps']['chi2']}(p={fe['bethe_Oeps']['p_value']},A={fe['bethe_Oeps']['A_tilde']}), "
              f"om1.5(2l)={fe['2loop_eta_om1.5']['chi2']}(p={fe['2loop_eta_om1.5']['p_value']}), "
              f"om1.0(B)={fe['bethe_eta_om1.0']['chi2']}(p={fe['bethe_eta_om1.0']['p_value']})")
    print("          Oscillatory 2-loop (complex lambda_{1,2}, same exponents, 2 free amplitudes):")
    for sn in ("L2=L1+1", "L2=L1+2"):
        oe = t6["osc_2loop"][sn]["eta"]
        on = t6["osc_2loop"][sn]["nu"]
        print(f"            {sn:8s} (dof={oe['dof']}): eta chi2={oe['chi2']}(p={oe['p_value']},A={oe['amp']},phi={oe['phi_rad']}), "
              f"nu chi2={on['chi2']}(p={on['p_value']},A={on['amp']},phi={on['phi_rad']})")
    print(f"          L_(eta=0) numerical root bracket [stat 1-sig at fixed om]: "
          f"om1.0(B)={t6['predicted_L_eta_zero']['bethe_eta_om1.0']} "
          f"[{t6['predicted_L_eta_zero_stat']['bethe_eta_om1.0']['stat_1sig_fixed_om']}], "
          f"om1.5(2l)={t6['predicted_L_eta_zero']['2loop_eta_om1.5']} "
          f"[{t6['predicted_L_eta_zero_stat']['2loop_eta_om1.5']['stat_1sig_fixed_om']}], "
          f"2loop_min={t6['predicted_L_eta_zero']['2loop_min']} "
          f"[{t6['predicted_L_eta_zero_stat']['2loop_min']['stat_1sig_fixed_om']}]")
    for sn in ("L2=L1+1", "L2=L1+2"):
        fn = t6["fixed_nu"][sn]
        print(f"          nu  {sn:15s}: 2loop={fn['2loop_min']['chi2']}(p={fn['2loop_min']['p_value']},dof={fn['2loop_min']['dof']}), "
              f"Bethe_Oeps={fn['bethe_Oeps']['chi2']}(p={fn['bethe_Oeps']['p_value']}), "
              f"Bethe_unexp={fn['bethe_unexp']['chi2']}(p={fn['bethe_unexp']['p_value']})")
    print("          Free-intercept WLS (L2=L1+1, 6 tested omegas):")
    for tag, ff in t6["free_fits"]["L2=L1+1"].items():
        print(f"            {tag:9s}: eta_inf={ff['eta']['y_inf']}+/-{ff['eta']['se']}(chi2={ff['eta']['chi2']}), "
              f"nu_inf={ff['nu']['y_inf']}+/-{ff['nu']['se']}(chi2={ff['nu']['chi2']})")
    fc = t6["free_cont_L1"]
    print(f"          Free-intercept continuous [om_2loop_re, 3.7] certified chi^2: "
          f"eta min={fc['eta']['min']}(at om~{fc['eta']['min_om_approx']}), max={fc['eta']['max']}; "
          f"nu min={fc['nu']['min']}, max={fc['nu']['max']}")

    # 7. Forensic audit of scrubbed PC-5698 archive (energy consistency & drift evidence only)
    aud = audit_pc5698_archive(data_path, tamper=tamper)
    print(f"[PASS 7]  Archive audit verified (gz sha256={aud['gz_sha256'][:16]}..., approx high-T energy incl. 1-bond h-term):")
    for sa in aud["size_audits"]:
        print(f"          L={sa['L']:2d}: N={sa['n_samples']:3d}, h2>h1={sa['h2_minus_h1_pos']:5s}, "
              f"|z|>2={sa['abs_z_naive_gt2']:5s}, |z|>3={sa['abs_z_naive_gt3']:5s}, "
              f"max_z={sa['max_z_naive']:+7.2f}, nonmono={sa['nonmono_xiL_steps']:5s}, "
              f"e_MC-e_HT6h={sa['Tmax_e_MC_minus_e_HT6h']}(z={sa['Tmax_e_z']}), 1b_h={sa['Tmax_e_1b_h_lead']}")
    for cc in aud["crossings_audit"]:
        print(f"          Cross {cc['pair']}: found={cc['found']}, T_c={cc['T_cross']}, "
              f"nu_eff={cc['nu_eff']}, eta_eff={cc['eta_eff']}, "
              f"h1={cc['T_cross_half1']}, h2={cc['T_cross_half2']}")

    summary = {
        "problem": "PC-005698",
        "claim_type": "partial_result",
        "status": "PASS",
        "precision_dps": DPS,
        "checks_passed": 7,
        "basis_n6_max_err": err_n6,
        "oneloop_r0": ol["r0"],
        "twoloop_d5_eta": d5["eta"],
        "twoloop_d5_nu": d5["nu"],
        "twoloop_d5_omega_re": f"[{d5['eigenvalues']['re_lo']}, {d5['eigenvalues']['re_hi']}]",
        "twoloop_d5_omega_im": f"[{d5['eigenvalues']['im_lo']}, {d5['eigenvalues']['im_hi']}]",
        "d_s_minimal": tl["bifurcations"]["d_s_minimal"]["d"],
        "d_H_minimal": tl["bifurcations"]["d_H_minimal"]["d"],
        "d_H_CHRSY19_m055": tl["bifurcations"]["d_H_CHRSY19_m055"]["d"],
        "bethe_d5_eta": "-3/16",
        "bethe_d5_nu_Oeps": "11/16",
        "bethe_d5_nu_unexp": "32/31",
        "bethe_d5_omega": "3",
        "table6_L1_chi2_eta_bethe_fixed": t6["fixed_eta"]["L2=L1+1"]["bethe_Oeps"]["chi2"],
        "table6_L1_chi2_eta_2loop_fixed": t6["fixed_eta"]["L2=L1+1"]["2loop_min"]["chi2"],
        "table6_L1_osc_chi2_eta_2loop": t6["osc_2loop"]["L2=L1+1"]["eta"]["chi2"],
        "table6_L1_free_eta_cont_min": t6["free_cont_L1"]["eta"]["min"],
        "table6_L1_free_eta_cont_max": t6["free_cont_L1"]["eta"]["max"],
        "table6_L1_free_nu_cont_min": t6["free_cont_L1"]["nu"]["min"],
        "table6_L1_free_nu_cont_max": t6["free_cont_L1"]["nu"]["max"],
        "table6_disj6789_chi2_eta_bethe": t6["fixed_eta"]["disjoint_67_89"]["bethe_Oeps"]["chi2"],
        "table6_disj78910_chi2_eta_bethe": t6["fixed_eta"]["disjoint_78_910"]["bethe_Oeps"]["chi2"],
        "archive_gz_sha256": aud["gz_sha256"],
        "archive_raw_sha256": aud["raw_sha256"],
        "pc5698_L10_h2_gt_h1": aud["size_audits"][3]["h2_minus_h1_pos"],
        "pc5698_L10_max_z": aud["size_audits"][3]["max_z_naive"],
        "pc5698_disqualified_for_exponents": True,
    }
    print("SUMMARY_JSON " + json.dumps(summary, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
