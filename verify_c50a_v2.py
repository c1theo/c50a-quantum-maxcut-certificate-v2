#!/usr/bin/env python3
"""Independent zero-float, zero-assert, ZERO-FRACTIONS pure-Python stdlib
verifier V2 for Constant 50a (Quantum Max Cut lower bound:
C_50a >= 156507/250000 = 0.626028).

Algorithmic orthogonality vs V1:
  - Pure arbitrary-precision Python int ONLY (bans `fractions` import completely!).
  - Binary dyadic fixed-point arithmetic (SHIFT = 96, COEFF_SHIFT = 104).
  - Stormer-Gauss 3-term arctan formula for pi = 4*(6*atan(1/8) + 2*atan(1/57) + atan(1/239)).
  - Base-3 halving (u = x / 3^K in [0, 1/2)) + alternating Taylor + K interval cubings for exp(-x).
  - 64-subinterval outward-rounded dyadic Horner positivity certificate for P_m(u) on [0, 1].
  - Pure-integer (num, den) Chebyshev l1 residual + opposite-endpoint Q_m(+1) > 0 check.
  - Binary dyadic Kummer incomplete-gamma series with stricter tail ratio < 1/4.
  - Opposite trig-Chebyshev recurrence order (steps a first, then b) + reverse Horner series.
  - Right-to-left stack adaptive pure-integer rational bisection from 1/3 down to -1.
  - Bit-operation 8x8 Z[i] Pauli D^2 = 6D, independent 4x4 Bell algebra, and 8x8 3-qubit
    commuting circuit matrix check at distinct Pythagorean angles (8,15,17) and (20,21,29).
"""

import argparse
import hashlib
import json
import sys


V2_SHIFT = 96
V2_ONE = 1 << V2_SHIFT
V2_CSHIFT = 104
V2_CONE = 1 << V2_CSHIFT
V2_DIFF_SHIFT = V2_CSHIFT - V2_SHIFT
V2_MAX_DEG_P = 4
V2_MAX_DEPTH = 44
V2_MAX_LEAVES = 60000


class V2AuditFailure(Exception):
    pass


def v2_require(cond, msg):
    if not cond:
        raise V2AuditFailure(msg)


def v2_ban_float(s):
    raise V2AuditFailure("JSON float literal rejected: " + repr(s))


def v2_ban_const(s):
    raise V2AuditFailure("JSON non-finite constant rejected: " + repr(s))


def v2_ban_dup(pairs):
    d = {}
    for k, v in pairs:
        v2_require(k not in d, "Duplicate JSON key rejected: " + repr(k))
        d[k] = v
    return d


def v2_read_json(path):
    with open(path, "rb") as f:
        raw = f.read()
    digest = hashlib.sha256(raw).hexdigest()
    obj = json.loads(
        raw.decode("utf-8"),
        parse_float=v2_ban_float,
        parse_constant=v2_ban_const,
        object_pairs_hook=v2_ban_dup,
    )
    return obj, digest


# =============================================================================
# Pure-integer exact rational pair (num, den) with den > 0 and gcd(|num|, den)=1
# =============================================================================

def v2_gcd(a, b):
    if a < 0:
        a = -a
    if b < 0:
        b = -b
    while b:
        a, b = b, a % b
    return a


def v2_qnorm(n, d):
    v2_require(d != 0, "Zero denominator in rational pair")
    if d < 0:
        n = -n
        d = -d
    if n == 0:
        return (0, 1)
    g = v2_gcd(n, d)
    return (n // g, d // g)


def v2_qadd(a, b):
    return v2_qnorm(a[0] * b[1] + b[0] * a[1], a[1] * b[1])


def v2_qsub(a, b):
    return v2_qnorm(a[0] * b[1] - b[0] * a[1], a[1] * b[1])


def v2_qmul(a, b):
    return v2_qnorm(a[0] * b[0], a[1] * b[1])


def v2_qabs(a):
    return (-a[0], a[1]) if a[0] < 0 else a


def v2_qlt(a, b):
    return a[0] * b[1] < b[0] * a[1]


def v2_qle(a, b):
    return a[0] * b[1] <= b[0] * a[1]


def v2_qgt(a, b):
    return a[0] * b[1] > b[0] * a[1]


def v2_qge(a, b):
    return a[0] * b[1] >= b[0] * a[1]


def v2_qeq(a, b):
    return a[0] * b[1] == b[0] * a[1]


def v2_parse_q(obj, label):
    v2_require(isinstance(obj, list) and len(obj) == 2, label + ": expected [num, den]")
    n, d = obj[0], obj[1]
    v2_require(isinstance(n, int) and not isinstance(n, bool), label + ": num must be int")
    v2_require(isinstance(d, int) and not isinstance(d, bool) and d > 0, label + ": den must be pos int")
    return v2_qnorm(n, d)


def v2_parse_pint(x, label):
    v2_require(isinstance(x, int) and not isinstance(x, bool) and x > 0, label + ": expected pos int")
    return x


# =============================================================================
# Binary dyadic outward-rounded interval arithmetic
# =============================================================================

def v2_q_to_lo(q, sh=V2_SHIFT):
    return (q[0] << sh) // q[1]


def v2_q_to_hi(q, sh=V2_SHIFT):
    return ((q[0] << sh) + q[1] - 1) // q[1]


def v2_q_to_iv(q, sh=V2_SHIFT):
    return (v2_q_to_lo(q, sh), v2_q_to_hi(q, sh))


def v2_dmul_lo(a, b, sh=V2_SHIFT):
    return (a * b) >> sh


def v2_dmul_hi(a, b, sh=V2_SHIFT):
    mask = (1 << sh) - 1
    return (a * b + mask) >> sh


def v2_isqrt_int(n):
    v2_require(isinstance(n, int) and n >= 0, "v2_isqrt_int negative input")
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) >> 1)
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            return x
        x = y


def v2_iv_plus(a, b):
    return (a[0] + b[0], a[1] + b[1])


def v2_iv_minus(a, b):
    return (a[0] - b[1], a[1] - b[0])


def v2_iv_prod_nn(a, b, sh=V2_SHIFT):
    v2_require(a[0] >= 0 and b[0] >= 0, "v2_iv_prod_nn negative input")
    mask = (1 << sh) - 1
    return ((a[0] * b[0]) >> sh, (a[1] * b[1] + mask) >> sh)


def v2_iv_prod_gen(a, b, sh=V2_SHIFT):
    p1 = a[0] * b[0]
    p2 = a[0] * b[1]
    p3 = a[1] * b[0]
    p4 = a[1] * b[1]
    lo = p1
    if p2 < lo:
        lo = p2
    if p3 < lo:
        lo = p3
    if p4 < lo:
        lo = p4
    hi = p1
    if p2 > hi:
        hi = p2
    if p3 > hi:
        hi = p3
    if p4 > hi:
        hi = p4
    mask = (1 << sh) - 1
    return (lo >> sh, (hi + mask) >> sh)


def v2_iv_scale_q(a, q):
    n, d = q[0], q[1]
    if n >= 0:
        return ((a[0] * n) // d, (a[1] * n + d - 1) // d)
    return ((a[1] * n) // d, (a[0] * n + d - 1) // d)


def v2_iv_div_pint(a, d):
    v2_require(d > 0, "v2_iv_div_pint non-pos divisor")
    return (a[0] // d, (a[1] + d - 1) // d)


def v2_iv_square(a, sh=V2_SHIFT):
    mask = (1 << sh) - 1
    if a[0] >= 0:
        return ((a[0] * a[0]) >> sh, (a[1] * a[1] + mask) >> sh)
    if a[1] <= 0:
        return ((a[1] * a[1]) >> sh, (a[0] * a[0] + mask) >> sh)
    m = -a[0] if -a[0] > a[1] else a[1]
    return (0, (m * m + mask) >> sh)


def v2_iv_sqrt_d(a, sh=V2_SHIFT):
    v2_require(a[0] >= 0 and a[1] >= a[0], "v2_iv_sqrt_d domain error")
    lo = v2_isqrt_int(a[0] << sh)
    t = a[1] << sh
    r = v2_isqrt_int(t)
    hi = r if r * r == t else r + 1
    return (lo, hi)


def v2_iv_recip_pos(a, sh=V2_SHIFT):
    v2_require(a[0] > 0 and a[1] >= a[0], "v2_iv_recip_pos non-pos interval")
    one2 = 1 << (2 * sh)
    return (one2 // a[1], (one2 + a[0] - 1) // a[0])


def v2_atan_series_iv(q, terms, sh):
    one = 1 << sh
    lo_s = 0
    hi_s = 0
    q2 = q * q
    qp = q
    k = 0
    while k < terms:
        den = (2 * k + 1) * qp
        t_lo = one // den
        t_hi = (one + den - 1) // den
        if (k & 1) == 0:
            lo_s += t_lo
            hi_s += t_hi
        else:
            lo_s -= t_hi
            hi_s -= t_lo
        qp *= q2
        k += 1
    den_n = (2 * terms + 1) * qp
    tail_hi = (one + den_n - 1) // den_n
    if (terms & 1) == 0:
        return (lo_s, hi_s + tail_hi)
    return (lo_s - tail_hi, hi_s)


def v2_stormer_pi_iv(sh=V2_CSHIFT):
    # Stormer-Gauss 3-term formula: pi = 4*(6*atan(1/8) + 2*atan(1/57) + atan(1/239))
    a8 = v2_atan_series_iv(8, 30, sh)
    a57 = v2_atan_series_iv(57, 16, sh)
    a239 = v2_atan_series_iv(239, 12, sh)
    lo = 4 * (6 * a8[0] + 2 * a57[0] + a239[0])
    hi = 4 * (6 * a8[1] + 2 * a57[1] + a239[1])
    return (lo, hi)


def v2_exp_neg_base3_iv(x_iv, sh=V2_SHIFT):
    # Orthogonal base-3 argument reduction u = x / 3^K in [0, 1/2)
    # + degree-37/36 alternating Taylor + K interval cubings y -> y^3.
    v2_require(x_iv[0] >= 0 and x_iv[1] >= x_iv[0], "v2_exp_neg_base3_iv negative x")
    one = 1 << sh
    if x_iv[1] == 0:
        return (one, one)
    half = one >> 1
    k_red = 0
    pow3 = 1
    while x_iv[1] >= half * pow3:
        pow3 *= 3
        k_red += 1
    u_lo = x_iv[0] // pow3
    u_hi = (x_iv[1] + pow3 - 1) // pow3
    v2_require(u_hi < one, "v2_exp_neg_base3_iv reduction failed")
    mask = one - 1

    # Lower bound S_37(u_hi)
    lo_val = one
    p_lo = one
    p_hi = one
    fac = 1
    n = 1
    while n <= 37:
        fac *= n
        p_lo = (p_lo * u_hi) >> sh
        p_hi = (p_hi * u_hi + mask) >> sh
        if (n & 1) == 1:
            lo_val -= (p_hi + fac - 1) // fac
        else:
            lo_val += p_lo // fac
        n += 1
    if lo_val < 0:
        lo_val = 0

    # Upper bound S_36(u_lo)
    hi_val = one
    q_lo = one
    q_hi = one
    fac = 1
    n = 1
    while n <= 36:
        fac *= n
        q_lo = (q_lo * u_lo) >> sh
        q_hi = (q_hi * u_lo + mask) >> sh
        if (n & 1) == 1:
            hi_val -= q_lo // fac
        else:
            hi_val += (q_hi + fac - 1) // fac
        n += 1
    if hi_val > one:
        hi_val = one
    v2_require(lo_val <= hi_val, "v2_exp_neg_base3_iv inverted interval")

    iv = (lo_val, hi_val)
    i = 0
    while i < k_red:
        sq = v2_iv_prod_nn(iv, iv, sh)
        iv = v2_iv_prod_nn(sq, iv, sh)
        i += 1
    return iv


# =============================================================================
# Section 1: Independent Bit-Op Z[i] Quantum Operator & Circuit Checks
# =============================================================================

def v2_zi_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def v2_zi_mul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def v2_bit_pauli_op(n_qubits, ops):
    # Build 2^n x 2^n Z[i] matrix directly from single-qubit bit action:
    # ops[q] in {'I', 'X', 'Y', 'Z'} where qubit 0 is MSB.
    dim = 1 << n_qubits
    M = [[(0, 0) for _ in range(dim)] for _ in range(dim)]
    col = 0
    while col < dim:
        row = col
        amp = (1, 0)
        q = 0
        while q < n_qubits:
            bit_pos = n_qubits - 1 - q
            b = (col >> bit_pos) & 1
            op = ops[q]
            if op == "X":
                row ^= (1 << bit_pos)
            elif op == "Y":
                row ^= (1 << bit_pos)
                amp = v2_zi_mul(amp, (0, 1) if b == 0 else (0, -1))
            elif op == "Z":
                if b == 1:
                    amp = (-amp[0], -amp[1])
            q += 1
        M[row][col] = amp
        col += 1
    return M


def v2_madd(A, B):
    n = len(A)
    return [[v2_zi_add(A[i][j], B[i][j]) for j in range(n)] for i in range(n)]


def v2_mmul(A, B):
    n = len(A)
    out = [[(0, 0) for _ in range(n)] for _ in range(n)]
    i = 0
    while i < n:
        j = 0
        while j < n:
            s = (0, 0)
            k = 0
            while k < n:
                s = v2_zi_add(s, v2_zi_mul(A[i][k], B[k][j]))
                k += 1
            out[i][j] = s
            j += 1
        i += 1
    return out


def v2_check_triangle_8x8():
    D = v2_bit_pauli_op(3, ("I", "I", "I"))
    D = [[(3 * D[i][j][0], 0) for j in range(8)] for i in range(8)]
    for p0, p1 in ((0, 1), (0, 2), (1, 2)):
        for ch in ("X", "Y", "Z"):
            ops = ["I", "I", "I"]
            ops[p0] = ch
            ops[p1] = ch
            D = v2_madd(D, v2_bit_pauli_op(3, tuple(ops)))
    # Hermiticity
    i = 0
    while i < 8:
        j = 0
        while j < 8:
            v2_require(D[i][j] == (D[j][i][0], -D[j][i][1]), "V2 D not Hermitian")
            j += 1
        i += 1
    D2 = v2_mmul(D, D)
    i = 0
    while i < 8:
        j = 0
        while j < 8:
            v2_require(D2[i][j] == (6 * D[i][j][0], 6 * D[i][j][1]), "V2 D^2 != 6D")
            j += 1
        i += 1
    tr = sum(D[k][k][0] for k in range(8))
    v2_require(tr == 24, "V2 tr(D) != 24")


def v2_check_bell_4x4():
    U = [
        [(0, 0), (1, 0), (-1, 0), (0, 0)],
        [(1, 0), (0, 0), (0, 0), (1, 0)],
        [(1, 0), (0, 0), (0, 0), (-1, 0)],
        [(0, 0), (1, 0), (1, 0), (0, 0)],
    ]
    Ud = [[(U[j][i][0], -U[j][i][1]) for j in range(4)] for i in range(4)]
    I4 = v2_bit_pauli_op(2, ("I", "I"))
    XX = v2_bit_pauli_op(2, ("X", "X"))
    YY = v2_bit_pauli_op(2, ("Y", "Y"))
    ZZ = v2_bit_pauli_op(2, ("Z", "Z"))
    H2 = [[(I4[i][j][0] - XX[i][j][0] - YY[i][j][0] - ZZ[i][j][0],
            I4[i][j][1] - XX[i][j][1] - YY[i][j][1] - ZZ[i][j][1]) for j in range(4)] for i in range(4)]
    H2b = v2_mmul(v2_mmul(U, H2), Ud)
    i = 0
    while i < 4:
        j = 0
        while j < 4:
            exp = (8, 0) if (i == 0 and j == 0) else (0, 0)
            v2_require(H2b[i][j] == exp, "V2 Bell H2 mismatch")
            j += 1
        i += 1
    Z1 = v2_bit_pauli_op(2, ("Z", "I"))
    Z2 = v2_bit_pauli_op(2, ("I", "Z"))
    X1 = v2_bit_pauli_op(2, ("X", "I"))
    X2 = v2_bit_pauli_op(2, ("I", "X"))
    Y1 = v2_bit_pauli_op(2, ("Y", "I"))
    Y2 = v2_bit_pauli_op(2, ("I", "Y"))
    Zpb = v2_mmul(v2_mmul(U, v2_madd(Z1, Z2)), Ud)
    Zmb = v2_mmul(v2_mmul(U, [[v2_zi_add(Z1[r][c], (-Z2[r][c][0], -Z2[r][c][1])) for c in range(4)] for r in range(4)]), Ud)
    Xmb = v2_mmul(v2_mmul(U, [[v2_zi_add(X1[r][c], (-X2[r][c][0], -X2[r][c][1])) for c in range(4)] for r in range(4)]), Ud)
    Xpb = v2_mmul(v2_mmul(U, v2_madd(X1, X2)), Ud)
    Y1b = v2_mmul(v2_mmul(U, Y1), Ud)
    Y2b = v2_mmul(v2_mmul(U, Y2), Ud)
    v2_require(Zpb[1][2] == (4, 0) and Zpb[2][1] == (4, 0), "V2 Z1+Z2 Bell mismatch")
    v2_require(Zmb[0][3] == (4, 0) and Zmb[3][0] == (4, 0), "V2 Z1-Z2 Bell mismatch")
    v2_require(Xmb[0][2] == (-4, 0) and Xmb[2][0] == (-4, 0), "V2 X1-X2 Bell mismatch")
    v2_require(Xpb[1][3] == (4, 0) and Xpb[3][1] == (4, 0), "V2 X1+X2 Bell mismatch")
    for r in range(4):
        for c in range(4):
            v2_require(Y1b[r][c][0] == 0 and Y2b[r][c][0] == 0, "V2 Y1/Y2 real part nonzero")


def v2_check_3qubit_circuit_distinct_angles():
    # Distinct Pythagorean half-angles vs V1:
    #   theta_a/2: cos=15/17, sin=8/17 -> cos(a)=161/289, sin(a)=240/289
    #   theta_b/2: cos=21/29, sin=20/29 -> cos(b)=41/841, sin(b)=840/841
    I8 = v2_bit_pauli_op(3, ("I", "I", "I"))
    YYI = v2_bit_pauli_op(3, ("Y", "Y", "I"))
    IYY = v2_bit_pauli_op(3, ("I", "Y", "Y"))
    Ga = [[v2_zi_add((15 * I8[i][j][0], 15 * I8[i][j][1]), v2_zi_mul((0, 8), YYI[i][j])) for j in range(8)] for i in range(8)]
    Gb = [[v2_zi_add((21 * I8[i][j][0], 21 * I8[i][j][1]), v2_zi_mul((0, 20), IYY[i][j])) for j in range(8)] for i in range(8)]
    v2_require(v2_mmul(Ga, Gb) == v2_mmul(Gb, Ga), "V2 3q gates do not commute")
    G = v2_mmul(Ga, Gb)
    psi = [G[i][0] for i in range(8)]
    den = (17 * 29) * (17 * 29)

    def exp_q(ops):
        M = v2_bit_pauli_op(3, ops)
        s = (0, 0)
        for i in range(8):
            mv = (0, 0)
            for j in range(8):
                mv = v2_zi_add(mv, v2_zi_mul(M[i][j], psi[j]))
            s = v2_zi_add(s, v2_zi_mul((psi[i][0], -psi[i][1]), mv))
        v2_require(s[1] == 0, "V2 non-real Pauli expectation")
        return v2_qnorm(s[0], den)

    ca = (161, 289)
    sa = (240, 289)
    cb = (41, 841)
    sb = (840, 841)
    v2_require(v2_qeq(exp_q(("Z", "Z", "I")), cb), "V2 3q <ZZI> mismatch")
    v2_require(v2_qeq(exp_q(("X", "Y", "I")), (-sa[0], sa[1])), "V2 3q <XYI> mismatch")
    v2_require(v2_qeq(exp_q(("Y", "X", "I")), v2_qmul((-sa[0], sa[1]), cb)), "V2 3q <YXI> mismatch")
    v2_require(v2_qeq(exp_q(("Z", "I", "Z")), v2_qmul(ca, cb)), "V2 3q <ZIZ> mismatch")
    v2_require(v2_qeq(exp_q(("X", "I", "X")), v2_qmul(sa, sb)), "V2 3q <XIX> mismatch")
    v2_require(v2_qeq(exp_q(("Y", "I", "Y")), (0, 1)), "V2 3q <YIY> != 0")
    v2_require(v2_qeq(exp_q(("X", "I", "Y")), (0, 1)), "V2 3q <XIY> != 0")
    v2_require(v2_qeq(exp_q(("Y", "I", "X")), (0, 1)), "V2 3q <YIX> != 0")


# =============================================================================
# Section 2: Dyadic Horner Positivity, Pure-Int Chebyshev, Kummer & MH Series
# =============================================================================

def v2_certify_poly_pos_dyadic_horner(P_qs, label):
    # Orthogonal to V1's Bernstein certificate: partition u in [0, 1] into 64
    # exact dyadic subintervals [m/64, (m+1)/64] and certify outward-rounded
    # dyadic Horner enclosure P([u_lo, u_hi]).lo > 0 on every subinterval!
    d = len(P_qs) - 1
    v2_require(0 <= d <= V2_MAX_DEG_P, label + ": degree out of range")
    P_ivs = [v2_q_to_iv(c, V2_SHIFT) for c in P_qs]
    n_sub = 64
    step = V2_ONE >> 6
    m = 0
    while m < n_sub:
        u_iv = (m * step, (m + 1) * step)
        acc = P_ivs[d]
        j = d - 1
        while j >= 0:
            acc = v2_iv_plus(v2_iv_prod_gen(acc, u_iv, V2_SHIFT), P_ivs[j])
            j -= 1
        v2_require(acc[0] > 0, label + ": dyadic Horner positivity failed at bin " + str(m))
        m += 1


def v2_cheb_prod_q(a, b):
    out = [(0, 1)] * (len(a) + len(b) - 1)
    half = (1, 2)
    i = 0
    while i < len(a):
        ai = a[i]
        if ai[0] != 0:
            j = 0
            while j < len(b):
                bj = b[j]
                if bj[0] != 0:
                    h = v2_qmul(v2_qmul(ai, bj), half)
                    out[i + j] = v2_qadd(out[i + j], h)
                    diff = i - j if i >= j else j - i
                    out[diff] = v2_qadd(out[diff], h)
                j += 1
        i += 1
    return out


def v2_poly_to_cheb_q(P_qs):
    u_c = [(1, 2), (1, 2)]
    acc = [(0, 1)]
    upow = [(1, 1)]
    for cf in P_qs:
        if len(acc) < len(upow):
            acc.extend([(0, 1)] * (len(upow) - len(acc)))
        k = 0
        while k < len(upow):
            acc[k] = v2_qadd(acc[k], v2_qmul(cf, upow[k]))
            k += 1
        upow = v2_cheb_prod_q(upow, u_c)
    return acc


def v2_certify_shell_cheb_q(P_qs, Q_qs, delta_q, label):
    v2_certify_poly_pos_dyadic_horner(P_qs, label)
    v2_require(len(Q_qs) >= 1, label + ": empty Q_cheb")
    v2_require(v2_qgt(delta_q, (0, 1)) and v2_qle(delta_q, (1, 4)), label + ": delta out of (0, 1/4]")
    # Opposite endpoint vs V1: check Q(+1) = sum_k q_k > 0!
    q_p1 = (0, 1)
    for qk in Q_qs:
        q_p1 = v2_qadd(q_p1, qk)
    v2_require(v2_qgt(q_p1, (0, 1)), label + ": Q(+1) <= 0")
    P_c = v2_poly_to_cheb_q(P_qs)
    u_c = [(1, 2), (1, 2)]
    uP2 = v2_cheb_prod_q(u_c, v2_cheb_prod_q(P_c, P_c))
    D_c = list(uP2)
    if len(D_c) < 2:
        D_c.extend([(0, 1)] * (2 - len(D_c)))
    D_c[0] = v2_qadd(D_c[0], (1, 2))
    D_c[1] = v2_qsub(D_c[1], (1, 2))
    R_c = v2_cheb_prod_q(v2_cheb_prod_q(Q_qs, Q_qs), D_c)
    R_c[0] = v2_qsub(R_c[0], (1, 1))
    l1 = (0, 1)
    for x in R_c:
        l1 = v2_qadd(l1, v2_qabs(x))
    v2_require(v2_qle(l1, delta_q), label + ": pure-int Chebyshev l1 residual exceeds delta")


def v2_kummer_cdf_iv(d, R_q, sqrt_2_over_pi_iv, sh=V2_CSHIFT):
    one = 1 << sh
    if R_q is None:
        if (d & 1) == 0:
            val = 1
            m = 1
            while m <= d + 1:
                val *= m
                m += 2
            return (val << sh, val << sh)
        q = (d + 1) >> 1
        fac = 1
        i = 1
        while i <= q:
            fac *= i
            i += 1
        mult = fac << q
        return (mult * sqrt_2_over_pi_iv[0], mult * sqrt_2_over_pi_iv[1])

    v2_require(v2_qgt(R_q, (0, 1)), "Non-positive shell radius")
    R_iv = v2_q_to_iv(R_q, sh)
    R2_q = v2_qmul(R_q, R_q)
    xi_q = v2_qmul(R2_q, (1, 2))
    xi_iv = v2_q_to_iv(xi_q, sh)
    exp_mxi = v2_exp_neg_base3_iv(xi_iv, sh)

    if (d & 1) == 0:
        r_pow = (one, one)
        i = 0
        while i < d + 3:
            r_pow = v2_iv_prod_nn(r_pow, R_iv, sh)
            i += 1
        pref = v2_iv_prod_nn(v2_iv_prod_nn(sqrt_2_over_pi_iv, exp_mxi, sh), r_pow, sh)
        R2_iv = v2_q_to_iv(R2_q, sh)
        term = v2_iv_div_pint((one, one), d + 3)
        s_iv = term
        n = 0
        while True:
            den_n = d + 2 * n + 5
            nxt = v2_iv_div_pint(v2_iv_prod_nn(term, R2_iv, sh), den_n)
            # Stricter tail ratio < 1/4 vs V1's < 1/2
            if 4 * R2_q[0] < den_n * R2_q[1]:
                r_num = R2_q[0]
                r_den = den_n * R2_q[1] - r_num
                tail_hi = (term[1] * r_num + r_den - 1) // r_den
                if tail_hi <= 2 or n >= 280:
                    s_iv = (s_iv[0], s_iv[1] + tail_hi)
                    break
            s_iv = v2_iv_plus(s_iv, nxt)
            term = nxt
            n += 1
            v2_require(n < 520, "V2 Kummer even failed to converge")
        return v2_iv_prod_nn(pref, s_iv, sh)

    q = (d + 1) >> 1
    xi_pow = (one, one)
    i = 0
    while i < q + 1:
        xi_pow = v2_iv_prod_nn(xi_pow, xi_iv, sh)
        i += 1
    pref = v2_iv_prod_nn(sqrt_2_over_pi_iv, exp_mxi, sh)
    pref = (pref[0] << q, pref[1] << q)
    pref = v2_iv_prod_nn(pref, xi_pow, sh)
    term = v2_iv_div_pint((one, one), q + 1)
    s_iv = term
    n = 0
    while True:
        den_n = q + n + 2
        nxt = v2_iv_div_pint(v2_iv_prod_nn(term, xi_iv, sh), den_n)
        if 4 * xi_q[0] < den_n * xi_q[1]:
            r_num = xi_q[0]
            r_den = den_n * xi_q[1] - r_num
            tail_hi = (term[1] * r_num + r_den - 1) // r_den
            if tail_hi <= 2 or n >= 280:
                s_iv = (s_iv[0], s_iv[1] + tail_hi)
                break
        s_iv = v2_iv_plus(s_iv, nxt)
        term = nxt
        n += 1
        v2_require(n < 520, "V2 Kummer odd failed to converge")
    return v2_iv_prod_nn(pref, s_iv, sh)


def v2_trig_table_ab_swapped(max_a, max_b, max_k, pi_iv, sh=V2_CSHIFT):
    # Orthogonal recurrence order vs V1: steps a first (for b in {0, 1}), then steps b!
    half_steps = (max_a >> 1) + (max_b >> 1)
    k_lim = max_k + half_steps + 2
    tbl = {}
    k = 0
    while k <= k_lim:
        tbl[(0, 0, k)] = v2_iv_div_pint(pi_iv, 2) if k == 0 else (0, 0)
        tbl[(1, 0, k)] = v2_q_to_iv(v2_qnorm(1, 1 - 4 * k * k), sh)
        sgn = 1 if (k & 1) == 0 else -1
        tbl[(0, 1, k)] = v2_q_to_iv(v2_qnorm(sgn, 1 - 4 * k * k), sh)
        if (k & 1) == 1:
            tbl[(1, 1, k)] = (0, 0)
        else:
            tbl[(1, 1, k)] = v2_q_to_iv(v2_qnorm(1, 2 * (1 - k * k)), sh)
        k += 1

    # Step a first for b0 in (0, 1)
    for b0 in (0, 1):
        a = 0
        while a + 2 <= max_a:
            rem_k = max_k + (max_b >> 1) + ((max_a - a - 2) >> 1) + 2
            k = 0
            while k <= rem_k:
                km = k - 1 if k >= 1 else 1
                c0 = tbl[(a, b0, k)]
                cm = tbl[(a, b0, km)]
                cp = tbl[(a, b0, k + 1)]
                tbl[(a + 2, b0, k)] = ((2 * c0[0] - cm[1] - cp[1]) >> 2, (2 * c0[1] - cm[0] - cp[0] + 3) >> 2)
                k += 1
            a += 1

    # Step b next for all a in 0..max_a
    b = 0
    while b + 2 <= max_b:
        rem_k = max_k + ((max_b - b - 2) >> 1) + 2
        a = 0
        while a <= max_a:
            k = 0
            while k <= rem_k:
                km = k - 1 if k >= 1 else 1
                c0 = tbl[(a, b, k)]
                cm = tbl[(a, b, km)]
                cp = tbl[(a, b, k + 1)]
                tbl[(a, b + 2, k)] = ((2 * c0[0] + cm[0] + cp[0]) >> 2, (2 * c0[1] + cm[1] + cp[1] + 3) >> 2)
                k += 1
            a += 1
        b += 1
    return tbl


def v2_comb(n, k):
    if k < 0 or k > n:
        return 0
    if k > n - k:
        k = n - k
    num = 1
    den = 1
    i = 1
    while i <= k:
        num *= (n - k + i)
        den *= i
        i += 1
    return num // den


def v2_hermite(n):
    if n == 0:
        return {0: 1}
    if n == 1:
        return {1: 1}
    p2 = {0: 1}
    p1 = {1: 1}
    m = 1
    while m < n:
        cur = {}
        for pw, cf in p1.items():
            cur[pw + 1] = cur.get(pw + 1, 0) + cf
        for pw, cf in p2.items():
            cur[pw] = cur.get(pw, 0) - m * cf
        p2 = p1
        p1 = {pw: cf for pw, cf in cur.items() if cf != 0}
        m += 1
    return p1


def v2_laguerre(p, alpha):
    out = {}
    fac = 1
    j = 0
    while j <= p:
        if j > 0:
            fac *= j
        sgn = 1 if (j & 1) == 0 else -1
        out[j] = v2_qnorm(sgn * v2_comb(p + alpha, p - j), fac)
        j += 1
    return out


def v2_map_mh_series(radii_qs, shells_q, k_max, sqrt_2_over_pi_iv, trig_tbl, sh=V2_CSHIFT):
    M = len(shells_q)
    v2_require(len(radii_qs) == M - 1, "V2 radii count mismatch")
    i = 0
    while i < len(radii_qs):
        v2_require(v2_qgt(radii_qs[i], (0, 1)), "V2 non-pos radius")
        if i > 0:
            v2_require(v2_qgt(radii_qs[i], radii_qs[i - 1]), "V2 radii not increasing")
        i += 1

    rad_cdf = [[v2_kummer_cdf_iv(d, rq, sqrt_2_over_pi_iv, sh) for d in range(k_max + 1)] for rq in radii_qs]
    cdf_inf = [v2_kummer_cdf_iv(d, None, sqrt_2_over_pi_iv, sh) for d in range(k_max + 1)]
    rad_sh = []
    m = 0
    while m < M:
        row = []
        d = 0
        while d <= k_max:
            hi_c = cdf_inf[d] if m == M - 1 else rad_cdf[m][d]
            lo_c = (0, 0) if m == 0 else rad_cdf[m - 1][d]
            df = v2_iv_minus(hi_c, lo_c)
            if df[0] < 0:
                df = (0, df[1])
            v2_require(df[1] >= 0, "V2 negative shell radial weight")
            row.append(df)
            d += 1
        rad_sh.append(row)
        m += 1

    j_plain_c = {}
    j_P_c = {}

    def get_plain(m_idx, a_pw, b_pw):
        key = (m_idx, a_pw, b_pw)
        if key in j_plain_c:
            return j_plain_c[key]
        _, Q_q, del_q = shells_q[m_idx]
        acc = (0, 0)
        k = 0
        while k < len(Q_q):
            if Q_q[k][0] != 0:
                acc = v2_iv_plus(acc, v2_iv_scale_q(trig_tbl[(a_pw, b_pw, k)], Q_q[k]))
            k += 1
        v2_require(acc[0] >= 0, "V2 negative J_plain")
        lo_q = v2_qsub((1, 1), del_q)
        hi_q = v2_qadd((1, 1), del_q)
        res = ((acc[0] * lo_q[0]) // lo_q[1], (acc[1] * hi_q[0] + hi_q[1] - 1) // hi_q[1])
        j_plain_c[key] = res
        return res

    def get_P(m_idx, a_pw, b_pw):
        key = (m_idx, a_pw, b_pw)
        if key in j_P_c:
            return j_P_c[key]
        P_q, Q_q, del_q = shells_q[m_idx]
        acc = (0, 0)
        j = 0
        while j < len(P_q):
            pj = P_q[j]
            if pj[0] != 0:
                b_j = b_pw + 2 * j
                sub = (0, 0)
                k = 0
                while k < len(Q_q):
                    if Q_q[k][0] != 0:
                        sub = v2_iv_plus(sub, v2_iv_scale_q(trig_tbl[(a_pw, b_j, k)], Q_q[k]))
                    k += 1
                acc = v2_iv_plus(acc, v2_iv_scale_q(sub, pj))
            j += 1
        v2_require(acc[0] >= 0, "V2 negative J_P")
        lo_q = v2_qsub((1, 1), del_q)
        hi_q = v2_qadd((1, 1), del_q)
        res = ((acc[0] * lo_q[0]) // lo_q[1], (acc[1] * hi_q[0] + hi_q[1] - 1) // hi_q[1])
        j_P_c[key] = res
        return res

    He = [v2_hermite(n) for n in range(k_max + 1)]
    L0 = [v2_laguerre(p, 0) for p in range((k_max >> 1) + 1)]
    L1 = [v2_laguerre(p, 1) for p in range((k_max >> 1) + 1)]
    facts = [1]
    n = 1
    while n <= k_max + 1:
        facts.append(facts[-1] * n)
        n += 1

    def proj_mode(nz, p, mu, use_P):
        Lp = L0[p] if mu == 0 else L1[p]
        Hp = He[nz]
        tot = (0, 0)
        for h_pw, h_cf in Hp.items():
            for l_pw, l_cf in Lp.items():
                cf = v2_qmul(v2_qmul((h_cf, 1), l_cf), (1, 1 << l_pw))
                if cf[0] == 0:
                    continue
                r_pw = h_pw + 2 * l_pw + mu
                if use_P:
                    a_pw = 2 * l_pw + 1 + mu
                    b_pw = h_pw + 1
                else:
                    a_pw = 2 * l_pw + 2 + mu
                    b_pw = h_pw
                sh_s = (0, 0)
                m_idx = 0
                while m_idx < M:
                    ang = get_P(m_idx, a_pw, b_pw) if use_P else get_plain(m_idx, a_pw, b_pw)
                    sh_s = v2_iv_plus(sh_s, v2_iv_prod_nn(rad_sh[m_idx][r_pw], ang, sh))
                    m_idx += 1
                tot = v2_iv_plus(tot, v2_iv_scale_q(sh_s, cf))
        return tot

    c0 = [(0, 0)] * (k_max + 1)
    cTh = [(0, 0)] * (k_max + 1)
    k = 0
    while k <= k_max:
        if (k & 1) == 1:
            acc = (0, 0)
            p = 0
            while 2 * p <= k:
                nz = k - 2 * p
                if (nz & 1) == 1:
                    sq = v2_iv_square(proj_mode(nz, p, 0, True), sh)
                    acc = v2_iv_plus(acc, v2_iv_div_pint(sq, facts[nz]))
                p += 1
            p = 0
            while 2 * p + 1 <= k:
                nz = k - 1 - 2 * p
                if (nz & 1) == 0:
                    sq = v2_iv_square(proj_mode(nz, p, 1, False), sh)
                    acc = v2_iv_plus(acc, v2_iv_div_pint(sq, 2 * (p + 1) * facts[nz]))
                p += 1
            v2_require(acc[0] >= 0 and acc[1] >= acc[0], "V2 invalid c0 coeff")
            c0[k] = acc
            cTh[k] = (0, 0)
        else:
            acc = (0, 0)
            p = 0
            while 2 * p <= k:
                nz = k - 2 * p
                if (nz & 1) == 0:
                    sq = v2_iv_square(proj_mode(nz, p, 0, False), sh)
                    acc = v2_iv_plus(acc, v2_iv_div_pint(sq, facts[nz]))
                p += 1
            p = 0
            while 2 * p + 1 <= k:
                nz = k - 1 - 2 * p
                if (nz & 1) == 1:
                    sq = v2_iv_square(proj_mode(nz, p, 1, True), sh)
                    acc = v2_iv_plus(acc, v2_iv_div_pint(sq, 2 * (p + 1) * facts[nz]))
                p += 1
            v2_require(acc[0] >= 0 and acc[1] >= acc[0], "V2 invalid cTh coeff")
            cTh[k] = acc
            c0[k] = (0, 0)
        k += 1

    one_c = 1 << sh
    v2_require(sum(x[0] for x in c0) <= one_c, "V2 Parseval c0 violation")
    v2_require(sum(x[0] for x in cTh) <= one_c, "V2 Parseval cTh violation")
    mask_d = (1 << V2_DIFF_SHIFT) - 1
    c0_d = [(x[0] >> V2_DIFF_SHIFT, (x[1] + mask_d) >> V2_DIFF_SHIFT) for x in c0]
    cTh_d = [(x[0] >> V2_DIFF_SHIFT, (x[1] + mask_d) >> V2_DIFF_SHIFT) for x in cTh]
    rem0 = V2_ONE - sum(x[0] for x in c0_d)
    remTh = V2_ONE - sum(x[0] for x in cTh_d)
    v2_require(rem0 >= 0 and remTh >= 0, "V2 downscaled Parseval violation")
    return c0_d, cTh_d, rem0, remTh


def v2_cphi_series(k_max, pi_iv, sh=V2_CSHIFT):
    cPh = [(0, 0)] * (k_max + 1)
    rat = (1, 4)
    r = 0
    while 2 * r + 1 <= k_max:
        cPh[2 * r + 1] = v2_iv_scale_q(pi_iv, rat)
        rat = v2_qmul(rat, v2_qnorm((2 * r + 1) * (2 * r + 1), 4 * (r + 1) * (r + 2)))
        r += 1
    mask_d = (1 << V2_DIFF_SHIFT) - 1
    out = [(x[0] >> V2_DIFF_SHIFT, (x[1] + mask_d) >> V2_DIFF_SHIFT) for x in cPh]
    rem = V2_ONE - sum(x[0] for x in out)
    v2_require(rem >= 0, "V2 cPhi Parseval violation")
    return out, rem


def v2_check_anchors(pi_iv, sqrt_2_over_pi_iv, trig_tbl, sh=V2_CSHIFT):
    iso = [([(1, 1)], [(1, 1)], (1, 10 ** 14))]
    c0_i, cTh_i, _, _ = v2_map_mh_series([], iso, 4, sqrt_2_over_pi_iv, trig_tbl, sh)
    mask_d = (1 << V2_DIFF_SHIFT) - 1
    pi_d = (pi_iv[0] >> V2_DIFF_SHIFT, (pi_iv[1] + mask_d) >> V2_DIFF_SHIFT)
    inv_pi = v2_iv_recip_pos(pi_d, V2_SHIFT)
    e1 = v2_iv_scale_q(inv_pi, (8, 3))
    v2_require(c0_i[1][0] <= e1[1] and e1[0] <= c0_i[1][1], "V2 anchor c0[1] mismatch")
    e3 = v2_iv_scale_q(inv_pi, (4, 15))
    v2_require(c0_i[3][0] <= e3[1] and e3[0] <= c0_i[3][1], "V2 anchor c0[3] mismatch")
    pi2 = v2_iv_prod_nn(pi_d, pi_d, V2_SHIFT)
    eTh0 = v2_iv_div_pint(pi2, 16)
    v2_require(cTh_i[0][0] <= eTh0[1] and eTh0[0] <= cTh_i[0][1], "V2 anchor cTh[0] mismatch")
    mu1 = v2_kummer_cdf_iv(1, (1, 1), sqrt_2_over_pi_iv, sh)
    one_c = 1 << sh
    emh = v2_exp_neg_base3_iv((one_c >> 1, one_c >> 1), sh)
    rhs = v2_iv_prod_nn(sqrt_2_over_pi_iv, (2 * one_c - 3 * emh[1], 2 * one_c - 3 * emh[0]), sh)
    v2_require(mu1[0] <= rhs[1] and rhs[0] <= mu1[1], "V2 anchor mu1(1) mismatch")


# =============================================================================
# Section 3: Reverse-Horner Series & Right-to-Left Adaptive Bisection
# =============================================================================

def v2_eval_series_rev_horner(coeffs, rem_hi, parity, x_iv):
    # Reverse-Horner evaluation of sum c_k x^k (orthogonal to V1's forward power loop)
    x_lo, x_hi = x_iv[0], x_iv[1]
    k_max = len(coeffs) - 1
    # Verify parity zeros and nonnegativity
    last_same = 0
    k = 0
    while k <= k_max:
        if (k & 1) == parity:
            v2_require(coeffs[k][0] >= 0, "V2 negative series coeff")
            last_same = k
        else:
            v2_require(coeffs[k] == (0, 0), "V2 nonzero opposite-parity coeff")
        k += 1
    # Lower bound via reverse Horner at x_lo from last_same down to parity (step 2)
    x2_lo = v2_dmul_lo(x_lo, x_lo, V2_SHIFT)
    x2_hi = v2_dmul_hi(x_hi, x_hi, V2_SHIFT)
    acc_lo = coeffs[last_same][0]
    acc_hi = coeffs[last_same][1] + v2_dmul_hi(rem_hi, x2_hi, V2_SHIFT)
    k = last_same - 2
    while k >= parity:
        acc_lo = coeffs[k][0] + v2_dmul_lo(acc_lo, x2_lo, V2_SHIFT)
        acc_hi = coeffs[k][1] + v2_dmul_hi(acc_hi, x2_hi, V2_SHIFT)
        k -= 2
    if parity == 1:
        acc_lo = v2_dmul_lo(acc_lo, x_lo, V2_SHIFT)
        acc_hi = v2_dmul_hi(acc_hi, x_hi, V2_SHIFT)
    if acc_hi > V2_ONE:
        acc_hi = V2_ONE
    return (acc_lo, acc_hi)


def v2_cdf_unif_iv(t_iv, a_q, b_q):
    a_lo = v2_q_to_lo(a_q, V2_SHIFT)
    a_hi = v2_q_to_hi(a_q, V2_SHIFT)
    d = v2_qsub(b_q, a_q)
    if t_iv[0] <= a_hi:
        lo = 0
    else:
        lo = ((t_iv[0] - a_hi) * d[1]) // d[0]
        if lo > V2_ONE:
            lo = V2_ONE
    if t_iv[1] <= a_lo:
        hi = 0
    else:
        hi = ((t_iv[1] - a_lo) * d[1] + d[0] - 1) // d[0]
        if hi > V2_ONE:
            hi = V2_ONE
    if lo > hi:
        lo = hi
    return (lo, hi)


def v2_eval_exp_lo(comp, reg, s_lo_q, s_hi_q, f0_iv, fTh_iv, fPh_iv):
    lam = comp["lam"]
    a_q = comp["a"]
    b_q = comp["b"]
    sa2_q = comp["sa2"]
    ca2_q = comp["ca2"]
    sin2a_q = comp["sin2a"]

    if reg in ("R1a", "R1b"):
        # z = (-1 - 3s)/2
        z_lo_q = v2_qmul(v2_qsub((-1, 1), v2_qmul((3, 1), s_hi_q)), (1, 2))
        z_hi_q = v2_qmul(v2_qsub((-1, 1), v2_qmul((3, 1), s_lo_q)), (1, 2))
        z_iv = (v2_q_to_lo(z_lo_q, V2_SHIFT), v2_q_to_hi(z_hi_q, V2_SHIFT))
        omz_iv = (V2_ONE - z_iv[1], V2_ONE - z_iv[0])
        if omz_iv[0] < 0:
            omz_iv = (0, omz_iv[1])
        e1_iv = v2_exp_neg_base3_iv(v2_iv_scale_q(omz_iv, lam), V2_SHIFT)
        e2_iv = v2_iv_prod_nn(e1_iv, e1_iv, V2_SHIFT)

        f_1mz_hi = v2_cdf_unif_iv((V2_ONE - z_iv[0], V2_ONE - z_iv[0]), a_q, b_q)[1]
        p_free_lo = V2_ONE - f_1mz_hi
        zz_lo = e2_iv[0] + v2_dmul_lo(p_free_lo, V2_ONE - e2_iv[0], V2_SHIFT)

        p_act_lo = v2_cdf_unif_iv((z_iv[0], z_iv[0]), a_q, b_q)[0]
        p_both_lo = p_act_lo - f_1mz_hi
        if p_both_lo < 0:
            p_both_lo = 0
        xy_wt_lo = v2_dmul_lo(p_act_lo, e1_iv[0], V2_SHIFT) + v2_dmul_lo(p_both_lo, V2_ONE - e1_iv[0], V2_SHIFT)

        em2lz_hi = v2_exp_neg_base3_iv(v2_iv_scale_q((z_iv[0], z_iv[0]), v2_qmul((2, 1), lam)), V2_SHIFT)[1]
        arg_lo = V2_ONE - em2lz_hi
        if arg_lo < 0:
            arg_lo = 0
        sin_th_lo = v2_isqrt_int(arg_lo << V2_SHIFT)

        f_sum_lo = fTh_iv[0] + fPh_iv[0]
        v2_require(f0_iv[0] >= 0 and f_sum_lo >= 0, "V2 negative corr in R1")
        xy_t = v2_dmul_lo(v2_dmul_lo(xy_wt_lo, sin_th_lo, V2_SHIFT), f_sum_lo, V2_SHIFT)
        xy_lo = (xy_t * sin2a_q[0]) // sin2a_q[1]
        zz_term = v2_dmul_lo(zz_lo, f0_iv[0], V2_SHIFT)
        return (V2_ONE + zz_term + xy_lo) >> 1

    if reg == "R2":
        e2_lo = comp["e2_0"][0]
        t_hi_q = v2_qmul(v2_qadd((1, 1), v2_qmul((3, 1), s_hi_q)), (1, 4))
        p_xx_hi = v2_cdf_unif_iv(v2_q_to_iv(t_hi_q, V2_SHIFT), a_q, b_q)[1]
        n_xx_lo = (fPh_iv[0] * ca2_q[0]) // ca2_q[1] - (fTh_iv[1] * sa2_q[0] + sa2_q[1] - 1) // sa2_q[1]
        if n_xx_lo >= 0:
            pen_lo = 0
        else:
            mag_hi = v2_dmul_hi(v2_dmul_hi(p_xx_hi, V2_ONE - e2_lo, V2_SHIFT), -n_xx_lo, V2_SHIFT)
            pen_lo = -mag_hi
        return (V2_ONE + v2_dmul_lo(e2_lo, f0_iv[0], V2_SHIFT) + pen_lo) >> 1

    # R3
    e2_lo = comp["e2_0"][0]
    t_hi_q = v2_qmul(v2_qadd((1, 1), v2_qmul((3, 1), s_hi_q)), (1, 4))
    p_xx_hi = v2_cdf_unif_iv(v2_q_to_iv(t_hi_q, V2_SHIFT), a_q, b_q)[1]
    mag_n3_hi = ((fTh_iv[1] * sa2_q[0] + sa2_q[1] - 1) // sa2_q[1]
                 + (fPh_iv[1] * ca2_q[0] + ca2_q[1] - 1) // ca2_q[1])
    pen_hi = v2_dmul_hi(v2_dmul_hi(p_xx_hi, V2_ONE - e2_lo, V2_SHIFT), mag_n3_hi, V2_SHIFT)
    return (V2_ONE - f0_iv[1] - pen_hi) >> 1


def v2_eval_hyb_lo(comp, reg, s_lo_q, s_hi_q, f0_iv, fTh_iv, fPh_iv):
    e_comm_lo = v2_eval_exp_lo(comp, reg, s_lo_q, s_hi_q, f0_iv, fTh_iv, fPh_iv)
    if reg == "R3":
        return e_comm_lo
    c_q = comp["c_bl"]
    c2_q = v2_qmul(c_q, c_q)
    one_p_S = v2_qadd((1, 1), comp["S_bl"])
    ta_q = comp["tau_a"]
    tb_q = comp["tau_b"]

    if reg == "R1a":
        z_lo_q = v2_qmul(v2_qsub((-1, 1), v2_qmul((3, 1), s_hi_q)), (1, 2))
        z_hi_q = v2_qmul(v2_qsub((-1, 1), v2_qmul((3, 1), s_lo_q)), (1, 2))
        p1_iv = v2_cdf_unif_iv((v2_q_to_lo(z_lo_q, V2_SHIFT), v2_q_to_hi(z_hi_q, V2_SHIFT)), ta_q, tb_q)
        e_in_lo = ((V2_ONE + f0_iv[0]) * one_p_S[0]) // (2 * one_p_S[1])
        v0 = v2_dmul_lo(p1_iv[0], e_in_lo, V2_SHIFT) + v2_dmul_lo(V2_ONE - p1_iv[0], e_comm_lo, V2_SHIFT)
        v1 = v2_dmul_lo(p1_iv[1], e_in_lo, V2_SHIFT) + v2_dmul_lo(V2_ONE - p1_iv[1], e_comm_lo, V2_SHIFT)
        return v0 if v0 < v1 else v1

    if reg == "R1b":
        z_lo_q = v2_qmul(v2_qsub((-1, 1), v2_qmul((3, 1), s_hi_q)), (1, 2))
        omz_hi_q = v2_qsub((1, 1), z_lo_q)
        e1_lo = v2_exp_neg_base3_iv(v2_q_to_iv(v2_qmul(comp["lam"], omz_hi_q), V2_SHIFT), V2_SHIFT)[0]
        f_1mz_hi = v2_cdf_unif_iv(v2_q_to_iv(omz_hi_q, V2_SHIFT), comp["a"], comp["b"])[1]
        p_free_lo = V2_ONE - f_1mz_hi
        ec1_lo = e1_lo + v2_dmul_lo(p_free_lo, V2_ONE - e1_lo, V2_SHIFT)
        e3b_lo = (V2_ONE + (v2_dmul_lo(ec1_lo, f0_iv[0], V2_SHIFT) * c_q[0]) // c_q[1]) >> 1
        e3c_lo = (V2_ONE + (f0_iv[0] * c2_q[0]) // c2_q[1]) >> 1
        ec3_lo = e_comm_lo
        if e3b_lo < ec3_lo:
            ec3_lo = e3b_lo
        if e3c_lo < ec3_lo:
            ec3_lo = e3c_lo
        p2_lo = V2_ONE - v2_cdf_unif_iv(v2_q_to_iv(omz_hi_q, V2_SHIFT), ta_q, tb_q)[1]
        return ec3_lo + v2_dmul_lo(p2_lo, e_comm_lo - ec3_lo, V2_SHIFT)

    # R2
    e1_0_lo = comp["e1_0"][0]
    e3b_lo = (V2_ONE + (v2_dmul_lo(e1_0_lo, f0_iv[0], V2_SHIFT) * c_q[0]) // c_q[1]) >> 1
    e3c_lo = (V2_ONE + (f0_iv[0] * c2_q[0]) // c2_q[1]) >> 1
    out = e_comm_lo
    if e3b_lo < out:
        out = e3b_lo
    if e3c_lo < out:
        out = e3c_lo
    return out


def v2_eval_leaf_margin(reg, s_lo_q, s_hi_q, claimed_lb_q, maps_eval, cPhi_eval, comps):
    if reg in ("R1a", "R1b", "R2"):
        x_lo_q = (-s_hi_q[0], s_hi_q[1])
        x_hi_q = (-s_lo_q[0], s_lo_q[1])
    else:
        x_lo_q = s_lo_q
        x_hi_q = s_hi_q
    x_iv = (v2_q_to_lo(x_lo_q, V2_SHIFT), v2_q_to_hi(x_hi_q, V2_SHIFT))
    fPh_iv = v2_eval_series_rev_horner(cPhi_eval[0], cPhi_eval[1], 1, x_iv)

    m_cache = {}
    for mname, (c0, cTh, r0, rTh) in maps_eval.items():
        m_cache[mname] = (
            v2_eval_series_rev_horner(c0, r0, 1, x_iv),
            v2_eval_series_rev_horner(cTh, rTh, 0, x_iv),
        )

    e_tot = 0
    for comp in comps:
        f0_iv, fTh_iv = m_cache[comp["map"]]
        if comp["kind"] == "exp_unif":
            e_lo = v2_eval_exp_lo(comp, reg, s_lo_q, s_hi_q, f0_iv, fTh_iv, fPh_iv)
        else:
            e_lo = v2_eval_hyb_lo(comp, reg, s_lo_q, s_hi_q, f0_iv, fTh_iv, fPh_iv)
        v2_require(e_lo >= 0, "V2 negative component energy")
        e_tot += (e_lo * comp["weight_num"]) // comp["weight_den"]

    sdp_hi_q = v2_qmul(v2_qsub((1, 1), v2_qmul((3, 1), s_lo_q)), (1, 2))
    req_hi = v2_q_to_hi(v2_qmul(claimed_lb_q, sdp_hi_q), V2_SHIFT)
    return e_tot - req_hi


def v2_sort_unique_q(qs):
    # Pure-int insertion/merge sort for rational tuples
    arr = list(qs)
    # Deduplicate via normalized tuple set
    uniq = list(set(arr))
    # Sort using key? Standard Python sort needs comparable key: multiply all by common den
    lcm_d = 1
    for _, d in uniq:
        lcm_d = (lcm_d // v2_gcd(lcm_d, d)) * d
    uniq.sort(key=lambda q: q[0] * (lcm_d // q[1]))
    return uniq


def v2_verify_cert(cert_path, min_lb_q=None):
    data, sha = v2_read_json(cert_path)
    v2_require(isinstance(data, dict), "V2 top-level JSON must be object")
    v2_require(
        set(data.keys()) == {"schema", "claimed_lb", "k_max", "weight_den", "maps", "components"},
        "V2 unexpected schema keys",
    )
    v2_require(isinstance(data["schema"], str) and len(data["schema"]) > 0, "V2 invalid schema")
    claimed_lb = v2_parse_q(data["claimed_lb"], "claimed_lb")
    v2_require(v2_qgt(claimed_lb, (1, 2)) and v2_qlt(claimed_lb, (1, 1)), "V2 claimed_lb out of range")
    if min_lb_q is not None:
        v2_require(v2_qge(claimed_lb, min_lb_q), "V2 claimed_lb below min")
    k_max = v2_parse_pint(data["k_max"], "k_max")
    v2_require(12 <= k_max <= 60 and (k_max & 1) == 0, "V2 k_max invalid")
    wden = v2_parse_pint(data["weight_den"], "weight_den")

    # 1) Independent bit-op quantum identities
    v2_check_triangle_8x8()
    v2_check_bell_4x4()
    v2_check_3qubit_circuit_distinct_angles()

    # 2) Stormer-Gauss pi and sqrt(2/pi) in binary dyadic 2^104
    pi_iv = v2_stormer_pi_iv(V2_CSHIFT)
    inv_pi = v2_iv_recip_pos(pi_iv, V2_CSHIFT)
    sqrt_2_over_pi_iv = v2_iv_sqrt_d((inv_pi[0] << 1, inv_pi[1] << 1), V2_CSHIFT)

    # 3) Certify all maps
    maps_raw = data["maps"]
    v2_require(isinstance(maps_raw, dict) and len(maps_raw) >= 1, "V2 maps empty")
    max_deg_P = 0
    max_deg_Q = 0
    parsed_maps = {}
    for mname, mobj in maps_raw.items():
        v2_require(isinstance(mname, str) and isinstance(mobj, dict), "V2 bad map")
        v2_require(set(mobj.keys()) == {"radii", "shells"}, "V2 bad map keys")
        v2_require(isinstance(mobj["radii"], list) and isinstance(mobj["shells"], list), "V2 bad radii/shells")
        radii_qs = [v2_parse_q(r, mname + ".radii") for r in mobj["radii"]]
        v2_require(len(mobj["shells"]) == len(radii_qs) + 1, "V2 shell count mismatch")
        sh_list = []
        idx = 0
        for sh in mobj["shells"]:
            v2_require(isinstance(sh, dict) and set(sh.keys()) == {"P", "Q_cheb", "delta"}, "V2 bad shell keys")
            P_q = [v2_parse_q(c, mname + ".P") for c in sh["P"]]
            Q_q = [v2_parse_q(c, mname + ".Q") for c in sh["Q_cheb"]]
            del_q = v2_parse_q(sh["delta"], mname + ".delta")
            v2_certify_shell_cheb_q(P_q, Q_q, del_q, mname + ".sh" + str(idx))
            if len(P_q) - 1 > max_deg_P:
                max_deg_P = len(P_q) - 1
            if len(Q_q) - 1 > max_deg_Q:
                max_deg_Q = len(Q_q) - 1
            sh_list.append((P_q, Q_q, del_q))
            idx += 1
        parsed_maps[mname] = (radii_qs, sh_list)

    trig_tbl = v2_trig_table_ab_swapped(k_max + 2, k_max + 1 + 2 * max_deg_P, max_deg_Q, pi_iv, V2_CSHIFT)
    v2_check_anchors(pi_iv, sqrt_2_over_pi_iv, trig_tbl, V2_CSHIFT)

    cPhi_eval = v2_cphi_series(k_max, pi_iv, V2_CSHIFT)
    maps_eval = {}
    for mname, (radii_qs, sh_list) in parsed_maps.items():
        maps_eval[mname] = v2_map_mh_series(radii_qs, sh_list, k_max, sqrt_2_over_pi_iv, trig_tbl, V2_CSHIFT)

    # 4) Parse components
    comps_raw = data["components"]
    v2_require(isinstance(comps_raw, list) and len(comps_raw) >= 1, "V2 empty components")
    w_sum = 0
    comps = []
    for idx, cobj in enumerate(comps_raw):
        v2_require(isinstance(cobj, dict) and "kind" in cobj, "V2 invalid component")
        kind = cobj["kind"]
        v2_require(kind in ("exp_unif", "hyb_cont"), "V2 unsupported kind")
        exp_k = {"kind", "map", "lam", "a", "b", "frame", "weight_num"} if kind == "exp_unif" else {
            "kind", "map", "lam", "a", "b", "frame", "bloch", "tau_a", "tau_b", "weight_num"
        }
        v2_require(set(cobj.keys()) == exp_k, "V2 bad component keys at " + str(idx))
        mname = cobj["map"]
        v2_require(mname in maps_eval, "V2 unknown map")
        lam = v2_parse_q(cobj["lam"], "lam")
        v2_require(v2_qgt(lam, (0, 1)), "V2 lam <= 0")
        a_q = v2_parse_q(cobj["a"], "a")
        b_q = v2_parse_q(cobj["b"], "b")
        v2_require(v2_qgt(a_q, (0, 1)) and v2_qlt(a_q, b_q) and v2_qle(b_q, (1, 2)), "V2 invalid a,b")
        fr = cobj["frame"]
        v2_require(isinstance(fr, list) and len(fr) == 3, "V2 bad frame")
        pa = v2_parse_pint(fr[0], "pa")
        pb = v2_parse_pint(fr[1], "pb")
        pc = v2_parse_pint(fr[2], "pc")
        v2_require(pa * pa + pb * pb == pc * pc, "V2 non-Pythagorean frame")
        wn = v2_parse_pint(cobj["weight_num"], "weight_num")
        w_sum += wn
        e1_0 = v2_exp_neg_base3_iv(v2_q_to_iv(lam, V2_SHIFT), V2_SHIFT)
        e2_0 = v2_iv_prod_nn(e1_0, e1_0, V2_SHIFT)
        entry = {
            "kind": kind,
            "map": mname,
            "lam": lam,
            "a": a_q,
            "b": b_q,
            "sa2": v2_qnorm(pa * pa, pc * pc),
            "ca2": v2_qnorm(pb * pb, pc * pc),
            "sin2a": v2_qnorm(2 * pa * pb, pc * pc),
            "weight_num": wn,
            "weight_den": wden,
            "e1_0": e1_0,
            "e2_0": e2_0,
        }
        if kind == "hyb_cont":
            bl = cobj["bloch"]
            v2_require(isinstance(bl, list) and len(bl) == 3, "V2 bad bloch")
            cn = v2_parse_pint(bl[0], "cn")
            sn = v2_parse_pint(bl[1], "sn")
            cd = v2_parse_pint(bl[2], "cd")
            v2_require(cn * cn + sn * sn == cd * cd, "V2 non-Pythagorean bloch")
            ta_q = v2_parse_q(cobj["tau_a"], "tau_a")
            tb_q = v2_parse_q(cobj["tau_b"], "tau_b")
            v2_require(v2_qge(ta_q, (1, 2)) and v2_qlt(ta_q, tb_q) and v2_qle(tb_q, (1, 1)), "V2 bad tau")
            entry["c_bl"] = v2_qnorm(cn, cd)
            entry["S_bl"] = v2_qnorm(sn, cd)
            entry["tau_a"] = ta_q
            entry["tau_b"] = tb_q
        comps.append(entry)
    v2_require(w_sum == wden, "V2 weight sum mismatch")

    # 5) Right-to-left adaptive bisection from 1/3 down to -1!
    regions = [
        ("R3", (0, 1), (1, 3)),
        ("R2", (-1, 3), (0, 1)),
        ("R1b", (-2, 3), (-1, 3)),
        ("R1a", (-1, 1), (-2, 3)),
    ]
    reg_counts = {}
    total_leaves = 0
    min_margin = None
    right_cursor = (1, 3)

    for reg, r_lo, r_hi in regions:
        v2_require(v2_qeq(right_cursor, r_hi), "V2 region gap at " + reg)
        bks = [r_lo, r_hi]
        for comp in comps:
            for t in (comp["a"], comp["b"]):
                for s_bk in (
                    v2_qmul(v2_qsub((-1, 1), v2_qmul((2, 1), t)), (1, 3)),
                    v2_qmul(v2_qsub((-1, 1), v2_qmul((2, 1), v2_qsub((1, 1), t))), (1, 3)),
                    v2_qmul(v2_qsub(v2_qmul((4, 1), t), (1, 1)), (1, 3)),
                ):
                    if v2_qlt(r_lo, s_bk) and v2_qlt(s_bk, r_hi):
                        bks.append(s_bk)
            if comp["kind"] == "hyb_cont":
                for t in (comp["tau_a"], comp["tau_b"]):
                    for s_bk in (
                        v2_qmul(v2_qsub((-1, 1), v2_qmul((2, 1), t)), (1, 3)),
                        v2_qmul(v2_qsub((-1, 1), v2_qmul((2, 1), v2_qsub((1, 1), t))), (1, 3)),
                    ):
                        if v2_qlt(r_lo, s_bk) and v2_qlt(s_bk, r_hi):
                            bks.append(s_bk)
        pts = v2_sort_unique_q(bks)
        # Push left-to-right so rightmost pops first!
        stack = []
        i = 0
        while i + 1 < len(pts):
            stack.append((pts[i], pts[i + 1], 0))
            i += 1
        r_leaves = 0
        while stack:
            lo_q, hi_q, depth = stack.pop()
            margin = v2_eval_leaf_margin(reg, lo_q, hi_q, claimed_lb, maps_eval, cPhi_eval, comps)
            if margin > 0:
                v2_require(v2_qeq(hi_q, right_cursor), "V2 gap/overlap in RTL tiling")
                right_cursor = lo_q
                r_leaves += 1
                total_leaves += 1
                v2_require(total_leaves <= V2_MAX_LEAVES, "V2 exceeded leaf budget")
                if min_margin is None or margin < min_margin:
                    min_margin = margin
            else:
                v2_require(depth < V2_MAX_DEPTH, "V2 failed to certify at max depth on " + reg)
                mid_q = v2_qmul(v2_qadd(lo_q, hi_q), (1, 2))
                stack.append((lo_q, mid_q, depth + 1))
                stack.append((mid_q, hi_q, depth + 1))
        v2_require(v2_qeq(right_cursor, r_lo), "V2 region end mismatch on " + reg)
        reg_counts[reg] = r_leaves

    v2_require(v2_qeq(right_cursor, (-1, 1)), "V2 full domain not covered")
    v2_require(min_margin is not None and min_margin > 0, "V2 non-positive margin")
    margin_p12 = (min_margin * (10 ** 12)) >> V2_SHIFT
    return {
        "sha256": sha,
        "claimed_lb": claimed_lb,
        "k_max": k_max,
        "maps": len(maps_eval),
        "components": len(comps),
        "leaves": total_leaves,
        "reg_counts": reg_counts,
        "min_margin_scaled": min_margin,
        "min_margin_1e12": margin_p12,
    }


def main():
    parser = argparse.ArgumentParser(description="V2 zero-float pure-int verifier for C_50a")
    parser.add_argument("cert", help="Path to JSON certificate")
    args = parser.parse_args()
    try:
        res = v2_verify_cert(args.cert)
    except V2AuditFailure as exc:
        print("V2 FAIL | " + str(exc))
        sys.exit(1)
    rc = res["reg_counts"]
    print(
        "V2 PASS | C_50a >= "
        + str(res["claimed_lb"][0])
        + "/"
        + str(res["claimed_lb"][1])
        + " | k_max="
        + str(res["k_max"])
        + " | maps="
        + str(res["maps"])
        + " comps="
        + str(res["components"])
        + " | leaves="
        + str(res["leaves"])
        + " (R1a="
        + str(rc["R1a"])
        + " R1b="
        + str(rc["R1b"])
        + " R2="
        + str(rc["R2"])
        + " R3="
        + str(rc["R3"])
        + ")"
        + " | min_margin>="
        + str(res["min_margin_1e12"])
        + "e-12"
        + " | sha256="
        + res["sha256"]
    )


if __name__ == "__main__":
    main()
