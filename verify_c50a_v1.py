#!/usr/bin/env python3
"""Independent zero-float, zero-assert pure-Python stdlib verifier V1 for
Constant 50a (Quantum Max Cut lower bound: C_50a >= 156507/250000 = 0.626028).

Algorithmic design (V1):
  - Decimal fixed-point arithmetic (10^26) + exact fractions.Fraction algebra.
  - Machin 2-term arctan formula for pi = 16*atan(1/5) - 4*atan(1/239).
  - Binary halving (u = x / 2^K) + alternating Taylor + K interval squarings for exp(-x).
  - Exact rational Bernstein-basis positivity certificate for degree <= 4 angular
    warp polynomials P_m(u) on [0, 1].
  - Exact Fraction Chebyshev l1 residual + Q_m(-1) > 0 for D_m(u)^(-1/2) enclosure.
  - All-positive Kummer incomplete-gamma series (decimal 10^26, tail ratio < 1/2).
  - Left-to-right DFS adaptive rational bisection across s in [-1, 1/3].
  - Exact 8x8 Z[i] Pauli D^2 = 6D, 4x4 Z[i] Bell-basis partial singlet,
    and 8x8 Z[i] 3-qubit commuting circuit check at Pythagorean angles (4,3,5), (12,5,13).
"""

import argparse
from fractions import Fraction
import hashlib
import json
import sys


V1_SCALE = 10 ** 26
V1_COEFF_SCALE = 10 ** 28
V1_MAX_DEG_P = 4
V1_MAX_DEPTH = 44
V1_MAX_LEAVES = 60000


class V1VerificationError(Exception):
    pass


def v1_check(cond, msg):
    if not cond:
        raise V1VerificationError(msg)


def v1_reject_float(s):
    raise V1VerificationError("Floating-point literal forbidden in JSON: " + repr(s))


def v1_reject_const(s):
    raise V1VerificationError("Non-finite JSON constant forbidden: " + repr(s))


def v1_reject_dup(pairs):
    out = {}
    for k, v in pairs:
        v1_check(k not in out, "Duplicate JSON key forbidden: " + repr(k))
        out[k] = v
    return out


def v1_load_json(path):
    with open(path, "rb") as f:
        raw = f.read()
    digest = hashlib.sha256(raw).hexdigest()
    data = json.loads(
        raw.decode("utf-8"),
        parse_float=v1_reject_float,
        parse_constant=v1_reject_const,
        object_pairs_hook=v1_reject_dup,
    )
    return data, digest


def v1_fdiv(a, b):
    v1_check(b != 0, "Exact rational division by zero")
    return Fraction(a.numerator * b.denominator, a.denominator * b.numerator)


def v1_parse_rat(obj, label):
    v1_check(isinstance(obj, list) and len(obj) == 2, label + ": expected [num, den]")
    n, d = obj[0], obj[1]
    v1_check(isinstance(n, int) and not isinstance(n, bool), label + ": num must be int")
    v1_check(isinstance(d, int) and not isinstance(d, bool) and d > 0, label + ": den must be pos int")
    return Fraction(n, d)


def v1_parse_pos_int(x, label):
    v1_check(isinstance(x, int) and not isinstance(x, bool) and x > 0, label + ": expected pos int")
    return x


def v1_to_lo(fr, scale=V1_SCALE):
    return (fr.numerator * scale) // fr.denominator


def v1_to_hi(fr, scale=V1_SCALE):
    return (fr.numerator * scale + fr.denominator - 1) // fr.denominator


def v1_to_iv(fr, scale=V1_SCALE):
    return (v1_to_lo(fr, scale), v1_to_hi(fr, scale))


def v1_mul_lo(a, b, scale=V1_SCALE):
    return (a * b) // scale


def v1_mul_hi(a, b, scale=V1_SCALE):
    return (a * b + scale - 1) // scale


def v1_div_lo(a, b, scale=V1_SCALE):
    v1_check(b > 0, "v1_div_lo requires positive denominator")
    return (a * scale) // b


def v1_div_hi(a, b, scale=V1_SCALE):
    v1_check(b > 0, "v1_div_hi requires positive denominator")
    return (a * scale + b - 1) // b


def v1_isqrt(n):
    v1_check(isinstance(n, int) and n >= 0, "v1_isqrt domain error")
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            return x
        x = y


def v1_iv_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def v1_iv_sub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def v1_iv_neg(a):
    return (-a[1], -a[0])


def v1_iv_mul(a, b, scale=V1_SCALE):
    p00 = a[0] * b[0]
    p01 = a[0] * b[1]
    p10 = a[1] * b[0]
    p11 = a[1] * b[1]
    lo_p = p00
    if p01 < lo_p:
        lo_p = p01
    if p10 < lo_p:
        lo_p = p10
    if p11 < lo_p:
        lo_p = p11
    hi_p = p00
    if p01 > hi_p:
        hi_p = p01
    if p10 > hi_p:
        hi_p = p10
    if p11 > hi_p:
        hi_p = p11
    return (lo_p // scale, (hi_p + scale - 1) // scale)


def v1_iv_mul_nonneg(a, b, scale=V1_SCALE):
    v1_check(a[0] >= 0 and b[0] >= 0, "v1_iv_mul_nonneg negative input")
    return ((a[0] * b[0]) // scale, (a[1] * b[1] + scale - 1) // scale)


def v1_iv_scale_frac(a, fr):
    n = fr.numerator
    d = fr.denominator
    if n >= 0:
        return ((a[0] * n) // d, (a[1] * n + d - 1) // d)
    return ((a[1] * n) // d, (a[0] * n + d - 1) // d)


def v1_iv_div_pos_int(a, d):
    v1_check(d > 0, "v1_iv_div_pos_int non-pos divisor")
    return (a[0] // d, (a[1] + d - 1) // d)


def v1_iv_sq(a, scale=V1_SCALE):
    if a[0] >= 0:
        return ((a[0] * a[0]) // scale, (a[1] * a[1] + scale - 1) // scale)
    if a[1] <= 0:
        return ((a[1] * a[1]) // scale, (a[0] * a[0] + scale - 1) // scale)
    m = -a[0] if -a[0] > a[1] else a[1]
    return (0, (m * m + scale - 1) // scale)


def v1_iv_sqrt(a, scale=V1_SCALE):
    v1_check(a[0] >= 0 and a[1] >= a[0], "v1_iv_sqrt domain error")
    lo = v1_isqrt(a[0] * scale)
    r = v1_isqrt(a[1] * scale)
    hi = r if r * r == a[1] * scale else r + 1
    return (lo, hi)


def v1_iv_inv_pos(a, scale=V1_SCALE):
    v1_check(a[0] > 0 and a[1] >= a[0], "v1_iv_inv_pos non-pos interval")
    s2 = scale * scale
    return (s2 // a[1], (s2 + a[0] - 1) // a[0])


def v1_atan_inv_iv(q, terms, scale):
    # Alternating series sum_{k=0}^{terms-1} (-1)^k / ((2k+1) * q^(2k+1))
    # Even count of terms -> partial sum is strictly below exact; odd -> strictly above.
    lo_sum = 0
    hi_sum = 0
    q2 = q * q
    qp = q
    k = 0
    while k < terms:
        den = (2 * k + 1) * qp
        t_lo = scale // den
        t_hi = (scale + den - 1) // den
        if k % 2 == 0:
            lo_sum += t_lo
            hi_sum += t_hi
        else:
            lo_sum -= t_hi
            hi_sum -= t_lo
        qp *= q2
        k += 1
    # Next term (index = terms) bounds the alternating tail
    den_next = (2 * terms + 1) * qp
    tail_hi = (scale + den_next - 1) // den_next
    if terms % 2 == 0:
        # Next term is positive: sum < exact < sum + tail
        return (lo_sum, hi_sum + tail_hi)
    # Next term is negative: sum - tail < exact < sum
    return (lo_sum - tail_hi, hi_sum)


def v1_pi_iv(scale=V1_SCALE):
    # Machin's formula: pi = 16*atan(1/5) - 4*atan(1/239)
    a5 = v1_atan_inv_iv(5, 42, scale)
    a239 = v1_atan_inv_iv(239, 16, scale)
    return (16 * a5[0] - 4 * a239[1], 16 * a5[1] - 4 * a239[0])


def v1_exp_neg_iv(x_iv, scale=V1_SCALE):
    # Certified enclosure of exp(-x) for x_iv = [x_lo, x_hi] with x_lo >= 0.
    # Binary halving u = x / 2^K into [0, 1), degree-35/34 alternating Taylor,
    # followed by K outward-rounded interval squarings.
    v1_check(x_iv[0] >= 0 and x_iv[1] >= x_iv[0], "v1_exp_neg_iv negative x")
    if x_iv[1] == 0:
        return (scale, scale)
    k_halve = 0
    hi_u = x_iv[1]
    while hi_u >= scale:
        hi_u = (hi_u + 1) // 2
        k_halve += 1
    shift = 1 << k_halve
    u_lo = x_iv[0] // shift
    u_hi = (x_iv[1] + shift - 1) // shift
    v1_check(u_hi < scale, "v1_exp_neg_iv halving bound failed")
    # For u in [0, 1): S_35(u) <= exp(-u) <= S_34(u), both strictly decreasing on [0, 1)
    # because S_35'(u) = -S_34(u) < 0 and S_34'(u) = -S_33(u) < 0.
    # Evaluate S_35 at u_hi (lower bound) and S_34 at u_lo (upper bound).
    # S_35(u_hi) = sum_{n=0}^{35} (-1)^n u_hi^n / n!
    lo_val = scale
    p_lo = scale
    p_hi = scale
    fact = 1
    n = 1
    while n <= 35:
        fact *= n
        p_lo = (p_lo * u_hi) // scale
        p_hi = (p_hi * u_hi + scale - 1) // scale
        if n % 2 == 1:
            lo_val -= (p_hi + fact - 1) // fact
        else:
            lo_val += p_lo // fact
        n += 1
    if lo_val < 0:
        lo_val = 0

    hi_val = scale
    q_lo = scale
    q_hi = scale
    fact = 1
    n = 1
    while n <= 34:
        fact *= n
        q_lo = (q_lo * u_lo) // scale
        q_hi = (q_hi * u_lo + scale - 1) // scale
        if n % 2 == 1:
            hi_val -= q_lo // fact
        else:
            hi_val += (q_hi + fact - 1) // fact
        n += 1
    if hi_val > scale:
        hi_val = scale
    v1_check(lo_val <= hi_val, "v1_exp_neg_iv inverted base interval")
    iv = (lo_val, hi_val)
    i = 0
    while i < k_halve:
        iv = v1_iv_mul_nonneg(iv, iv, scale)
        i += 1
    return iv


# =============================================================================
# Section 1: Exact Z[i] Quantum Operator & Circuit Identities
# =============================================================================

def v1_cadd(a, b):
    return (a[0] + b[0], a[1] + b[1])


def v1_cmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def v1_cconj(a):
    return (a[0], -a[1])


def v1_kron(A, B):
    ra, ca = len(A), len(A[0])
    rb, cb = len(B), len(B[0])
    out = [[(0, 0) for _ in range(ca * cb)] for _ in range(ra * rb)]
    i = 0
    while i < ra:
        j = 0
        while j < ca:
            p = 0
            while p < rb:
                q = 0
                while q < cb:
                    out[i * rb + p][j * cb + q] = v1_cmul(A[i][j], B[p][q])
                    q += 1
                p += 1
            j += 1
        i += 1
    return out


def v1_mat_add(A, B):
    n = len(A)
    return [[v1_cadd(A[i][j], B[i][j]) for j in range(n)] for i in range(n)]


def v1_mat_mul(A, B):
    n = len(A)
    out = [[(0, 0) for _ in range(n)] for _ in range(n)]
    i = 0
    while i < n:
        j = 0
        while j < n:
            s = (0, 0)
            k = 0
            while k < n:
                s = v1_cadd(s, v1_cmul(A[i][k], B[k][j]))
                k += 1
            out[i][j] = s
            j += 1
        i += 1
    return out


def v1_mat_dag(A):
    n = len(A)
    return [[v1_cconj(A[j][i]) for j in range(n)] for i in range(n)]


def v1_paulis_2x2():
    I2 = [[(1, 0), (0, 0)], [(0, 0), (1, 0)]]
    X2 = [[(0, 0), (1, 0)], [(1, 0), (0, 0)]]
    Y2 = [[(0, 0), (0, -1)], [(0, 1), (0, 0)]]
    Z2 = [[(1, 0), (0, 0)], [(0, 0), (-1, 0)]]
    return I2, X2, Y2, Z2


def v1_verify_pauli_triangle_8x8():
    I2, X2, Y2, Z2 = v1_paulis_2x2()
    paulis = (X2, Y2, Z2)
    # D = 3*I_8 + sum_{1<=i<j<=3} (X_i X_j + Y_i Y_j + Z_i Z_j)
    I8 = v1_kron(v1_kron(I2, I2), I2)
    D = [[(3 * I8[i][j][0], 0) for j in range(8)] for i in range(8)]
    pairs = ((0, 1), (0, 2), (1, 2))
    for p0, p1 in pairs:
        for P in paulis:
            mats = [I2, I2, I2]
            mats[p0] = P
            mats[p1] = P
            term = v1_kron(v1_kron(mats[0], mats[1]), mats[2])
            D = v1_mat_add(D, term)
    D_dag = v1_mat_dag(D)
    v1_check(D == D_dag, "Triangle operator D not Hermitian")
    D2 = v1_mat_mul(D, D)
    sixD = [[(6 * D[i][j][0], 6 * D[i][j][1]) for j in range(8)] for i in range(8)]
    v1_check(D2 == sixD, "Triangle operator failed D^2 = 6*D")
    tr = (0, 0)
    i = 0
    while i < 8:
        tr = v1_cadd(tr, D[i][i])
        i += 1
    v1_check(tr == (24, 0), "Triangle operator failed tr(D) = 24")


def v1_verify_bell_4x4():
    I2, X2, Y2, Z2 = v1_paulis_2x2()
    # Unnormalized Bell basis rows: sqrt(2) * (|Psi->, |Phi+>, |Phi->, |Psi+>)
    U = [
        [(0, 0), (1, 0), (-1, 0), (0, 0)],
        [(1, 0), (0, 0), (0, 0), (1, 0)],
        [(1, 0), (0, 0), (0, 0), (-1, 0)],
        [(0, 0), (1, 0), (1, 0), (0, 0)],
    ]
    Ud = v1_mat_dag(U)
    UUd = v1_mat_mul(U, Ud)
    twoI = [[(2 if i == j else 0, 0) for j in range(4)] for i in range(4)]
    v1_check(UUd == twoI, "Bell basis failed U * U^dag = 2*I")

    def to_bell(M):
        return v1_mat_mul(v1_mat_mul(U, M), Ud)

    # 2*H = I - XX - YY - ZZ -> in doubled Bell basis U (2H) U^dag = diag(8, 0, 0, 0)
    I4 = v1_kron(I2, I2)
    XX = v1_kron(X2, X2)
    YY = v1_kron(Y2, Y2)
    ZZ = v1_kron(Z2, Z2)
    H2 = [[(I4[i][j][0] - XX[i][j][0] - YY[i][j][0] - ZZ[i][j][0],
            I4[i][j][1] - XX[i][j][1] - YY[i][j][1] - ZZ[i][j][1]) for j in range(4)] for i in range(4)]
    H2_b = to_bell(H2)
    exp_H2 = [[(8 if (i == 0 and j == 0) else 0, 0) for j in range(4)] for i in range(4)]
    v1_check(H2_b == exp_H2, "Bell basis H2 mismatch")

    Z1 = v1_kron(Z2, I2)
    Z2o = v1_kron(I2, Z2)
    X1 = v1_kron(X2, I2)
    X2o = v1_kron(I2, X2)
    Y1 = v1_kron(Y2, I2)
    Y2o = v1_kron(I2, Y2)

    Zp_b = to_bell(v1_mat_add(Z1, Z2o))
    Zm_b = to_bell([[v1_cadd(Z1[i][j], (-Z2o[i][j][0], -Z2o[i][j][1])) for j in range(4)] for i in range(4)])
    Xp_b = to_bell(v1_mat_add(X1, X2o))
    Xm_b = to_bell([[v1_cadd(X1[i][j], (-X2o[i][j][0], -X2o[i][j][1])) for j in range(4)] for i in range(4)])
    Y1_b = to_bell(Y1)
    Y2_b = to_bell(Y2o)

    # Check exact matrices in doubled Bell basis (scale 2):
    # Z1+Z2: (1,2)=(2,1)=4; Z1-Z2: (0,3)=(3,0)=4
    # X1-X2: (0,2)=(2,0)=-4; X1+X2: (1,3)=(3,1)=4
    exp_Zp = [[(4 if (i, j) in ((1, 2), (2, 1)) else 0, 0) for j in range(4)] for i in range(4)]
    exp_Zm = [[(4 if (i, j) in ((0, 3), (3, 0)) else 0, 0) for j in range(4)] for i in range(4)]
    exp_Xm = [[(-4 if (i, j) in ((0, 2), (2, 0)) else 0, 0) for j in range(4)] for i in range(4)]
    exp_Xp = [[(4 if (i, j) in ((1, 3), (3, 1)) else 0, 0) for j in range(4)] for i in range(4)]
    v1_check(Zp_b == exp_Zp, "Bell Z1+Z2 mismatch")
    v1_check(Zm_b == exp_Zm, "Bell Z1-Z2 mismatch")
    v1_check(Xm_b == exp_Xm, "Bell X1-X2 mismatch")
    v1_check(Xp_b == exp_Xp, "Bell X1+X2 mismatch")
    # Y1, Y2 must be purely imaginary (zero real part on all 16 entries)
    i = 0
    while i < 4:
        j = 0
        while j < 4:
            v1_check(Y1_b[i][j][0] == 0 and Y2_b[i][j][0] == 0, "Bell Y1/Y2 real part nonzero")
            j += 1
        i += 1


def v1_verify_3qubit_circuit_8x8():
    # Non-circular Z[i] verification of G_ab * G_bc |000> where
    # G_e = exp(+i*(theta_e/2)*Y_u Y_v) = cos(theta_e/2)*I + i*sin(theta_e/2)*Y_u Y_v.
    # Choose half-angles from Pythagorean triples:
    #   theta_a/2: cos=4/5, sin=3/5 -> cos(theta_a)=7/25, sin(theta_a)=24/25
    #   theta_b/2: cos=12/13, sin=5/13 -> cos(theta_b)=119/169, sin(theta_b)=120/169
    I2, X2, Y2, Z2 = v1_paulis_2x2()
    I8 = v1_kron(v1_kron(I2, I2), I2)
    YYI = v1_kron(v1_kron(Y2, Y2), I2)
    IYY = v1_kron(v1_kron(I2, Y2), Y2)
    # Scaled integer gates: 5*G_a = 4*I8 + 3i*YYI, 13*G_b = 12*I8 + 5i*IYY
    Ga = [[v1_cadd((4 * I8[i][j][0], 4 * I8[i][j][1]),
                   v1_cmul((0, 3), YYI[i][j])) for j in range(8)] for i in range(8)]
    Gb = [[v1_cadd((12 * I8[i][j][0], 12 * I8[i][j][1]),
                   v1_cmul((0, 5), IYY[i][j])) for j in range(8)] for i in range(8)]
    # Check commutation
    v1_check(v1_mat_mul(Ga, Gb) == v1_mat_mul(Gb, Ga), "Commuting gates failed Ga*Gb == Gb*Ga")
    G = v1_mat_mul(Ga, Gb)
    # State psi = G |000> (column 0 of G), norm^2 = (5*13)^2 = 4225
    psi = [G[i][0] for i in range(8)]
    den = 65 * 65

    def exp_op(M):
        # <psi| M |psi> as exact Fraction
        tot = (0, 0)
        i = 0
        while i < 8:
            mv = (0, 0)
            j = 0
            while j < 8:
                mv = v1_cadd(mv, v1_cmul(M[i][j], psi[j]))
                j += 1
            tot = v1_cadd(tot, v1_cmul(v1_cconj(psi[i]), mv))
            i += 1
        v1_check(tot[1] == 0, "Non-real expectation for Hermitian Pauli")
        return Fraction(tot[0], den)

    ca, sa = Fraction(7, 25), Fraction(24, 25)
    cb, sb = Fraction(119, 169), Fraction(120, 169)
    # Qubits (0, 1, 2) = (u, w, v), gates on (0,1)=a and (1,2)=b:
    v1_check(exp_op(v1_kron(v1_kron(Z2, Z2), I2)) == cb, "3q <ZZI> != cos(b)")
    v1_check(exp_op(v1_kron(v1_kron(X2, Y2), I2)) == -sa, "3q <XYI> != -sin(a)")
    v1_check(exp_op(v1_kron(v1_kron(Y2, X2), I2)) == -sa * cb, "3q <YXI> != -sin(a)cos(b)")
    v1_check(exp_op(v1_kron(v1_kron(Z2, I2), Z2)) == ca * cb, "3q <ZIZ> != cos(a)cos(b)")
    v1_check(exp_op(v1_kron(v1_kron(X2, I2), X2)) == sa * sb, "3q <XIX> != +sin(a)sin(b)")
    v1_check(exp_op(v1_kron(v1_kron(Y2, I2), Y2)) == 0, "3q <YIY> != 0")
    v1_check(exp_op(v1_kron(v1_kron(X2, I2), Y2)) == 0, "3q <XIY> != 0")
    v1_check(exp_op(v1_kron(v1_kron(Y2, I2), X2)) == 0, "3q <YIX> != 0")


# =============================================================================
# Section 2: Bernstein Positivity, Chebyshev Enclosure, Kummer Moments, MH Series
# =============================================================================

def v1_binom(n, k):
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


def v1_certify_poly_positive_bernstein(P_rats, label):
    # Certify P(u) = sum_{j=0}^d a_j u^j > 0 on [0, 1] via exact Bernstein basis:
    # b_k = sum_{j=0}^k (C(k, j) / C(d, j)) * a_j.
    # If all b_k > 0, then min_{u in [0,1]} P(u) >= min_k b_k > 0!
    d = len(P_rats) - 1
    v1_check(0 <= d <= V1_MAX_DEG_P, label + ": polynomial degree out of range")
    min_b = None
    k = 0
    while k <= d:
        s = Fraction(0)
        j = 0
        while j <= k:
            s += P_rats[j] * Fraction(v1_binom(k, j), v1_binom(d, j))
            j += 1
        if min_b is None or s < min_b:
            min_b = s
        k += 1
    v1_check(min_b is not None and min_b > 0, label + ": Bernstein positivity failed (min_b <= 0)")
    return min_b


def v1_cheb_mul(a, b):
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    half = Fraction(1, 2)
    i = 0
    while i < len(a):
        ai = a[i]
        if ai != 0:
            j = 0
            while j < len(b):
                bj = b[j]
                if bj != 0:
                    h = ai * bj * half
                    out[i + j] += h
                    diff = i - j if i >= j else j - i
                    out[diff] += h
                j += 1
        i += 1
    return out


def v1_poly_u_to_cheb_y(P_rats):
    # u = (y + 1)/2 = (1/2) T_0(y) + (1/2) T_1(y)
    u_c = [Fraction(1, 2), Fraction(1, 2)]
    acc = [Fraction(0)]
    upow = [Fraction(1)]
    for coeff in P_rats:
        if len(acc) < len(upow):
            acc.extend([Fraction(0)] * (len(upow) - len(acc)))
        k = 0
        while k < len(upow):
            acc[k] += coeff * upow[k]
            k += 1
        upow = v1_cheb_mul(upow, u_c)
    return acc


def v1_certify_shell_cheb(P_rats, Q_rats, delta_rat, label):
    v1_certify_poly_positive_bernstein(P_rats, label)
    v1_check(len(Q_rats) >= 1, label + ": empty Q_cheb")
    v1_check(delta_rat > 0 and delta_rat <= Fraction(1, 4), label + ": delta out of (0, 1/4]")
    # Check Q(-1) = sum_k (-1)^k q_k > 0 (IVT anchor)
    q_m1 = Fraction(0)
    k = 0
    while k < len(Q_rats):
        if k % 2 == 0:
            q_m1 += Q_rats[k]
        else:
            q_m1 -= Q_rats[k]
        k += 1
    v1_check(q_m1 > 0, label + ": Q(-1) <= 0")
    # D(u) = 1 - u + u * P(u)^2 in Chebyshev basis of y = 2u - 1
    P_c = v1_poly_u_to_cheb_y(P_rats)
    u_c = [Fraction(1, 2), Fraction(1, 2)]
    uP2 = v1_cheb_mul(u_c, v1_cheb_mul(P_c, P_c))
    D_c = list(uP2)
    if len(D_c) < 2:
        D_c.extend([Fraction(0)] * (2 - len(D_c)))
    D_c[0] += Fraction(1, 2)
    D_c[1] -= Fraction(1, 2)
    R_c = v1_cheb_mul(v1_cheb_mul(Q_rats, Q_rats), D_c)
    R_c[0] -= Fraction(1)
    l1 = Fraction(0)
    for x in R_c:
        l1 += x if x >= 0 else -x
    v1_check(l1 <= delta_rat, label + ": Chebyshev l1 residual exceeds delta")


def v1_rad_cdf_iv(d, R_rat, pi_iv, sqrt_2_over_pi_iv, scale=V1_COEFF_SCALE):
    # Certified enclosure of mu_d(R) = E[||g||^d * 1_{||g|| <= R}] in R^3.
    if R_rat is None:
        if d % 2 == 0:
            val = 1
            m = 1
            while m <= d + 1:
                val *= m
                m += 2
            return (val * scale, val * scale)
        q = (d + 1) // 2
        fac = 1
        i = 1
        while i <= q:
            fac *= i
            i += 1
        mult = (1 << q) * fac
        return (mult * sqrt_2_over_pi_iv[0], mult * sqrt_2_over_pi_iv[1])

    v1_check(R_rat > 0, "Radius must be positive")
    R_iv = v1_to_iv(R_rat, scale)
    R2_rat = R_rat * R_rat
    xi_rat = R2_rat * Fraction(1, 2)
    xi_iv = v1_to_iv(xi_rat, scale)
    exp_mxi = v1_exp_neg_iv(xi_iv, scale)

    if d % 2 == 0:
        # sqrt(2/pi) * exp(-xi) * R^(d+3) * sum_{n>=0} R^(2n) / ((d+3)(d+5)...(d+2n+3))
        r_pow = (scale, scale)
        i = 0
        while i < d + 3:
            r_pow = v1_iv_mul_nonneg(r_pow, R_iv, scale)
            i += 1
        pref = v1_iv_mul_nonneg(sqrt_2_over_pi_iv, exp_mxi, scale)
        pref = v1_iv_mul_nonneg(pref, r_pow, scale)
        R2_iv = v1_to_iv(R2_rat, scale)
        term = v1_iv_div_pos_int((scale, scale), d + 3)
        s_iv = term
        n = 0
        while True:
            den_next = d + 2 * n + 5
            next_t = v1_iv_div_pos_int(v1_iv_mul_nonneg(term, R2_iv, scale), den_next)
            # Stop once ratio R^2 / den_next < 1/2 AND next_t[1] == 0 (or tail <= 1)
            if 2 * R2_rat.numerator < den_next * R2_rat.denominator:
                # ratio r = R^2 / den_next < 1/2 => r / (1 - r) = R^2 / (den_next - R^2)
                r_num = R2_rat.numerator
                r_den = den_next * R2_rat.denominator - r_num
                tail_hi = (term[1] * r_num + r_den - 1) // r_den
                if tail_hi <= 2 or n >= 260:
                    s_iv = (s_iv[0], s_iv[1] + tail_hi)
                    break
            s_iv = v1_iv_add(s_iv, next_t)
            term = next_t
            n += 1
            v1_check(n < 500, "Kummer even series failed to converge")
        return v1_iv_mul_nonneg(pref, s_iv, scale)

    # Odd d = 2q - 1: sqrt(2/pi) * 2^q * exp(-xi) * xi^(q+1) * sum_{n>=0} xi^n / ((q+1)...(q+n+1))
    q = (d + 1) // 2
    xi_pow = (scale, scale)
    i = 0
    while i < q + 1:
        xi_pow = v1_iv_mul_nonneg(xi_pow, xi_iv, scale)
        i += 1
    pref = v1_iv_mul_nonneg(sqrt_2_over_pi_iv, exp_mxi, scale)
    pref = (pref[0] << q, pref[1] << q)
    pref = v1_iv_mul_nonneg(pref, xi_pow, scale)
    term = v1_iv_div_pos_int((scale, scale), q + 1)
    s_iv = term
    n = 0
    while True:
        den_next = q + n + 2
        next_t = v1_iv_div_pos_int(v1_iv_mul_nonneg(term, xi_iv, scale), den_next)
        if 2 * xi_rat.numerator < den_next * xi_rat.denominator:
            r_num = xi_rat.numerator
            r_den = den_next * xi_rat.denominator - r_num
            tail_hi = (term[1] * r_num + r_den - 1) // r_den
            if tail_hi <= 2 or n >= 260:
                s_iv = (s_iv[0], s_iv[1] + tail_hi)
                break
        s_iv = v1_iv_add(s_iv, next_t)
        term = next_t
        n += 1
        v1_check(n < 500, "Kummer odd series failed to converge")
    return v1_iv_mul_nonneg(pref, s_iv, scale)


def v1_build_trig_table(max_a, max_b, max_k, pi_iv, scale=V1_COEFF_SCALE):
    # Exact outward-rounded recurrence for I(a, b, k) = int_0^(pi/2) sin^a(th) cos^b(th) cos(2*k*th) dth.
    # Step b first, then a.
    half_steps = max_a // 2 + max_b // 2
    k_lim = max_k + half_steps + 2
    # Base rows: (0,0), (1,0), (0,1), (1,1)
    tbl = {}
    k = 0
    while k <= k_lim:
        if k == 0:
            tbl[(0, 0, 0)] = v1_iv_div_pos_int(pi_iv, 2)
        else:
            tbl[(0, 0, k)] = (0, 0)
        tbl[(1, 0, k)] = v1_to_iv(Fraction(1, 1 - 4 * k * k), scale)
        sgn = 1 if (k % 2 == 0) else -1
        tbl[(0, 1, k)] = v1_to_iv(Fraction(sgn, 1 - 4 * k * k), scale)
        if k % 2 == 1:
            tbl[(1, 1, k)] = (0, 0)
        else:
            tbl[(1, 1, k)] = v1_to_iv(Fraction(1, 2 * (1 - k * k)), scale)
        k += 1

    # Step b by +2 from base rows b in {0, 1} up to max_b for a in {0, 1}
    for a0 in (0, 1):
        b = 0
        while b + 2 <= max_b:
            rem_k = max_k + max_a // 2 + (max_b - b - 2) // 2 + 2
            k = 0
            while k <= rem_k:
                km = k - 1 if k >= 1 else 1
                c0 = tbl[(a0, b, k)]
                cm = tbl[(a0, b, km)]
                cp = tbl[(a0, b, k + 1)]
                num_lo = 2 * c0[0] + cm[0] + cp[0]
                num_hi = 2 * c0[1] + cm[1] + cp[1]
                tbl[(a0, b + 2, k)] = (num_lo // 4, (num_hi + 3) // 4)
                k += 1
            b += 1

    # Step a by +2 from base rows a in {0, 1} up to max_a for all b in 0..max_b
    a = 0
    while a + 2 <= max_a:
        rem_k = max_k + (max_a - a - 2) // 2 + 2
        b = 0
        while b <= max_b:
            k = 0
            while k <= rem_k:
                km = k - 1 if k >= 1 else 1
                c0 = tbl[(a, b, k)]
                cm = tbl[(a, b, km)]
                cp = tbl[(a, b, k + 1)]
                num_lo = 2 * c0[0] - cm[1] - cp[1]
                num_hi = 2 * c0[1] - cm[0] - cp[0]
                tbl[(a + 2, b, k)] = (num_lo // 4, (num_hi + 3) // 4)
                k += 1
            b += 1
        a += 1
    return tbl


def v1_hermite_poly(n):
    # Probabilist Hermite polynomial He_n(z) as dict {power: int_coeff}
    if n == 0:
        return {0: 1}
    if n == 1:
        return {1: 1}
    p_prev2 = {0: 1}
    p_prev1 = {1: 1}
    m = 1
    while m < n:
        cur = {}
        for pw, cf in p_prev1.items():
            cur[pw + 1] = cur.get(pw + 1, 0) + cf
        for pw, cf in p_prev2.items():
            cur[pw] = cur.get(pw, 0) - m * cf
        p_prev2, p_prev1 = p_prev1, {pw: cf for pw, cf in cur.items() if cf != 0}
        m += 1
    return p_prev1


def v1_laguerre_poly(p, alpha):
    # Generalized Laguerre L_p^(alpha)(x) as exact Fraction dict {power: Fraction}
    # L_p^(alpha)(x) = sum_{j=0}^p (-1)^j * C(p+alpha, p-j) / j! * x^j
    out = {}
    fact = 1
    j = 0
    while j <= p:
        if j > 0:
            fact *= j
        sgn = 1 if (j % 2 == 0) else -1
        out[j] = Fraction(sgn * v1_binom(p + alpha, p - j), fact)
        j += 1
    return out


def v1_compute_map_series(radii_rats, shells_data, k_max, pi_iv, sqrt_2_over_pi_iv, trig_tbl, scale=V1_COEFF_SCALE):
    # Exact outward-rounded Mehler-Hermite coefficients (c0, cTh) up to k_max
    M = len(shells_data)
    v1_check(len(radii_rats) == M - 1, "radii count mismatch")
    i = 0
    while i < len(radii_rats):
        v1_check(radii_rats[i] > 0, "non-positive shell radius")
        if i > 0:
            v1_check(radii_rats[i] > radii_rats[i - 1], "shell radii not strictly increasing")
        i += 1

    # Radial partial moments per shell for d = 0 .. k_max
    # Wait: max r-power in mode k = 2p + mu + nz is k!
    rad_cdf = []
    for r_rat in radii_rats:
        cdf_r = [v1_rad_cdf_iv(d, r_rat, pi_iv, sqrt_2_over_pi_iv, scale) for d in range(k_max + 1)]
        rad_cdf.append(cdf_r)
    cdf_inf = [v1_rad_cdf_iv(d, None, pi_iv, sqrt_2_over_pi_iv, scale) for d in range(k_max + 1)]
    rad_shell = []
    m = 0
    while m < M:
        row = []
        d = 0
        while d <= k_max:
            hi_c = cdf_inf[d] if m == M - 1 else rad_cdf[m][d]
            lo_c = (0, 0) if m == 0 else rad_cdf[m - 1][d]
            diff = v1_iv_sub(hi_c, lo_c)
            if diff[0] < 0:
                diff = (0, diff[1])
            v1_check(diff[1] >= 0, "Negative radial shell weight")
            row.append(diff)
            d += 1
        rad_shell.append(row)
        m += 1

    # Angular integrals per shell:
    # For each shell m and each (a, b) needed:
    #   J_plain(m, a, b) = int_0^(pi/2) sin^a(th) cos^b(th) D_m(cos^2 th)^(-1/2) dth  (nonnegative!)
    #   J_P(m, a, b)     = int_0^(pi/2) sin^a(th) cos^b(th) P_m(cos^2 th) D_m(cos^2 th)^(-1/2) dth (nonnegative!)
    # Because sin^a cos^b >= 0 and P_m(cos^2 th) > 0 on [0, pi/2], applying (1 - delta_m) <= 1/(Q*sqrt(D)) <= (1 + delta_m)
    # directly to the nonnegative basis integrals int sin^a cos^b Q_m(cos 2th) dth and int sin^a cos^b P_m Q_m dth is 100% sound!
    # Cache J_plain and J_P on demand per (m, a, b).
    shell_P = [sh[0] for sh in shells_data]
    shell_Q = [sh[1] for sh in shells_data]
    shell_del = [sh[2] for sh in shells_data]
    j_plain_cache = {}
    j_P_cache = {}

    def get_J_plain(m_idx, a_pow, b_pow):
        key = (m_idx, a_pow, b_pow)
        if key in j_plain_cache:
            return j_plain_cache[key]
        Q_r = shell_Q[m_idx]
        del_r = shell_del[m_idx]
        acc = (0, 0)
        k = 0
        while k < len(Q_r):
            if Q_r[k] != 0:
                acc = v1_iv_add(acc, v1_iv_scale_frac(trig_tbl[(a_pow, b_pow, k)], Q_r[k]))
            k += 1
        v1_check(acc[0] >= 0, "Negative J_plain before delta scaling")
        lo_f = Fraction(1) - del_r
        hi_f = Fraction(1) + del_r
        lo_v = (acc[0] * lo_f.numerator) // lo_f.denominator
        hi_v = (acc[1] * hi_f.numerator + hi_f.denominator - 1) // hi_f.denominator
        res = (lo_v, hi_v)
        j_plain_cache[key] = res
        return res

    def get_J_P(m_idx, a_pow, b_pow):
        key = (m_idx, a_pow, b_pow)
        if key in j_P_cache:
            return j_P_cache[key]
        P_r = shell_P[m_idx]
        Q_r = shell_Q[m_idx]
        del_r = shell_del[m_idx]
        acc = (0, 0)
        j = 0
        while j < len(P_r):
            pj = P_r[j]
            if pj != 0:
                b_j = b_pow + 2 * j
                sub = (0, 0)
                k = 0
                while k < len(Q_r):
                    if Q_r[k] != 0:
                        sub = v1_iv_add(sub, v1_iv_scale_frac(trig_tbl[(a_pow, b_j, k)], Q_r[k]))
                    k += 1
                acc = v1_iv_add(acc, v1_iv_scale_frac(sub, pj))
            j += 1
        v1_check(acc[0] >= 0, "Negative J_P before delta scaling")
        lo_f = Fraction(1) - del_r
        hi_f = Fraction(1) + del_r
        lo_v = (acc[0] * lo_f.numerator) // lo_f.denominator
        hi_v = (acc[1] * hi_f.numerator + hi_f.denominator - 1) // hi_f.denominator
        res = (lo_v, hi_v)
        j_P_cache[key] = res
        return res

    # Precompute Hermite and Laguerre polynomials
    He = [v1_hermite_poly(n) for n in range(k_max + 1)]
    L0 = [v1_laguerre_poly(p, 0) for p in range(k_max // 2 + 1)]
    L1 = [v1_laguerre_poly(p, 1) for p in range(k_max // 2 + 1)]
    facts = [1]
    n = 1
    while n <= k_max + 1:
        facts.append(facts[-1] * n)
        n += 1

    # Note: E[f(r, th)] = sum_m int_{shell m} sqrt(2/pi) r^2 e^{-r^2/2} dr * int_0^(pi/2) f(r, th) sin(th) dth!
    # Look at sin(th) dth: adds +1 to sin exponent!
    # For cosTheta = cos(th) * P(cos^2 th) / sqrt(D): extra cos^1, uses J_P!
    # For sinTheta = sin(th) / sqrt(D): extra sin^1, uses J_plain!
    # For mu = 0: He_{nz}(r cos th) * L_p^{(0)}((r sin th)^2 / 2)
    #   each term (nz_pw, lag_pw): coeff = h_cf * l_cf / 2^lag_pw, r_pow = nz_pw + 2*lag_pw,
    #   base sin_pow = 2*lag_pw + 1 (from sin th dth), base cos_pow = nz_pw.
    # For mu = 1: rho * He_{nz}(r cos th) * L_p^{(1)}((r sin th)^2 / 2) where rho = r sin th
    #   each term: r_pow = nz_pw + 2*lag_pw + 1, base sin_pow = 2*lag_pw + 2, base cos_pow = nz_pw.
    def mode_proj_iv(nz, p, mu, use_P):
        L_poly = L0[p] if mu == 0 else L1[p]
        H_poly = He[nz]
        tot = (0, 0)
        for h_pw, h_cf in H_poly.items():
            for l_pw, l_cf in L_poly.items():
                cf = Fraction(h_cf) * l_cf * Fraction(1, 1 << l_pw)
                if cf == 0:
                    continue
                r_pw = h_pw + 2 * l_pw + mu
                if use_P:
                    # cosTheta = cos(th) * P(cos^2 th) / sqrt(D)
                    a_pw = 2 * l_pw + 1 + mu
                    b_pw = h_pw + 1
                else:
                    # sinTheta = sin(th) / sqrt(D)
                    a_pw = 2 * l_pw + 2 + mu
                    b_pw = h_pw
                # Sum over shells m = 0..M-1
                sh_sum = (0, 0)
                m_idx = 0
                while m_idx < M:
                    ang = get_J_P(m_idx, a_pw, b_pw) if use_P else get_J_plain(m_idx, a_pw, b_pw)
                    sh_sum = v1_iv_add(sh_sum, v1_iv_mul_nonneg(rad_shell[m_idx][r_pw], ang, scale))
                    m_idx += 1
                tot = v1_iv_add(tot, v1_iv_scale_frac(sh_sum, cf))
        return tot

    c0 = [(0, 0)] * (k_max + 1)
    cTh = [(0, 0)] * (k_max + 1)
    k = 0
    while k <= k_max:
        if k % 2 == 1:
            acc = (0, 0)
            p = 0
            while 2 * p <= k:
                nz = k - 2 * p
                if nz % 2 == 1:
                    pr = mode_proj_iv(nz, p, 0, True)
                    sq = v1_iv_sq(pr, scale)
                    acc = v1_iv_add(acc, v1_iv_div_pos_int(sq, facts[nz]))
                p += 1
            p = 0
            while 2 * p + 1 <= k:
                nz = k - 1 - 2 * p
                if nz % 2 == 0:
                    pr = mode_proj_iv(nz, p, 1, False)
                    sq = v1_iv_sq(pr, scale)
                    acc = v1_iv_add(acc, v1_iv_div_pos_int(sq, 2 * (p + 1) * facts[nz]))
                p += 1
            v1_check(acc[0] >= 0 and acc[1] >= acc[0], "Invalid c0 coeff at k=" + str(k))
            c0[k] = acc
            cTh[k] = (0, 0)
        else:
            acc = (0, 0)
            p = 0
            while 2 * p <= k:
                nz = k - 2 * p
                if nz % 2 == 0:
                    pr = mode_proj_iv(nz, p, 0, False)
                    sq = v1_iv_sq(pr, scale)
                    acc = v1_iv_add(acc, v1_iv_div_pos_int(sq, facts[nz]))
                p += 1
            p = 0
            while 2 * p + 1 <= k:
                nz = k - 1 - 2 * p
                if nz % 2 == 1:
                    pr = mode_proj_iv(nz, p, 1, True)
                    sq = v1_iv_sq(pr, scale)
                    acc = v1_iv_add(acc, v1_iv_div_pos_int(sq, 2 * (p + 1) * facts[nz]))
                p += 1
            v1_check(acc[0] >= 0 and acc[1] >= acc[0], "Invalid cTh coeff at k=" + str(k))
            cTh[k] = acc
            c0[k] = (0, 0)
        k += 1

    # Parseval check: sum c0_lo <= 1 and sum cTh_lo <= 1
    s0_lo = sum(x[0] for x in c0)
    sTh_lo = sum(x[0] for x in cTh)
    v1_check(s0_lo <= scale, "Parseval violation: sum(c0_lo) > 1")
    v1_check(sTh_lo <= scale, "Parseval violation: sum(cTh_lo) > 1")
    # Downscale to V1_SCALE (outward rounded)
    ratio = scale // V1_SCALE
    c0_out = [(x[0] // ratio, (x[1] + ratio - 1) // ratio) for x in c0]
    cTh_out = [(x[0] // ratio, (x[1] + ratio - 1) // ratio) for x in cTh]
    rem0_hi = V1_SCALE - sum(x[0] for x in c0_out)
    remTh_hi = V1_SCALE - sum(x[0] for x in cTh_out)
    v1_check(rem0_hi >= 0 and remTh_hi >= 0, "Downscaled Parseval violation")
    return c0_out, cTh_out, rem0_hi, remTh_hi


def v1_compute_cphi(k_max, pi_iv, scale=V1_COEFF_SCALE):
    # Closed-form 2D unit-vector series: c_{phi, 2r+1} = (pi/4) * ((1/2)_r)^2 / (r! (r+1)!)
    cPhi = [(0, 0)] * (k_max + 1)
    rat = Fraction(1, 4)
    r = 0
    while 2 * r + 1 <= k_max:
        cPhi[2 * r + 1] = v1_iv_scale_frac(pi_iv, rat)
        rat = rat * Fraction((2 * r + 1) * (2 * r + 1), 4 * (r + 1) * (r + 2))
        r += 1
    ratio = scale // V1_SCALE
    out = [(x[0] // ratio, (x[1] + ratio - 1) // ratio) for x in cPhi]
    rem_hi = V1_SCALE - sum(x[0] for x in out)
    v1_check(rem_hi >= 0, "cPhi Parseval violation")
    return out, rem_hi


def v1_verify_anchors(pi_iv, sqrt_2_over_pi_iv, trig_tbl, scale=V1_COEFF_SCALE):
    # Two-sided anchor checks on isotropic unit vector P(u) = [1], Q(y) = [1], delta = 1/10^14
    iso_shells = [([Fraction(1)], [Fraction(1)], Fraction(1, 10 ** 14))]
    c0_iso, cTh_iso, _, _ = v1_compute_map_series([], iso_shells, 4, pi_iv, sqrt_2_over_pi_iv, trig_tbl, scale)
    # 1) c0[1] = 8/(3*pi)
    pi_s = (pi_iv[0] // (scale // V1_SCALE), (pi_iv[1] + (scale // V1_SCALE) - 1) // (scale // V1_SCALE))
    inv_pi = v1_iv_inv_pos(pi_s, V1_SCALE)
    e1 = v1_iv_scale_frac(inv_pi, Fraction(8, 3))
    v1_check(c0_iso[1][0] <= e1[1] and e1[0] <= c0_iso[1][1], "Anchor c0[1] != 8/(3pi)")
    # 2) c0[3] = 4/(15*pi)
    e3 = v1_iv_scale_frac(inv_pi, Fraction(4, 15))
    v1_check(c0_iso[3][0] <= e3[1] and e3[0] <= c0_iso[3][1], "Anchor c0[3] != 4/(15pi)")
    # 3) cTh[0] = pi^2/16
    pi2 = v1_iv_mul_nonneg(pi_s, pi_s, V1_SCALE)
    eTh0 = v1_iv_div_pos_int(pi2, 16)
    v1_check(cTh_iso[0][0] <= eTh0[1] and eTh0[0] <= cTh_iso[0][1], "Anchor cTh[0] != pi^2/16")
    # 4) mu_1(1) = sqrt(2/pi) * (2 - 3*exp(-1/2))
    mu1_1 = v1_rad_cdf_iv(1, Fraction(1), pi_iv, sqrt_2_over_pi_iv, scale)
    emhalf = v1_exp_neg_iv((scale // 2, (scale + 1) // 2), scale)
    rhs = v1_iv_mul_nonneg(sqrt_2_over_pi_iv, (2 * scale - 3 * emhalf[1], 2 * scale - 3 * emhalf[0]), scale)
    v1_check(mu1_1[0] <= rhs[1] and rhs[0] <= mu1_1[1], "Anchor mu_1(1) mismatch")


# =============================================================================
# Section 3: Interval Evaluators & Adaptive Left-to-Right DFS Bisection
# =============================================================================

def v1_eval_series_iv(coeffs, rem_hi, parity, x_iv, scale=V1_SCALE):
    # Series with nonnegative coeffs on x in [0, 1] is nondecreasing in x.
    # Evaluate lower bound at x_lo, upper bound at x_hi (plus Parseval tail rem_hi * x_hi^(k_next)).
    x_lo, x_hi = x_iv[0], x_iv[1]
    k_max = len(coeffs) - 1
    lo_s = 0
    hi_s = 0
    p_lo = scale
    p_hi = scale
    last_same = 0
    k = 0
    while k <= k_max:
        if k % 2 == parity:
            ck = coeffs[k]
            v1_check(ck[0] >= 0, "Negative series coefficient")
            lo_s += (ck[0] * p_lo) // scale
            hi_s += (ck[1] * p_hi + scale - 1) // scale
            last_same = k
        else:
            v1_check(coeffs[k] == (0, 0), "Nonzero opposite-parity series coeff")
        p_lo = (p_lo * x_lo) // scale
        p_hi = (p_hi * x_hi + scale - 1) // scale
        k += 1
    # Next index of same parity is last_same + 2
    k_next = last_same + 2
    # Compute x_hi^k_next upward
    tp = scale
    i = 0
    while i < k_next:
        tp = (tp * x_hi + scale - 1) // scale
        i += 1
    hi_s += (rem_hi * tp + scale - 1) // scale
    if hi_s > scale:
        hi_s = scale
    return (lo_s, hi_s)


def v1_cdf_unif_iv(t_iv, a_rat, b_rat, scale=V1_SCALE):
    # Exact monotone enclosure of clip((t - a)/(b - a), 0, 1)
    # Using Fraction endpoints? Better: integer scaling on t_iv!
    # t_lo / scale vs a_rat: (t - a)/(b - a)
    a_lo = v1_to_lo(a_rat, scale)
    a_hi = v1_to_hi(a_rat, scale)
    # Use exact rational difference d = b - a
    d = b_rat - a_rat
    # Lower bound at t_lo: (t_lo - a_hi) / d = (t_lo - a_hi) * d.den // d.num
    if t_iv[0] <= a_hi:
        lo = 0
    else:
        lo = ((t_iv[0] - a_hi) * d.denominator) // d.numerator
        if lo > scale:
            lo = scale
    if t_iv[1] <= a_lo:
        hi = 0
    else:
        hi = ((t_iv[1] - a_lo) * d.denominator + d.numerator - 1) // d.numerator
        if hi > scale:
            hi = scale
    if lo > hi:
        lo = hi
    return (lo, hi)


def v1_eval_exp_unif_lo(comp, reg, s_lo_f, s_hi_f, f0_iv, fTh_iv, fPh_iv, scale=V1_SCALE):
    lam = comp["lam"]
    a_r = comp["a"]
    b_r = comp["b"]
    sa2_r = comp["sa2"]
    ca2_r = comp["ca2"]
    sin2a_r = comp["sin2a"]

    if reg in ("R1a", "R1b"):
        # z = (-1 - 3s)/2 is decreasing in s: z_lo at s_hi, z_hi at s_lo
        z_lo_f = (-1 - 3 * s_hi_f) * Fraction(1, 2)
        z_hi_f = (-1 - 3 * s_lo_f) * Fraction(1, 2)
        z_iv = (v1_to_lo(z_lo_f, scale), v1_to_hi(z_hi_f, scale))
        omz_iv = (scale - z_iv[1], scale - z_iv[0])
        if omz_iv[0] < 0:
            omz_iv = (0, omz_iv[1])
        lam_omz = v1_iv_scale_frac(omz_iv, lam)
        e1_iv = v1_exp_neg_iv(lam_omz, scale)
        e2_iv = v1_iv_mul_nonneg(e1_iv, e1_iv, scale)

        # Monotonicity of p_free = 1 - F(1 - z): nondecreasing in z -> lo at z_lo!
        f_1mz_hi = v1_cdf_unif_iv((scale - z_iv[0], scale - z_iv[0]), a_r, b_r, scale)[1]
        p_free_lo = scale - f_1mz_hi
        # ZZ factor = e2 + p_free * (1 - e2), nondecreasing in both p_free and e2!
        zz_lo = e2_iv[0] + v1_mul_lo(p_free_lo, scale - e2_iv[0], scale)

        # XY factor = (p_both + p_only * e1) = p_act * e1 + p_both * (1 - e1)
        # where p_act = F(z) and p_both = max(0, F(z) - F(1-z)), BOTH nondecreasing in z -> lo at z_lo!
        p_act_lo = v1_cdf_unif_iv((z_iv[0], z_iv[0]), a_r, b_r, scale)[0]
        p_both_lo = p_act_lo - f_1mz_hi
        if p_both_lo < 0:
            p_both_lo = 0
        xy_wt_lo = v1_mul_lo(p_act_lo, e1_iv[0], scale) + v1_mul_lo(p_both_lo, scale - e1_iv[0], scale)

        # sin_th = sqrt(1 - exp(-2*lam*z)), nondecreasing in z -> lo at z_lo!
        two_lam_zlo = v1_iv_scale_frac((z_iv[0], z_iv[0]), 2 * lam)
        em2lz_hi = v1_exp_neg_iv(two_lam_zlo, scale)[1]
        arg_lo = scale - em2lz_hi
        if arg_lo < 0:
            arg_lo = 0
        sin_th_lo = v1_isqrt(arg_lo * scale)

        f_sum_lo = fTh_iv[0] + fPh_iv[0]
        v1_check(f0_iv[0] >= 0 and f_sum_lo >= 0, "Negative correlation in R1")
        xy_t1 = v1_mul_lo(xy_wt_lo, sin_th_lo, scale)
        xy_t2 = v1_mul_lo(xy_t1, f_sum_lo, scale)
        xy_term_lo = (xy_t2 * sin2a_r.numerator) // sin2a_r.denominator
        zz_term_lo = v1_mul_lo(zz_lo, f0_iv[0], scale)
        return (scale + zz_term_lo + xy_term_lo) // 2

    if reg == "R2":
        # -1/3 <= s <= 0, z = 0, x = -s
        e2_lo = comp["e2_0"][0]
        e2_hi = comp["e2_0"][1]
        # p_xx(s) = F((1 + 3s)/4), nondecreasing in s -> hi at s_hi!
        t_hi_f = (1 + 3 * s_hi_f) * Fraction(1, 4)
        p_xx_hi = v1_cdf_unif_iv(v1_to_iv(t_hi_f, scale), a_r, b_r, scale)[1]
        # n_xx(x) = ca^2 * fPh(x) - sa^2 * fTh(x) -> lower bound uses fPh_lo and fTh_hi!
        n_xx_lo = (fPh_iv[0] * ca2_r.numerator) // ca2_r.denominator - (fTh_iv[1] * sa2_r.numerator + sa2_r.denominator - 1) // sa2_r.denominator
        if n_xx_lo >= 0:
            pen_lo = 0
        else:
            # Negative: multiply by upper bounds p_xx_hi and (1 - e2_lo)
            one_m_e2_hi = scale - e2_lo
            mag_hi = v1_mul_hi(v1_mul_hi(p_xx_hi, one_m_e2_hi, scale), -n_xx_lo, scale)
            pen_lo = -mag_hi
        zz_term_lo = v1_mul_lo(e2_lo, f0_iv[0], scale)
        return (scale + zz_term_lo + pen_lo) // 2

    # Region 3: 0 <= s <= 1/3, x = s
    e2_lo = comp["e2_0"][0]
    t_hi_f = (1 + 3 * s_hi_f) * Fraction(1, 4)
    p_xx_hi = v1_cdf_unif_iv(v1_to_iv(t_hi_f, scale), a_r, b_r, scale)[1]
    # n_xx3(x) = -(sa^2 fTh + ca^2 fPh) <= 0 -> magnitude hi uses fTh_hi and fPh_hi!
    mag_n3_hi = ((fTh_iv[1] * sa2_r.numerator + sa2_r.denominator - 1) // sa2_r.denominator
                 + (fPh_iv[1] * ca2_r.numerator + ca2_r.denominator - 1) // ca2_r.denominator)
    one_m_e2_hi = scale - e2_lo
    pen_mag_hi = v1_mul_hi(v1_mul_hi(p_xx_hi, one_m_e2_hi, scale), mag_n3_hi, scale)
    return (scale - f0_iv[1] - pen_mag_hi) // 2


def v1_eval_hyb_cont_lo(comp, reg, s_lo_f, s_hi_f, f0_iv, fTh_iv, fPh_iv, scale=V1_SCALE):
    e_comm_lo = v1_eval_exp_unif_lo(comp, reg, s_lo_f, s_hi_f, f0_iv, fTh_iv, fPh_iv, scale)
    if reg == "R3":
        return e_comm_lo
    c_r = comp["c_bl"]
    c2_r = c_r * c_r
    one_p_S = Fraction(1) + comp["S_bl"]
    ta_r = comp["tau_a"]
    tb_r = comp["tau_b"]

    if reg == "R1a":
        # s in [-1, -2/3], z in [1/2, 1]
        z_lo_f = (-1 - 3 * s_hi_f) * Fraction(1, 2)
        z_hi_f = (-1 - 3 * s_lo_f) * Fraction(1, 2)
        p1_iv = v1_cdf_unif_iv((v1_to_lo(z_lo_f, scale), v1_to_hi(z_hi_f, scale)), ta_r, tb_r, scale)
        # E_in = ((1 + f0)/2) * (1 + S)
        e_in_lo = ((scale + f0_iv[0]) * one_p_S.numerator) // (2 * one_p_S.denominator)
        # Linear in p1 in [p1_lo, p1_hi]: minimum is at an endpoint of p1!
        val_at_lo = v1_mul_lo(p1_iv[0], e_in_lo, scale) + v1_mul_lo(scale - p1_iv[0], e_comm_lo, scale)
        val_at_hi = v1_mul_lo(p1_iv[1], e_in_lo, scale) + v1_mul_lo(scale - p1_iv[1], e_comm_lo, scale)
        return val_at_lo if val_at_lo < val_at_hi else val_at_hi

    if reg == "R1b":
        z_lo_f = (-1 - 3 * s_hi_f) * Fraction(1, 2)
        omz_hi_f = Fraction(1) - z_lo_f
        lam = comp["lam"]
        e1_lo = v1_exp_neg_iv(v1_to_iv(lam * omz_hi_f, scale), scale)[0]
        f_1mz_hi = v1_cdf_unif_iv(v1_to_iv(omz_hi_f, scale), comp["a"], comp["b"], scale)[1]
        p_free_lo = scale - f_1mz_hi
        ec1_lo = e1_lo + v1_mul_lo(p_free_lo, scale - e1_lo, scale)
        # e3b = (1 + c * ec1 * f0)/2, e3c = (1 + c^2 * f0)/2
        prod_b = v1_mul_lo(ec1_lo, f0_iv[0], scale)
        e3b_lo = (scale + (prod_b * c_r.numerator) // c_r.denominator) // 2
        e3c_lo = (scale + (f0_iv[0] * c2_r.numerator) // c2_r.denominator) // 2
        ec3_lo = e_comm_lo
        if e3b_lo < ec3_lo:
            ec3_lo = e3b_lo
        if e3c_lo < ec3_lo:
            ec3_lo = e3c_lo
        # p2(z) = 1 - F_tau(1 - z), nondecreasing in z -> lo at z_lo (omz_hi)
        p2_lo = scale - v1_cdf_unif_iv(v1_to_iv(omz_hi_f, scale), ta_r, tb_r, scale)[1]
        return ec3_lo + v1_mul_lo(p2_lo, e_comm_lo - ec3_lo, scale)

    # Region 2: min(E_comm, e3b, e3c) with e1_0
    e1_0_lo = comp["e1_0"][0]
    prod_b = v1_mul_lo(e1_0_lo, f0_iv[0], scale)
    e3b_lo = (scale + (prod_b * c_r.numerator) // c_r.denominator) // 2
    e3c_lo = (scale + (f0_iv[0] * c2_r.numerator) // c2_r.denominator) // 2
    out = e_comm_lo
    if e3b_lo < out:
        out = e3b_lo
    if e3c_lo < out:
        out = e3c_lo
    return out


def v1_eval_interval_margin(reg, s_lo_f, s_hi_f, claimed_lb, maps_eval, cPhi_eval, comps, scale=V1_SCALE):
    # Compute lower bound on E_lb([s_lo, s_hi]) - claimed_lb * SDP_hi([s_lo, s_hi])
    if reg in ("R1a", "R1b", "R2"):
        x_lo_f = -s_hi_f
        x_hi_f = -s_lo_f
    else:
        x_lo_f = s_lo_f
        x_hi_f = s_hi_f
    x_iv = (v1_to_lo(x_lo_f, scale), v1_to_hi(x_hi_f, scale))
    fPh_iv = v1_eval_series_iv(cPhi_eval[0], cPhi_eval[1], 1, x_iv, scale)

    map_f_cache = {}
    for mname, (c0, cTh, r0, rTh) in maps_eval.items():
        map_f_cache[mname] = (
            v1_eval_series_iv(c0, r0, 1, x_iv, scale),
            v1_eval_series_iv(cTh, rTh, 0, x_iv, scale),
        )

    e_tot_lo = 0
    for comp in comps:
        f0_iv, fTh_iv = map_f_cache[comp["map"]]
        if comp["kind"] == "exp_unif":
            e_lo = v1_eval_exp_unif_lo(comp, reg, s_lo_f, s_hi_f, f0_iv, fTh_iv, fPh_iv, scale)
        else:
            e_lo = v1_eval_hyb_cont_lo(comp, reg, s_lo_f, s_hi_f, f0_iv, fTh_iv, fPh_iv, scale)
        v1_check(e_lo >= 0, "Negative component energy lower bound")
        # Multiply by exact rational weight w = weight_num / weight_den (floor!)
        e_tot_lo += (e_lo * comp["weight_num"]) // comp["weight_den"]

    # SDP(s) = (1 - 3s)/2 is decreasing in s -> SDP_hi at s_lo_f!
    sdp_hi_f = (1 - 3 * s_lo_f) * Fraction(1, 2)
    req_f = claimed_lb * sdp_hi_f
    req_hi = v1_to_hi(req_f, scale)
    return e_tot_lo - req_hi


def v1_verify_certificate(cert_path, min_claimed_lb=None):
    data, sha = v1_load_json(cert_path)
    v1_check(isinstance(data, dict), "Top-level JSON must be object")
    req_keys = {"schema", "claimed_lb", "k_max", "weight_den", "maps", "components"}
    v1_check(set(data.keys()) == req_keys, "Unexpected top-level schema keys")
    v1_check(isinstance(data["schema"], str) and len(data["schema"]) > 0, "Invalid schema string")

    claimed_lb = v1_parse_rat(data["claimed_lb"], "claimed_lb")
    v1_check(claimed_lb > Fraction(1, 2) and claimed_lb < Fraction(1, 1), "claimed_lb out of (1/2, 1)")
    if min_claimed_lb is not None:
        v1_check(claimed_lb >= min_claimed_lb, "claimed_lb below required threshold")
    k_max = v1_parse_pos_int(data["k_max"], "k_max")
    v1_check(k_max >= 12 and k_max <= 60 and k_max % 2 == 0, "k_max must be even in [12, 60]")
    wden = v1_parse_pos_int(data["weight_den"], "weight_den")

    # Step 1: Exact Z[i] algebraic checks
    v1_verify_pauli_triangle_8x8()
    v1_verify_bell_4x4()
    v1_verify_3qubit_circuit_8x8()

    # Step 2: Certified pi, sqrt(2/pi), and trig-Chebyshev table
    pi_iv = v1_pi_iv(V1_COEFF_SCALE)
    inv_pi = v1_iv_inv_pos(pi_iv, V1_COEFF_SCALE)
    two_over_pi = (2 * inv_pi[0], 2 * inv_pi[1])
    sqrt_2_over_pi_iv = v1_iv_sqrt(two_over_pi, V1_COEFF_SCALE)

    # Determine max Q degree and max P degree across all maps
    maps_raw = data["maps"]
    v1_check(isinstance(maps_raw, dict) and len(maps_raw) >= 1, "maps must be non-empty dict")
    max_deg_Q = 0
    max_deg_P = 0
    parsed_maps = {}
    for mname, mobj in maps_raw.items():
        v1_check(isinstance(mname, str) and isinstance(mobj, dict), "Invalid map entry")
        v1_check(set(mobj.keys()) == {"radii", "shells"}, "Unexpected map keys in " + mname)
        v1_check(isinstance(mobj["radii"], list) and isinstance(mobj["shells"], list), "Invalid radii/shells")
        radii_rats = [v1_parse_rat(r, mname + ".radii") for r in mobj["radii"]]
        v1_check(len(mobj["shells"]) == len(radii_rats) + 1, mname + ": shells != len(radii)+1")
        shells_list = []
        idx = 0
        for sh in mobj["shells"]:
            v1_check(isinstance(sh, dict) and set(sh.keys()) == {"P", "Q_cheb", "delta"}, mname + ": bad shell keys")
            P_r = [v1_parse_rat(c, mname + ".P") for c in sh["P"]]
            Q_r = [v1_parse_rat(c, mname + ".Q") for c in sh["Q_cheb"]]
            del_r = v1_parse_rat(sh["delta"], mname + ".delta")
            v1_certify_shell_cheb(P_r, Q_r, del_r, mname + ".shell" + str(idx))
            if len(P_r) - 1 > max_deg_P:
                max_deg_P = len(P_r) - 1
            if len(Q_r) - 1 > max_deg_Q:
                max_deg_Q = len(Q_r) - 1
            shells_list.append((P_r, Q_r, del_r))
            idx += 1
        parsed_maps[mname] = (radii_rats, shells_list)

    max_a = k_max + 2
    max_b = k_max + 1 + 2 * max_deg_P
    trig_tbl = v1_build_trig_table(max_a, max_b, max_deg_Q, pi_iv, V1_COEFF_SCALE)

    # Step 3: Two-sided normalization anchors
    v1_verify_anchors(pi_iv, sqrt_2_over_pi_iv, trig_tbl, V1_COEFF_SCALE)

    # Step 4: Mehler-Hermite series for all maps + cPhi
    cPhi_eval = v1_compute_cphi(k_max, pi_iv, V1_COEFF_SCALE)
    maps_eval = {}
    for mname, (radii_rats, shells_list) in parsed_maps.items():
        maps_eval[mname] = v1_compute_map_series(
            radii_rats, shells_list, k_max, pi_iv, sqrt_2_over_pi_iv, trig_tbl, V1_COEFF_SCALE
        )

    # Step 5: Parse and validate components
    comps_raw = data["components"]
    v1_check(isinstance(comps_raw, list) and len(comps_raw) >= 1, "components must be non-empty list")
    w_sum = 0
    comps = []
    idx = 0
    for cobj in comps_raw:
        v1_check(isinstance(cobj, dict) and "kind" in cobj, "Invalid component")
        kind = cobj["kind"]
        v1_check(kind in ("exp_unif", "hyb_cont"), "Unsupported component kind: " + repr(kind))
        if kind == "exp_unif":
            exp_keys = {"kind", "map", "lam", "a", "b", "frame", "weight_num"}
        else:
            exp_keys = {"kind", "map", "lam", "a", "b", "frame", "bloch", "tau_a", "tau_b", "weight_num"}
        v1_check(set(cobj.keys()) == exp_keys, "Unexpected component keys at idx " + str(idx))
        mname = cobj["map"]
        v1_check(mname in maps_eval, "Unknown map in component: " + repr(mname))
        lam = v1_parse_rat(cobj["lam"], "lam")
        v1_check(lam > 0, "lam must be > 0")
        a_r = v1_parse_rat(cobj["a"], "a")
        b_r = v1_parse_rat(cobj["b"], "b")
        v1_check(a_r > 0 and a_r < b_r and b_r <= Fraction(1, 2), "Invalid (a, b) threshold range")
        fr = cobj["frame"]
        v1_check(isinstance(fr, list) and len(fr) == 3, "frame must be 3-list")
        pa = v1_parse_pos_int(fr[0], "frame[0]")
        pb = v1_parse_pos_int(fr[1], "frame[1]")
        pc = v1_parse_pos_int(fr[2], "frame[2]")
        v1_check(pa * pa + pb * pb == pc * pc, "Non-Pythagorean tangent frame")
        wn = v1_parse_pos_int(cobj["weight_num"], "weight_num")
        w_sum += wn
        e1_0 = v1_exp_neg_iv(v1_to_iv(lam, V1_SCALE), V1_SCALE)
        e2_0 = v1_iv_mul_nonneg(e1_0, e1_0, V1_SCALE)
        entry = {
            "kind": kind,
            "map": mname,
            "lam": lam,
            "a": a_r,
            "b": b_r,
            "sa2": Fraction(pa * pa, pc * pc),
            "ca2": Fraction(pb * pb, pc * pc),
            "sin2a": Fraction(2 * pa * pb, pc * pc),
            "weight_num": wn,
            "weight_den": wden,
            "e1_0": e1_0,
            "e2_0": e2_0,
        }
        if kind == "hyb_cont":
            bl = cobj["bloch"]
            v1_check(isinstance(bl, list) and len(bl) == 3, "bloch must be 3-list")
            cn = v1_parse_pos_int(bl[0], "bloch[0]")
            sn = v1_parse_pos_int(bl[1], "bloch[1]")
            cd = v1_parse_pos_int(bl[2], "bloch[2]")
            v1_check(cn * cn + sn * sn == cd * cd, "Non-Pythagorean Bloch triple")
            ta_r = v1_parse_rat(cobj["tau_a"], "tau_a")
            tb_r = v1_parse_rat(cobj["tau_b"], "tau_b")
            v1_check(ta_r >= Fraction(1, 2) and ta_r < tb_r and tb_r <= Fraction(1, 1), "Invalid tau range")
            entry["c_bl"] = Fraction(cn, cd)
            entry["S_bl"] = Fraction(sn, cd)
            entry["tau_a"] = ta_r
            entry["tau_b"] = tb_r
        comps.append(entry)
        idx += 1
    v1_check(w_sum == wden, "Component weight_num sum != weight_den")

    # Step 6: Adaptive left-to-right DFS subdivision covering [-1, 1/3] gap-free!
    regions = [
        ("R1a", Fraction(-1), Fraction(-2, 3)),
        ("R1b", Fraction(-2, 3), Fraction(-1, 3)),
        ("R2", Fraction(-1, 3), Fraction(0)),
        ("R3", Fraction(0), Fraction(1, 3)),
    ]
    reg_counts = {}
    total_leaves = 0
    min_margin = None
    covered_cursor = Fraction(-1)

    for reg, r_lo, r_hi in regions:
        v1_check(covered_cursor == r_lo, "Region gap before " + reg)
        # Seed region with exact internal breakpoints so kinks are split cleanly
        bks = {r_lo, r_hi}
        for comp in comps:
            for t in (comp["a"], comp["b"]):
                for s_bk in (
                    (-1 - 2 * t) * Fraction(1, 3),
                    (-1 - 2 * (1 - t)) * Fraction(1, 3),
                    (4 * t - 1) * Fraction(1, 3),
                ):
                    if r_lo < s_bk < r_hi:
                        bks.add(s_bk)
            if comp["kind"] == "hyb_cont":
                for t in (comp["tau_a"], comp["tau_b"]):
                    for s_bk in (
                        (-1 - 2 * t) * Fraction(1, 3),
                        (-1 - 2 * (1 - t)) * Fraction(1, 3),
                    ):
                        if r_lo < s_bk < r_hi:
                            bks.add(s_bk)
        pts = sorted(bks)
        # Left-to-right DFS stack (push right-to-left so leftmost pops first)
        stack = []
        i = len(pts) - 2
        while i >= 0:
            stack.append((pts[i], pts[i + 1], 0))
            i -= 1
        r_leaves = 0
        while stack:
            lo_f, hi_f, depth = stack.pop()
            margin = v1_eval_interval_margin(reg, lo_f, hi_f, claimed_lb, maps_eval, cPhi_eval, comps, V1_SCALE)
            if margin > 0:
                v1_check(lo_f == covered_cursor, "Gap/overlap detected in DFS tiling")
                covered_cursor = hi_f
                r_leaves += 1
                total_leaves += 1
                v1_check(total_leaves <= V1_MAX_LEAVES, "Exceeded max leaf budget")
                if min_margin is None or margin < min_margin:
                    min_margin = margin
            else:
                v1_check(depth < V1_MAX_DEPTH, "Interval failed to certify at max depth on " + reg)
                mid_f = (lo_f + hi_f) * Fraction(1, 2)
                stack.append((mid_f, hi_f, depth + 1))
                stack.append((lo_f, mid_f, depth + 1))
        v1_check(covered_cursor == r_hi, "Region end mismatch on " + reg)
        reg_counts[reg] = r_leaves

    v1_check(covered_cursor == Fraction(1, 3), "Full domain [-1, 1/3] not covered")
    v1_check(min_margin is not None and min_margin > 0, "Non-positive certified margin")
    # Convert min_margin to integer units of 10^-12 (floor)
    margin_p12 = (min_margin * (10 ** 12)) // V1_SCALE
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
    parser = argparse.ArgumentParser(description="V1 zero-float verifier for C_50a")
    parser.add_argument("cert", help="Path to JSON certificate")
    args = parser.parse_args()
    try:
        res = v1_verify_certificate(args.cert)
    except V1VerificationError as exc:
        print("V1 FAIL | " + str(exc))
        sys.exit(1)
    rc = res["reg_counts"]
    print(
        "V1 PASS | C_50a >= "
        + str(res["claimed_lb"].numerator)
        + "/"
        + str(res["claimed_lb"].denominator)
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
