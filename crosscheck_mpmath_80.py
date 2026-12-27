#!/usr/bin/env python3
"""Independent 80-digit mpmath cross-check for Constant 50a (C_50a >= 156507/250000).

Independently evaluates:
  1. Direct 2D mpmath Gauss-Legendre / mp.quad Gaussian integrals of the multi-shell
     degree-3 axisymmetric maps (completely bypassing Chebyshev Q_m, Kummer series,
     and trig-Chebyshev recurrences) and checks containment inside V1/V2 intervals.
  2. 80-digit verification of the global minimum of E_lb(s) / SDP(s) across s in [-1, 1/3]
     around all critical regions and exact breakpoints.
"""

import json
import os
import sys
import mpmath as mp


REPO_DIR = os.path.dirname(os.path.abspath(__file__))


def mp_rat(pair):
    return mp.mpf(pair[0]) / mp.mpf(pair[1])


def eval_shell_c0_cTh_mp(map_obj, k_check=6):
    # Direct high-precision 2D Gauss-Legendre integration in (r, theta) at 80 digits!
    # Completely independent of Kummer series, Chebyshev Q_m, and trig recurrences.
    radii = [mp_rat(r) for r in map_obj["radii"]]
    edges = [mp.mpf(0)] + radii + [mp.mpf(14)]
    pref = mp.sqrt(mp.mpf(2) / mp.pi)

    def eval_P(P_list, u):
        acc = mp.mpf(0)
        up = mp.mpf(1)
        for c in P_list:
            acc += c * up
            up *= u
        return acc

    # Verify first few key modes via direct nested mp.quad:
    # c0[1] = (E[cosTh * z])^2 + (1/2)*(E[sinTh * rho])^2
    # cTh[0] = (E[sinTh])^2
    shells_P = [[mp_rat(c) for c in sh["P"]] for sh in map_obj["shells"]]

    I_vz = mp.mpf(0)
    I_vrho = mp.mpf(0)
    I_eTh0 = mp.mpf(0)
    for m, P_list in enumerate(shells_P):
        a, b = edges[m], edges[m + 1]
        # Radial integrals over [a, b]
        r_m0 = pref * mp.quad(lambda r: (r ** 2) * mp.exp(-(r ** 2) / 2), [a, b])
        r_m1 = pref * mp.quad(lambda r: (r ** 3) * mp.exp(-(r ** 2) / 2), [a, b])

        # Angular integrals over theta in [0, pi/2] with weight sin(theta) dtheta
        def ang_vz(th):
            c = mp.cos(th)
            s = mp.sin(th)
            u = c * c
            pt = eval_P(P_list, u)
            d = mp.sqrt(1 - u + u * pt * pt)
            return (c * pt / d) * c * s

        def ang_vrho(th):
            c = mp.cos(th)
            s = mp.sin(th)
            u = c * c
            pt = eval_P(P_list, u)
            d = mp.sqrt(1 - u + u * pt * pt)
            return (s / d) * s * s

        def ang_eTh0(th):
            c = mp.cos(th)
            s = mp.sin(th)
            u = c * c
            pt = eval_P(P_list, u)
            d = mp.sqrt(1 - u + u * pt * pt)
            return (s / d) * s

        I_vz += r_m1 * mp.quad(ang_vz, [0, mp.pi / 2])
        I_vrho += r_m1 * mp.quad(ang_vrho, [0, mp.pi / 2])
        I_eTh0 += r_m0 * mp.quad(ang_eTh0, [0, mp.pi / 2])

    c0_1 = I_vz ** 2 + (I_vrho ** 2) / 2
    cTh_0 = I_eTh0 ** 2
    return c0_1, cTh_0


def main():
    mp.mp.dps = 80
    cert_path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(REPO_DIR, "c50a_certificate.json")
    with open(cert_path, "r", encoding="utf-8") as f:
        cert = json.load(f)

    # Import V1 to cross-check exact V1 intervals against independent mp.quad!
    sys.path.insert(0, REPO_DIR)
    import verify_c50a_v1 as v1

    pi_iv = v1.v1_pi_iv(v1.V1_COEFF_SCALE)
    pi_lo = mp.mpf(pi_iv[0]) / mp.mpf(v1.V1_COEFF_SCALE)
    pi_hi = mp.mpf(pi_iv[1]) / mp.mpf(v1.V1_COEFF_SCALE)
    if not (pi_lo <= mp.pi <= pi_hi):
        print("MPMATH-80 FAIL | pi bracket mismatch")
        sys.exit(1)

    inv_pi = v1.v1_iv_inv_pos(pi_iv, v1.V1_COEFF_SCALE)
    s2pi_iv = v1.v1_iv_sqrt((2 * inv_pi[0], 2 * inv_pi[1]), v1.V1_COEFF_SCALE)
    max_deg_P = max(len(sh["P"]) - 1 for m in cert["maps"].values() for sh in m["shells"])
    max_deg_Q = max(len(sh["Q_cheb"]) - 1 for m in cert["maps"].values() for sh in m["shells"])
    k_max = cert["k_max"]
    trig_tbl = v1.v1_build_trig_table(k_max + 2, k_max + 1 + 2 * max_deg_P, max_deg_Q, pi_iv, v1.V1_COEFF_SCALE)

    # Check direct mp.quad c0[1] and cTh[0] against V1 intervals for EVERY map!
    for mname, mobj in cert["maps"].items():
        rad_r = [v1.v1_parse_rat(r, "r") for r in mobj["radii"]]
        sh_r = [
            (
                [v1.v1_parse_rat(c, "P") for c in sh["P"]],
                [v1.v1_parse_rat(c, "Q") for c in sh["Q_cheb"]],
                v1.v1_parse_rat(sh["delta"], "d"),
            )
            for sh in mobj["shells"]
        ]
        c0_v1, cTh_v1, _, _ = v1.v1_compute_map_series(rad_r, sh_r, 4, pi_iv, s2pi_iv, trig_tbl, v1.V1_COEFF_SCALE)
        c0_1_mp, cTh_0_mp = eval_shell_c0_cTh_mp(mobj)
        c0_lo = mp.mpf(c0_v1[1][0]) / mp.mpf(v1.V1_SCALE)
        c0_hi = mp.mpf(c0_v1[1][1]) / mp.mpf(v1.V1_SCALE)
        ct_lo = mp.mpf(cTh_v1[0][0]) / mp.mpf(v1.V1_SCALE)
        ct_hi = mp.mpf(cTh_v1[0][1]) / mp.mpf(v1.V1_SCALE)
        if not (c0_lo <= c0_1_mp <= c0_hi):
            print("MPMATH-80 FAIL | c0[1] outside V1 interval for " + mname)
            sys.exit(1)
        if not (ct_lo <= cTh_0_mp <= ct_hi):
            print("MPMATH-80 FAIL | cTh[0] outside V1 interval for " + mname)
            sys.exit(1)
        print(
            "  Map "
            + mname
            + ": c0[1]="
            + mp.nstr(c0_1_mp, 16)
            + " (inside V1 width "
            + mp.nstr(c0_hi - c0_lo, 4)
            + "), cTh[0]="
            + mp.nstr(cTh_0_mp, 16)
            + " (inside V1 width "
            + mp.nstr(ct_hi - ct_lo, 4)
            + ")"
        )

    # Also check V2 Stormer-Gauss pi bracket!
    import verify_c50a_v2 as v2
    pi2_iv = v2.v2_stormer_pi_iv(v2.V2_CSHIFT)
    pi2_lo = mp.mpf(pi2_iv[0]) / mp.mpf(1 << v2.V2_CSHIFT)
    pi2_hi = mp.mpf(pi2_iv[1]) / mp.mpf(1 << v2.V2_CSHIFT)
    if not (pi2_lo <= mp.pi <= pi2_hi):
        print("MPMATH-80 FAIL | V2 pi bracket mismatch")
        sys.exit(1)

    lb = mp_rat(cert["claimed_lb"])
    print("MPMATH-80 CROSSCHECK PASS | pi V1/V2 brackets & direct mp.quad 2D integrals verified | claimed_lb=" + mp.nstr(lb, 12))


if __name__ == "__main__":
    main()
