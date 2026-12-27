#!/usr/bin/env python3
"""Hostile 20-case negative-control test suite for verify_c50a_v1.py and
verify_c50a_v2.py under isolated Python flags (-B -O -I -S -W error).

Every mutation MUST be rejected with non-zero exit code by BOTH V1 and V2.
"""

import copy
import json
import os
import subprocess
import sys
import tempfile


REPO_DIR = os.path.dirname(os.path.abspath(__file__))
V1_PATH = os.path.join(REPO_DIR, "verify_c50a_v1.py")
V2_PATH = os.path.join(REPO_DIR, "verify_c50a_v2.py")


def run_verifier(vpath, cert_path):
    cmd = [sys.executable, "-B", "-O", "-I", "-S", "-W", "error", vpath, cert_path]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    return proc.returncode, (proc.stdout + proc.stderr).strip()


def build_mutations(base):
    cases = []

    def add_json_mut(name, fn):
        m = copy.deepcopy(base)
        fn(m)
        cases.append((name, json.dumps(m)))

    # 1. Weight sum mismatch (+1)
    add_json_mut("NC01_weight_sum_plus1", lambda m: m["components"][0].__setitem__("weight_num", m["components"][0]["weight_num"] + 1))

    # 2. Zero weight component
    def nc02(m):
        m["components"][0]["weight_num"] += m["components"][-1]["weight_num"]
        m["components"][-1]["weight_num"] = 0
    add_json_mut("NC02_zero_weight", nc02)

    # 3. Non-Pythagorean tangent frame
    add_json_mut("NC03_bad_pyth_frame", lambda m: m["components"][0].__setitem__("frame", [4059, 4061, 5741]))

    # 4. Non-Pythagorean Bloch triple in hyb_cont
    def nc04(m):
        for c in m["components"]:
            if c["kind"] == "hyb_cont":
                c["bloch"] = [35, 13, 37]
                break
    add_json_mut("NC04_bad_bloch_triple", nc04)

    # 5. hyb_cont tau_a < 1/2 (violates matching disjointness!)
    def nc05(m):
        for c in m["components"]:
            if c["kind"] == "hyb_cont":
                c["tau_a"] = [49, 100]
                break
    add_json_mut("NC05_hyb_tau_a_below_half", nc05)

    # 6. Non-increasing shell radii
    def nc06(m):
        m["maps"]["m10_main"]["radii"][1] = m["maps"]["m10_main"]["radii"][0]
    add_json_mut("NC06_radii_non_increasing", nc06)

    # 7. Shell polynomial negative at u = 1
    def nc07(m):
        m["maps"]["m10_main"]["shells"][0]["P"][0] = [-1, 10]
    add_json_mut("NC07_shell_P_negative", nc07)

    # 8. Over-tight Chebyshev delta (smaller than true l1 residual)
    def nc08(m):
        m["maps"]["m10_main"]["shells"][0]["delta"] = [1, 10 ** 18]
    add_json_mut("NC08_cheb_delta_overtight", nc08)

    # 9. Negative Chebyshev delta
    def nc09(m):
        m["maps"]["m10_main"]["shells"][0]["delta"] = [-1, 10 ** 10]
    add_json_mut("NC09_cheb_delta_negative", nc09)

    # 10. Chebyshev delta > 1/4
    def nc10(m):
        m["maps"]["m10_main"]["shells"][0]["delta"] = [26, 100]
    add_json_mut("NC10_cheb_delta_gt_quarter", nc10)

    # 11. Negated Q_cheb (violates Q > 0 IVT anchor!)
    def nc11(m):
        sh = m["maps"]["1sh_92"]["shells"][0]
        sh["Q_cheb"] = [[-n, d] for n, d in sh["Q_cheb"]]
    add_json_mut("NC11_Q_cheb_negated", nc11)

    # 12. Overclaimed bound 0.626035 (strictly above true infimum 0.626029278)
    add_json_mut("NC12_overclaim_0.626035", lambda m: m.__setitem__("claimed_lb", [626035, 1000000]))

    # 13. Tight overclaimed bound 0.626030 (only +7.2e-7 above true infimum!)
    add_json_mut("NC13_tight_overclaim_0.626030", lambda m: m.__setitem__("claimed_lb", [62603, 100000]))

    # 14. Unknown component kind
    add_json_mut("NC14_unknown_kind", lambda m: m["components"][0].__setitem__("kind", "magic_oracle"))

    # 15. Unknown extra top-level schema key
    add_json_mut("NC15_extra_schema_key", lambda m: m.__setitem__("extra_field", 1))

    # 16. Threshold b > 1/2
    add_json_mut("NC16_threshold_b_gt_half", lambda m: m["components"][0].__setitem__("b", [51, 100]))

    # 17. Odd k_max
    add_json_mut("NC17_odd_k_max", lambda m: m.__setitem__("k_max", 39))

    # 18. Raw JSON float literal
    cases.append(("NC18_raw_json_float", json.dumps(base).replace('"k_max": 40', '"k_max": 40.0', 1)))

    # 19. Raw JSON NaN constant
    cases.append(("NC19_raw_json_nan", json.dumps(base).replace('"k_max": 40', '"k_max": NaN', 1)))

    # 20. Raw JSON duplicate key
    cases.append(("NC20_raw_json_dup_key", json.dumps(base).replace('"k_max": 40', '"k_max": 40, "k_max": 40', 1)))

    return cases


def main():
    cert_path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(REPO_DIR, "c50a_certificate.json")
    with open(cert_path, "r", encoding="utf-8") as f:
        base = json.load(f)
    cases = build_mutations(base)

    passed = 0
    with tempfile.TemporaryDirectory() as tmpdir:
        for name, raw_txt in cases:
            p = os.path.join(tmpdir, name + ".json")
            with open(p, "w", encoding="utf-8", newline="\n") as f:
                f.write(raw_txt)
            rc1, out1 = run_verifier(V1_PATH, p)
            rc2, out2 = run_verifier(V2_PATH, p)
            if rc1 == 0 or rc2 == 0:
                print("NEGCTRL FAIL | " + name + " | rc1=" + str(rc1) + " rc2=" + str(rc2))
                print("  V1:", out1)
                print("  V2:", out2)
                sys.exit(1)
            passed += 1
            print("  [REJECTED BY BOTH V1 & V2] " + name)

    print("NEGATIVE CONTROLS PASS | " + str(passed) + "/" + str(len(cases)) + " hostile mutations rejected by both V1 and V2")


if __name__ == "__main__":
    main()
