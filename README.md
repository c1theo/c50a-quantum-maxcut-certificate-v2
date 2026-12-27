# Quantum Max Cut Lower Bound Certificate: C_50a >= 156507/250000 = 0.626028

Self-contained exact rational certificate and dual algorithmically orthogonal zero-float pure-Python 3 stdlib verification suite proving the polynomial-time Quantum Max Cut approximation ratio lower bound

$$C_{50a} \ge \frac{156507}{250000} = 0.626028$$

using only the standard Level-2 Quantum Lasserre SDP relaxation (star monogamy and all-triples 3-qubit triangle positivity; zero Edmonds maximum-weight matching and zero higher Kikuchi levels).

## Mathematical Overview

This bound improves on the prior certified lower bound $313/500 = 0.626$ by $+7/250000 = +2.8 \times 10^{-5}$ via three coordinated tightenings:

1. **10-Shell Degree-3 Axisymmetric 3D Gaussian Maps:** Expanding from 6 radial shells (degree 2) to 10 rational radial shells (`3/10, 1/2, 18/25, 24/25, 31/25, 39/25, 39/20, 49/20, 63/20`) with degree-3 angular warp polynomials $\widetilde{P}_m(u) = \sum_{j=0}^3 a_{m,j} u^j$ optimized directly in Bernstein coordinates ($b_{m,k} \ge 24/100$), tightening Chebyshev reciprocal-square-root enclosures to $\delta_m \le 3 \times 10^{-10}$ at Mehler-Hermite order $K_{\max} = 40$.
2. **Multi-Frame Tangent Tilting Across Five Exact Pythagorean Triples:** Pairing near-diagonal frames `(4059, 4060, 5741)` and `(696, 697, 985)` on the main threshold bins with tilted frames `(20, 21, 29)`, `(65, 72, 97)`, and `(48, 55, 73)` on ultra-small-threshold `m10_hi` bins cuts the Region 2 common-neighbor $XX$ penalty linearly while incurring only quadratic loss in Region 1.
3. **Breakpoint-Complete Cutting-Plane Convex Mixture (`12` Components):** `10` `exp_unif` commuting-circuit components plus `2` `hyb_cont` continuous-threshold rank-1 partial-singlet components over `weight_den = 10^10` (`100k`-point curve infimum $0.626029278$ at $s \approx -0.3336047$, certified gap-free across all of $[-1, 1/3]$ over $14{,}016$ rational subintervals with energy margin $\ge 45 \times 10^{-12}$ on every leaf).

Full mathematical derivations are documented in [`PROOF.md`](PROOF.md).

## Dual Orthogonal Verifier Architecture

| Property | `verify_c50a_v1.py` (V1) | `verify_c50a_v2.py` (V2) |
| --- | --- | --- |
| Arithmetic model | Decimal fixed-point (`10^26` / `10^28`) + `fractions.Fraction` | Pure arbitrary-precision `int` binary dyadic (`2^96` / `2^104`), `fractions` banned |
| Imports (AST-enforced) | `argparse`, `fractions`, `hashlib`, `json`, `sys` | `argparse`, `hashlib`, `json`, `sys` |
| Constant `pi` | Machin 2-term formula `16*atan(1/5) - 4*atan(1/239)` | Stormer-Gauss 3-term formula `4*(6*atan(1/8) + 2*atan(1/57) + atan(1/239))` |
| Exponential `exp(-x)` | Binary halving `x / 2^K` + deg-35/34 Taylor + squarings | Base-3 reduction `x / 3^K` + deg-37/36 Taylor + cubings |
| Polynomial positivity `P_m(u) > 0` | Exact rational Bernstein basis (`min b_k > 0`) | 64-bin outward-rounded dyadic Horner subdivision |
| Chebyshev IVT anchor | `Q_m(-1) > 0` (exact `Fraction` `l1` residual) | `Q_m(+1) > 0` (pure-integer `(num, den)` `l1` residual) |
| Kummer tail ratio cutoff | `r < 1/2` | `r < 1/4` |
| Trig recurrence order | Steps `b` first, then `a` | Steps `a` first, then `b` |
| Series evaluation | Forward power accumulation | Reverse-order Horner evaluation |
| 3-qubit circuit check angles | Pythagorean `(4, 3, 5)` and `(12, 5, 13)` | Pythagorean `(8, 15, 17)` and `(20, 21, 29)` |
| Adaptive bisection traversal | Left-to-right DFS (`-1` to `1/3`) | Right-to-left stack (`1/3` down to `-1`) |
| Shared non-`main` helpers | `0` (`59` V1 defs, `64` V2 defs) | `0` (`59` V1 defs, `64` V2 defs) |

## Quick Reproduction

All primary verifiers require only Python 3 standard library and run cleanly under isolated flags (`-B -O -I -S -W error`):

```bash
# 1. Static AST and text-hygiene audit (0 floats, 0 ast.Div, 0 assert, 0 shared defs)
python3 -B audit_verifiers_ast.py

# 2. Primary WR certificate (C_50a >= 156507/250000 = 0.626028, 14,016 leaves)
python3 -B -O -I -S -W error verify_c50a_v1.py c50a_certificate.json
python3 -B -O -I -S -W error verify_c50a_v2.py c50a_certificate.json

# 3. Positive control replay (prior WR 313/500 = 0.626, 11,245 leaves)
python3 -B -O -I -S -W error verify_c50a_v1.py c50a_positive_control_v3.json
python3 -B -O -I -S -W error verify_c50a_v2.py c50a_positive_control_v3.json

# 4. 20/20 hostile planted-error negative controls (both V1 and V2 reject all 20)
python3 -B test_negative_controls.py c50a_certificate.json

# 5. Independent 80-digit mpmath direct 2D mp.quad cross-check (requires mpmath)
python3 -B crosscheck_mpmath_80.py c50a_certificate.json
```

## File Inventory

- `c50a_certificate.json`: Exact rational 10-shell degree-3 certificate for $C_{50a} \ge 156507/250000 = 0.626028$.
- `c50a_positive_control_v3.json`: Prior $313/500 = 0.626$ certificate replayed as a positive control.
- `verify_c50a_v1.py`: Zero-float decimal + `Fraction` verifier (V1).
- `verify_c50a_v2.py`: Zero-float pure-`int` binary dyadic verifier (V2, bans `fractions`).
- `audit_verifiers_ast.py`: Static AST zero-float / zero-division / zero-assert / zero-shared-helper and hygiene auditor.
- `test_negative_controls.py`: 20-case hostile planted-error negative-control test suite.
- `crosscheck_mpmath_80.py`: Independent 80-digit `mpmath` `mp.quad` cross-check.
- `PROOF.md`: Self-contained mathematical proof specification.
- `SHA256SUMS.txt`: Exact SHA-256 checksums for all tracked repository files.
- `CITATION.cff`, `LICENSE`: Citation metadata and MIT license.
