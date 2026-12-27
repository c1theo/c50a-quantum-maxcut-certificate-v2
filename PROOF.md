# Mathematical Proof Specification for Constant 50a: C_50a >= 156507/250000 = 0.626028

## 1. Theorem Statement, Normalization, and Prior Art

Let $C_{50a}$ denote the optimal polynomial-time approximation ratio for Quantum Max Cut (QMC) on arbitrary edge-weighted graphs $G = (V, E, w)$ with $w_e \ge 0$. We use the doubled edge Hamiltonian normalization
$$H_e = \frac{1}{2}\big(I - X_u X_v - Y_u Y_v - Z_u Z_v\big),$$
so the singlet $|\Psi^-\rangle$ has energy $2$ and every product state has maximum energy $1$. The standard Level-2 Quantum Lasserre SDP relaxation assigns each edge $e = (u, v)$ a value
$$\mathrm{SDP}(e) = \frac{1 - 3 s_e}{2}, \qquad s_e \in [-1, 1/3],$$
where $s_e = \frac{1}{3}\widetilde{\mathbb{E}}[X_u X_v + Y_u Y_v + Z_u Z_v] = \langle x_u, x_v \rangle$ for unit Gram vectors $x_u$ extracted from the $\mathrm{SU}(2)$-symmetrized degree-1 Gram block of the Level-2 moment matrix.

Prior lower bounds on $C_{50a}$ include Gharibian-Parekh (`[GP19]`, $0.498$), Anshu-Gosset-Morenz (`[AGM20]`, $0.531$), Parekh-Thompson (`[PT21]`, $0.533$), King (`[King23]`, $0.562$), Lee-Parekh (`[LP24]`, $0.595$), Apte-Lee-Marwaha-Parekh-Sud (`[ALMPS25]`, $0.611$), Bakshi-Basu-Kothari-Li (`[BBKL26]`, $0.614$), and the commuting-circuit Level-2 SDP lineage (`[Eri50a2026b]` $0.62156$, `[NW2026-50a]` $0.6223712$, `[Son2026-50a]` $0.62573$, `[Iqb2026u]` $0.62580$, `[Tir2026-50a-v2]` $0.6258036$, `[Col2026-50a]` $0.625816$, and `[Tir2026-50a-v3]` $313/500 = 0.626$). No proof step below depends on any unrefereed repository or preprint; every algebraic, analytic, and computational step is proved from first principles using only the standard Level-2 Quantum Lasserre SDP.

**Theorem 1.1 (Main Result).** *Using only the standard polynomial-time Level-2 Quantum Lasserre SDP relaxation (star monogamy and all-triples 3-qubit triangle positivity; zero Edmonds maximum-weight matching rounding and zero higher Kikuchi levels), there exists a polynomial-time randomized quantum rounding algorithm (a 12-component rational convex mixture of 10 `exp_unif` and 2 `hyb_cont` components over two 10-shell degree-3 axisymmetric 3D Gaussian maps and one isotropic oblate map, with five exact rational Pythagorean tangent frames and series order $K_{\max} = 40$) achieving*
$$C_{50a} \ge \frac{156507}{250000} = 0.626028,$$
*strictly improving on $313/500 = 0.626$ by $+7/250000 = +2.8 \times 10^{-5}$. Specifically, letting $E_{\mathrm{lb}}(I)$ denote the certified mixture energy lower bound on subinterval $I = [s_{\mathrm{lo}}, s_{\mathrm{hi}}]$ and $\mathrm{SDP}_{\mathrm{hi}}(I) = (1 - 3 s_{\mathrm{lo}})/2$, both independent zero-float verifiers (`verify_c50a_v1.py` and `verify_c50a_v2.py`) certify*
$$\min_{I \in \mathcal{L}} \Big(E_{\mathrm{lb}}(I) - \frac{156507}{250000}\,\mathrm{SDP}_{\mathrm{hi}}(I)\Big) \ge 45 \times 10^{-12} > 0$$
*over an identical gap-free contiguous partition $\mathcal{L}$ of $[-1, 1/3]$ into $14{,}016$ rational subintervals (`R1a = 4,707`, `R1b = 6,046`, `R2 = 3,262`, `R3 = 1`).*

**Remark on SDP solver precision.** Suppose a polynomial-time SDP solver returns an $\varepsilon$-feasible Level-2 moment matrix $M$ with $\varepsilon \in (0, 2 \times 10^{-11})$ (meaning $\lambda_{\min}(M) \ge -\varepsilon$, $1 - 3s_e \ge -\varepsilon$, $1 + s_e \ge -\varepsilon$, $3 + 3(s_{uv} + s_{uw} + s_{vw}) \ge -\varepsilon$, and $\sum_{e \in S} (-1 - 3s_e)/2 \le 1 + \varepsilon$). Let $M_0$ be the maximally-mixed Level-2 moment matrix ($\widetilde{\mathbb{E}}_0[P] = 0$ for all non-identity Paulis $P$, with $\lambda_{\min}(M_0) = 1$ in the orthonormal Pauli basis and $s_{0,e} = 0$). Mixing $M' = (1 - \eta) M + \eta M_0$ with $\eta = \varepsilon \le 2 \times 10^{-11}$ restores exact PSDness ($M' \succeq 0$), exact pair bounds $s'_e \in [-1, 1/3]$, exact triangle inequalities $s'_{uv} + s'_{uw} + s'_{vw} \ge -1$, and exact star monogamy $\sum_{e \ni u} z'_e \le 1$. Applying Theorem 1.1 pointwise to $M'$ yields $\mathrm{ALG}(e) \ge \frac{156507}{250000}\mathrm{SDP}(M', e) + 45 \times 10^{-12}$. Since $|\mathrm{SDP}(M', e) - \mathrm{SDP}(M, e)| = \frac{3}{2}\eta|s_e| \le \frac{3}{2}\eta(1 + \varepsilon) < 31 \times 10^{-12} < 45 \times 10^{-12}$, the target shortfall is strictly absorbed by the certified $45 \times 10^{-12}$ energy margin per unit-weight edge.

## 2. Level-2 Quantum Lasserre SDP Constraints

Let $M_2 \succeq 0$ be an $\mathrm{SU}(2)$-twirled Level-2 Quantum Lasserre pseudo-expectation, so $\widetilde{\mathbb{E}}[\sigma_u^\alpha \sigma_v^\beta] = s_{uv}\delta_{\alpha\beta}$ with $s_{uv} = \langle x_u, x_v \rangle \in [-1, 1/3]$. Projecting unit Gram vectors $x_u$ onto three independent standard Gaussian vectors $h_1, h_2, h_3 \sim N(0, I)$ gives $g_u = (\langle x_u, h_1 \rangle, \langle x_u, h_2 \rangle, \langle x_u, h_3 \rangle) \in \mathbb{R}^3$ with $g_u \sim N(0, I_3)$ and $\mathbb{E}[g_u g_v^\top] = s_{uv} I_3$. Define $z_e := \max(0, (-1 - 3 s_e)/2) \in [0, 1]$.

1. **Star Monogamy (`[PT21]`):** For any star $S$ centered at $u$ with $d \ge 1$ leaves $w_1, \dots, w_d$, put $T := \sum_{j=1}^d \sigma_u \cdot \sigma_{w_j}$. The exact degree-2 Pauli sum-of-squares identity
   $$(T + I)^2 + \frac{1}{2}\sum_{1 \le j < k \le d} (I - \sigma_{w_j} \cdot \sigma_{w_k})^2 = (d + 1)^2 I$$
   together with Cauchy-Schwarz $\widetilde{\mathbb{E}}[T + I]^2 \le \widetilde{\mathbb{E}}[(T + I)^2]$ yields $\sum_{e \in S} (-1 - 3 s_e)/2 \le 1$, hence $\sum_{e \ni u} z_e \le 1$ for every $u \in V$.
2. **All-Triples 3-Qubit Triangle Positivity:** For every triple $(u, v, w)$ of distinct vertices, the $8 \times 8$ degree-2 operator
   $$D := 3 I_8 + \sum_{1 \le i < j \le 3} (X_i X_j + Y_i Y_j + Z_i Z_j)$$
   satisfies $D^\dagger = D$, $D^2 = 6D$, and $\operatorname{tr}(D) = 24$ (machine-verified in exact $\mathbb{Z}[i]$ by both `V1` and `V2`). Therefore $D = \frac{1}{6} D^\dagger D \succeq 0$, forcing $s_{uv} + s_{uw} + s_{vw} \ge -1$.

**Corollary 2.1 (Common-Neighbor Weight Bound).** *For any triple $(u, v, w)$:*
1. *If $s_{uv} \le -1/3$, no vertex $w$ can satisfy both $z_{uw} > 0$ and $z_{vw} > 0$ (since $z_{uw} + z_{vw} \le (1 + 3 s_{uv})/2 \le 0$).*
2. *If $s_{uv} > -1/3$, then $\min(z_{uw}, z_{vw}) \le (1 + 3 s_{uv})/4$.*

## 3. Multi-Shell Degree-3 Axisymmetric 3D Gaussian Maps

Each map partitions $r = \|g\| \in [0, \infty)$ by strictly increasing rational shell radii $0 = R_0 < R_1 < \dots < R_{M-1} < R_M = \infty$ into $M$ shells $I_m = [R_{m-1}, R_m)$ (here $M = 10$ for `m10_main` and `m10_hi`, with radii $3/10, 1/2, 18/25, 24/25, 31/25, 39/25, 39/20, 49/20, 63/20$, and $M = 1$ for `1sh_92`). Writing $g = (r\sin\theta\cos\phi, r\sin\theta\sin\phi, r\cos\theta)$ with $t = \cos\theta \in [-1, 1]$ and $u = t^2 = \cos^2\theta \in [0, 1]$, each shell $m$ specifies an odd angular warp polynomial of degree $d_P \le 4$ in $u$:
$$P_m(t) = t\,\widetilde{P}_m(t^2), \qquad \widetilde{P}_m(u) = \sum_{j=0}^{d_P} a_{m,j} u^j \quad (d_P = 3 \text{ on } \texttt{m10\_main}, \texttt{m10\_hi}).$$
Strict positivity $\widetilde{P}_m(u) > 0$ for all $u \in [0, 1]$ is certified by two completely orthogonal zero-float methods:
- **`V1` (Exact Rational Bernstein Basis):** Converts $\widetilde{P}_m(u) = \sum_{k=0}^{d_P} b_{m,k} \binom{d_P}{k} u^k (1 - u)^{d_P - k}$ via exact rational $b_{m,k} = \sum_{j=0}^k \frac{\binom{k}{j}}{\binom{d_P}{j}} a_{m,j}$ and checks $\min_k b_{m,k} > 0$ (here $\min_k b_{m,k} \ge 24/100 = 0.24$ across all shells). Since Bernstein basis polynomials are nonnegative and sum to $1$ on $[0, 1]$, $\min_{u \in [0, 1]} \widetilde{P}_m(u) \ge \min_k b_{m,k} > 0$.
- **`V2` (64-Bin Outward-Rounded Dyadic Horner Subdivision):** Partitions $[0, 1]$ into $64$ exact dyadic bins $[m/64, (m+1)/64]$ and certifies strictly positive lower Horner enclosures on every bin without importing `fractions`.

Defining $D_m(u) := 1 - u + u\,\widetilde{P}_m(u)^2 > 0$, the right-handed orthonormal triad $(v(g), e_\Theta(g), e_\phi(g))$ on shell $m$ is
$$\cos\Theta = \frac{P_m(\cos\theta)}{\sqrt{D_m(\cos^2\theta)}}, \qquad \sin\Theta = \frac{\sin\theta}{\sqrt{D_m(\cos^2\theta)}},$$
$$v(g) = (\sin\Theta\cos\phi, \sin\Theta\sin\phi, \cos\Theta), \quad e_\Theta(g) = (\cos\Theta\cos\phi, \cos\Theta\sin\phi, -\sin\Theta), \quad e_\phi(g) = (-\sin\phi, \cos\phi, 0).$$
Under $g \mapsto -g$, $v$ and $e_\phi$ are odd while $e_\Theta$ is even; under azimuthal reflection $(x, y, z) \mapsto (x, -y, z)$, $v$ and $e_\Theta$ are equivariant while $e_\phi$ flips sign. Consequently all cross-correlations among $(v, e_\Theta, e_\phi)$ vanish identically, and for $x = |s| \in [0, 1]$:
$$\mathbb{E}[\langle v_u, v_v \rangle] = \operatorname{sgn}(s)\,f_0(x), \qquad \mathbb{E}[\langle e_\Theta(u), e_\Theta(v) \rangle] = +f_\Theta(x), \qquad \mathbb{E}[\langle e_\phi(u), e_\phi(v) \rangle] = \operatorname{sgn}(s)\,f_\phi(x),$$
where $f_0(x) = \sum_{k \text{ odd}} c_{0,k} x^k$, $f_\Theta(x) = \sum_{k \text{ even}} c_{\Theta,k} x^k$, and $f_\phi(x) = \sum_{k \text{ odd}} c_{\phi,k} x^k$ have nonnegative Mehler-Hermite coefficients summing to $1$ by Parseval's identity.

## 4. Exact Chebyshev Enclosures, Kummer Moments, and Parseval Bounds

1. **Chebyshev Reciprocal Square Root:** On each shell $m$, the certificate supplies a rational Chebyshev polynomial $Q_m(y) = \sum_{k=0}^{d_Q} q_{m,k} T_k(y)$ ($y = 2u - 1 \in [-1, 1]$) and tolerance $\delta_m \in (0, 1/4]$ (here $\delta_m \le 3 \times 10^{-10}$ across all shells). Computing $R_m(y) = Q_m(y)^2 D_m((y+1)/2) - 1$ in exact Chebyshev arithmetic, verifying $\sum_k |r_{m,k}| \le \delta_m \le 1/4$, and checking $Q_m(-1) > 0$ (`V1`) or $Q_m(+1) > 0$ (`V2`) proves by IVT that $Q_m > 0$ on $[-1, 1]$ and
   $$(1 - \delta_m)\,Q_m(2\cos^2\theta - 1) \le \frac{1}{\sqrt{D_m(\cos^2\theta)}} \le (1 + \delta_m)\,Q_m(2\cos^2\theta - 1)$$
   (since $(1 - \delta)^2(1 + \delta) \le 1 \le (1 + \delta)^2(1 - \delta)$ on $[0, 1/4]$). Because $\sin^a\theta \cos^b\theta \ge 0$ and $\widetilde{P}_m(\cos^2\theta) > 0$ on $[0, \pi/2]$, multiplying each nonnegative angular basis integral by $(1 \pm \delta_m)$ prior to signed Hermite-Laguerre recombination is unconditionally sound.
2. **All-Positive Kummer Radial Moments:** For every $d \in \{0, \dots, K_{\max}\}$ and finite radius $R > 0$ ($\xi = R^2/2$),
   $$\mu_d(R) = \sqrt{\frac{2}{\pi}}\int_0^R r^{d+2} e^{-r^2/2}\,dr = \begin{cases} \sqrt{\frac{2}{\pi}}\,e^{-\xi} R^{d+3} \sum_{n=0}^\infty \frac{R^{2n}}{(d+3)(d+5)\cdots(d+2n+3)}, & d \text{ even}, \\ \sqrt{\frac{2}{\pi}}\,2^q e^{-\xi} \xi^{q+1} \sum_{n=0}^\infty \frac{\xi^n}{(q+1)(q+2)\cdots(q+n+1)}, & d = 2q - 1 \text{ odd}, \end{cases}$$
   with strictly positive terms and decreasing term ratios allowing exact geometric infinite tail closure.
3. **Trig-Chebyshev Recurrence & Parseval Tails:** Exact recurrences build $I(a, b, k) = \int_0^{\pi/2}\sin^a\theta \cos^b\theta \cos(2k\theta)\,d\theta$ (`V1` steps $b$ first then $a$; `V2` steps $a$ first then $b$). Every correlation series satisfies
   $$\sum_{k \le K_{\max}} c_{k,\mathrm{lo}}\,x^k \le f(x) \le \sum_{k \le K_{\max}} c_{k,\mathrm{hi}}\,x^k + \Big(1 - \sum_{k \le K_{\max}} c_{k,\mathrm{lo}}\Big)\,x^{K_+},$$
   where $K_+$ is the next index of the series' own parity after the last retained same-parity index. Both verifiers check four two-sided normalization anchors ($c_{0,1} = 8/(3\pi)$, $c_{0,3} = 4/(15\pi)$, $c_{\Theta,0} = \pi^2/16$, $\mu_1(1) = \sqrt{2/\pi}(2 - 3 e^{-1/2})$).

## 5. Multi-Frame Commuting Circuit (`exp_unif`) and Hybrid Partial Singlets (`hyb_cont`)

Each component specifies an exact Pythagorean tangent frame $(p_a, p_b, p_c)$ ($p_a^2 + p_b^2 = p_c^2$, $\sin\alpha_F = p_a/p_c$, $\cos\alpha_F = p_b/p_c$). Assigning $(Z_u, X_u, Y_u) \leftrightarrow (v_u, n_u, -t_u)$ where $t_u = \cos\alpha_F e_\Theta + \sin\alpha_F e_\phi$ and $n_u = -\sin\alpha_F e_\Theta + \cos\alpha_F e_\phi$, we use five distinct Pythagorean frames across the mixture (`(4059, 4060, 5741)`, `(696, 697, 985)`, `(20, 21, 29)`, `(65, 72, 97)`, `(48, 55, 73)`). Tilting $\alpha_F$ below $\pi/4$ on the ultra-small-threshold `m10_hi` components cuts the Region 2 common-neighbor $XX$ penalty $\cos^2\alpha_F f_\phi(x) - \sin^2\alpha_F f_\Theta(x)$ linearly in $\pi/4 - \alpha_F$ while trading only quadratic $O((\pi/4 - \alpha_F)^2)$ loss on the Region 1 $XY + YX$ factor $\sin(2\alpha_F)$.

For `exp_unif` with parameters $(\lambda, a, b)$ ($0 < a < b \le 1/2$), draw $U \sim \mathrm{Unif}[a, b]$, activate $A = \{e : z_e > U\}$, and apply the mutually commuting depth-1 circuit $U_{\mathrm{circ}} = \prod_{e \in A} \exp(+\frac{i\theta_e}{2} Y_u Y_v)$ with $\cos\theta_e = e^{-\lambda z_e}$ to $|0\cdots 0\rangle$. Both verifiers independently verify the 3-qubit commuting-circuit correlators via explicit $8 \times 8$ $\mathbb{Z}[i]$ matrix multiplication $G_a G_b |000\rangle$ at distinct Pythagorean angles (`V1`: $(4,3,5)$ and $(12,5,13)$; `V2`: $(8,15,17)$ and $(20,21,29)$). Combining Star Monogamy and Corollary 2.1 gives:
- **Region 1 ($s \in [-1, -1/3]$, $x = -s$, $z = (-1-3s)/2$):**
  $$E_{\mathrm{comm}}^{(1)}(s) \ge \frac{1}{2}\Big(1 + \big(p_{\mathrm{free}} + (1 - p_{\mathrm{free}})e^{-2\lambda(1-z)}\big) f_0(x) + \big(p_{\mathrm{both}} + p_{\mathrm{only}} e^{-\lambda(1-z)}\big)\sqrt{1 - e^{-2\lambda z}}\,\sin(2\alpha_F)(f_\Theta(x) + f_\phi(x))\Big).$$
- **Region 2 ($s \in [-1/3, 0]$, $x = -s$, $z = 0$):**
  $$E_{\mathrm{comm}}^{(2)}(s) \ge \frac{1}{2}\Big(1 + e^{-2\lambda} f_0(x) + F_{a,b}((1 + 3s)/4)(1 - e^{-2\lambda})\min\big(0,\, \cos^2\alpha_F f_\phi(x) - \sin^2\alpha_F f_\Theta(x)\big)\Big).$$
- **Region 3 ($s \in [0, 1/3]$, $x = s$, $z = 0$):**
  $$E_{\mathrm{comm}}^{(3)}(s) \ge \frac{1}{2}\Big(1 - f_0(x) - F_{a,b}((1 + 3s)/4)(1 - e^{-2\lambda})\big(\sin^2\alpha_F f_\Theta(x) + \cos^2\alpha_F f_\phi(x)\big)\Big).$$

For `hyb_cont` with matching threshold $\tau \sim \mathrm{Unif}[\tau_a, \tau_b]$ ($1/2 \le \tau_a < \tau_b \le 1$, independent of $U$ and $g$) and Pythagorean Bloch triple $(c_n, s_n, c_d)$ ($c = c_n/c_d$, $S = s_n/c_d$), Star Monogamy guarantees $M_\tau = \{e : z_e > \tau\}$ is deterministically a matching. On matched pairs $(u, v) \in M_\tau$, prepare the rank-1 partial singlet $|\psi(\delta)\rangle = p\sin(\delta/2)|\Psi^-\rangle + p\cos(\delta/2)|\Phi^+\rangle + q|\Phi^-\rangle$ ($p^2 = (1+S)/2, q^2 = (1-S)/2$) rotated into the $(v_u, v_v)$ plane (achieving exact reduced Bloch vectors $c\,v_u, c\,v_v$ and expected energy $E_{\mathrm{in}}(x) = \frac{1 + f_0(x)}{2}(1 + S)$; all $4 \times 4$ $\mathbb{Z}[i]$ Bell-basis identities machine-checked by both `V1` and `V2`), and run $U_{\mathrm{circ}}$ on $V \setminus V(M_\tau)$. Applying the exact Region 1a / 1b / 2 / 3 case split yields a sound pointwise lower bound across all of $[-1, 1/3]$.

## 6. Verification Receipts

All checks execute cleanly from scratch under isolated Python flags (`python -B -O -I -S -W error`):
- **AST & Hygiene Audit (`audit_verifiers_ast.py`):** `V1_defs = 59`, `V2_defs = 64`, `shared_non_main = 0`, `floats = 0`, `ast_Div = 0`, `assert = 0`, `banned_imports = 0`, `banned_calls = 0`, `CR = 0`, `em = 0`, `en = 0`.
- **Primary Certificate (`c50a_certificate.json`, $C_{50a} \ge 156507/250000 = 0.626028$):** Exact parity across both orthogonal verifiers: `14,016` gap-free rational leaves (`R1a = 4,707`, `R1b = 6,046`, `R2 = 3,262`, `R3 = 1`), certified energy margin $\ge 45 \times 10^{-12}$ on every leaf (`V1`: `136.65s`; `V2`: `129.93s`).
- **Positive Control Replay (`c50a_positive_control_v3.json`, $C_{50a} \ge 313/500 = 0.626$):** Both verifiers pass cleanly with exact leaf-count parity (`11,245` leaves: `R1a = 5,303`, `R1b = 3,954`, `R2 = 1,987`, `R3 = 1`).
- **Independent 80-Digit `mpmath` Cross-Check (`crosscheck_mpmath_80.py`):** Direct 2D `mp.quad` integrals of all three maps lie strictly inside the certified `V1`/`V2` interval brackets (width $\le 1.25 \times 10^{-10}$), and both `V1` (Machin) and `V2` (Stormer-Gauss) $\pi$ brackets enclose `mp.pi`.
- **Adversarial Negative Controls (`test_negative_controls.py`):** `20/20` planted-error mutations rejected by both `V1` and `V2` under `-B -O -I -S -W error`.

## 7. References

- `[GP19]` S. Gharibian and O. Parekh, *Almost Optimal Classical Approximation Algorithms for a Quantum Generalization of Max-Cut*, APPROX 2019, arXiv:1909.08846.
- `[AGM20]` A. Anshu, D. Gosset, and K. Morenz, *Beyond product state approximations for a quantum analogue of Max Cut*, TQC 2020, arXiv:2003.14394.
- `[PT21]` O. Parekh and K. Thompson, *Application of the Level-2 Quantum Lasserre Hierarchy in Quantum Approximation Algorithms*, ICALP 2021, arXiv:2105.05698.
- `[King23]` R. King, *An Improved Approximation Algorithm for Quantum Max-Cut*, Quantum 7, 1180 (2023), arXiv:2209.02589.
- `[LP24]` E. Lee and O. Parekh, *An improved Quantum Max Cut approximation via maximum matching*, ICALP 2024, arXiv:2401.03616.
- `[ALMPS25]` A. Apte, A. Lee, K. Marwaha, O. Parekh, and J. Sud, *Improved Algorithms for Quantum MaxCut via Partially Entangled Matchings*, arXiv:2504.15276.
- `[BBKL26]` A. Bakshi, A. Basu, P. Kothari, and A. Li, *Sharp Bounds on the Eigenvalues of Kikuchi Graphs and Applications to Quantum Max Cut*, arXiv:2605.14994.
- `[O'Don14]` R. O'Donnell, *Analysis of Boolean Functions*, Cambridge University Press (2014).
- `[BFV10]` J. Briet, F. M. de Oliveira Filho, and F. Vallentin, *Grothendieck inequalities for semidefinite programs with rank constraint*, arXiv:1011.1754.
