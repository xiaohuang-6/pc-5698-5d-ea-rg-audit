# Certified Analytical Comparison, Scheme-Uncertainty Bounds, Replicon Identities, and Data Audit for the 5D Edwards–Anderson Spin Glass in a Field (PC-005698)

## Scope and Honest Positioning (`partial_result`)

The open problem **PC-005698** asks for the asymptotic thermodynamic-limit critical exponents $(\nu, \eta, \omega)$ of the proposed continuous de Almeida–Thouless (dAT) transition of the five-dimensional nearest-neighbor Edwards–Anderson (EA) Ising spin glass,
$$H = -\sum_{\langle \mathbf{x}, \mathbf{y} \rangle} J_{\mathbf{x}\mathbf{y}} s_{\mathbf{x}} s_{\mathbf{y}} - h \sum_{\mathbf{x}} s_{\mathbf{x}}, \qquad s_{\mathbf{x}} \in \{-1,+1\}, \quad J_{\mathbf{x}\mathbf{y}} \stackrel{\text{i.i.d.}}{\sim} \mathrm{Unif}(\{-1,+1\}),$$
on periodic hypercubic lattices $\mathbb{Z}_L^5$ ($V = L^5$, coordination $z = 2d = 10$) at uniform field $h = 0.075$, together with finite-size error control beyond $L \le 10$ and a comparison against both the finite-temperature two-loop $(6-d)$ expansion (Charbonneau & Yaida 2017 [2]; Charbonneau, Hu, Raju, Sethna & Yaida 2019 [3]) and the zero-temperature Bethe $M$-layer $(8-d)$ expansion (Angelini, Palazzi, Parisi & Rizzo 2025 [4]) accounting for uncertainties in both theoretical predictions.

**This package is a `partial_result` and explicitly does NOT resolve the asymptotic values of $(\nu, \eta, \omega)$ beyond $L \le 10$.** Specifically, it:
1. Proves from first principles the exact $n \to 0$ two-loop $(6-d)$ RG equations (matching [2] and [3] identically in exact rational arithmetic) and proves the **One-Loop No-Fixed-Point Theorem** in all of $\mathbb{R}^2$ for every $d < 6$.
2. Certifies via 2D/3D interval Krawczyk operators (`python-flint` `arb`, 80 decimal digits, outward `Decimal` rounding) the minimal-$\overline{\mathrm{MS}}$ two-loop fixed point at $d = 5$ (plus $d = 3, 4, 6$), its complex stability eigenvalues, the bifurcation dimensions $d_{\mathrm{s}}$ and $d_{\mathrm{H}}$, and the **coordinate-transformation scheme-sensitivity envelope** of [3] at $d = 5$ (including exact reproduction of its Hopf bifurcation $d_{\mathrm{H}} \approx 4.87$).
3. Derives exactly the leading-order zero-$T$ Bethe $M$-layer $(8-d)$ expansion [4] at $\epsilon = 8 - d = 3$, proves exact cancellation of $\Gamma(\epsilon/2)/(4\pi)^{D/2}$ in all four exponents, converts conventions ($L^{+\omega} \to L^{-\omega}$), and quantifies its $\mathcal{O}(\epsilon^2)$ $\nu$-vs-$1/\nu$ truncation discrepancy.
4. Proves exact 4-replica replicon estimator unbiasedness, the exact susceptibility inequality $\chi_R \ge \chi_A$, momentum dominance $0 \le \widetilde{G}_R(\mathbf{k}) \le \widetilde{G}_R(\mathbf{0})$, and the Jensen bound $G_R(\mathbf{0}) \ge (1 - q_{\mathrm{EA}})^2$.
5. Executes certified outward-rounded weighted least-squares (WLS) compatibility tests using the **exact quotient-method finite-$s$ kernel** $K(L_1, L_2; \omega) = (L_1^{-\omega} - L_2^{-\omega}) / \ln(L_2/L_1)$ against the published $R_{12}$ data for $L \le 10$ in Aguilar-Janita et al. (2025, Table 6) [1], including strictly disjoint lattice-size subsets to control shared-size correlations, and predicts the minimum crossover size $L_{\eta=0}$.
6. Performs a forensic audit of the accompanying independent 4-replica Parallel Tempering Monte Carlo dataset (`data/pc5698_run_summary.json.gz`), verifying its Hamiltonian/temperature/BC correctness via an exact 5D periodic-torus high-$T$ loop expansion through 6-cycles while **rigorously disqualifying it from exponent extraction** due to severe under-equilibration at $L = 8, 10$, 100–213$\times$ sample-count deficits versus [1], missing $R_{12}$ / $\chi_A$ / $\lambda_r$ / $P(q)$ observables, and unphysical $(6,8)$ effective exponents ($\nu_{\mathrm{eff}} = -0.8014$, $\eta_{\mathrm{eff}} = -1.2482$).

All interval enclosures below are strictly outward-rounded from 80-digit `arb` balls (`Decimal` `ROUND_FLOOR`/`ROUND_CEILING`) and verified verbatim by `sh verify.sh` (`check_output.txt`).

---

## Theorem 1 — Exact Two-Loop $(6-d)$ Replicon RG Equations and One-Loop No-Fixed-Point Theorem

### 1.1 Replica Combinatorial Verification and Exact $n \to 0$ Polynomials

The massless replicon action [2, 3, 9] for the symmetric zero-diagonal matrix field $\phi_{ab}$ satisfying $\sum_{b=1}^{n} \phi_{ab} = 0$ ($\dim = n(n-3)/2$) expands in an orthonormal basis $\{e^i_{ab}\}$ ($\sum_{a,b} e^i_{ab} e^j_{ab} = \delta^{ij}$) as
$$\mathcal{L} = \frac{1}{2} \sum_{i} (\nabla \phi_i)^2 - \frac{1}{3!} \sum_{i,j,k} \left(g_{\mathrm{bare}}^{\mathrm{I}} T_{\mathrm{I}}^{ijk} + g_{\mathrm{bare}}^{\mathrm{II}} T_{\mathrm{II}}^{ijk}\right) \phi_i \phi_j \phi_k,$$
with $T_{\mathrm{I}}^{ijk} = \sum_{a,b} e^i_{ab} e^j_{ab} e^k_{ab}$ and $T_{\mathrm{II}}^{ijk} = \sum_{a,b,c} e^i_{ab} e^j_{bc} e^k_{ca}$.

- **Independent basis check at $n = 6$ ($\dim = 9$):** Constructing $\{e^i_{ab}\}$ directly by modified Gram–Schmidt in 80-digit `arb` and evaluating the contractions $S_{\mathcal{X}_1\mathcal{X}_2}$ and $a^{\mathcal{X}}_{\mathcal{X}_1\mathcal{X}_2\mathcal{X}_3}$ matches Eqs. (B36)–(B37) of [2] with maximum error $\le 2.09 \times 10^{-75}$ (`[PASS 1a]`). Note that because $e_i e_j$ is not symmetric for $i \ne j$, $\operatorname{Tr}(e_i e_j e_k) = \sum_{a<b}\bigl((e_i e_j)_{ab} + (e_i e_j)_{ba}\bigr)(e_k)_{ab}$.
- **Exact $n \to 0$ limit and 't Hooft identity:** Setting $n = 0$ in Eqs. (B36)–(B39) (sequential Eqs. (50)–(53)) of [2] in exact `fractions.Fraction` arithmetic gives
  $$S(0) = \begin{pmatrix} 11/4 & -2 \\ -2 & 1 \end{pmatrix}, \qquad
    a^{\mathrm{I}}_{(\mathrm{III},\mathrm{II},\mathrm{I},\mathrm{O})}(0) = \left(\tfrac{17}{4}, -\tfrac{5}{2}, 1, 0\right), \qquad
    a^{\mathrm{II}}_{(\mathrm{III},\mathrm{II},\mathrm{I},\mathrm{O})}(0) = \left(\tfrac{1}{8}, \tfrac{3}{4}, -\tfrac{3}{2}, \tfrac{7}{4}\right),$$
  where the four entries correspond to $0, 1, 2, 3$ indices equal to $\mathrm{II}$. All $2^4 = 16$ components satisfy the exact 't Hooft identity $\sum_{\mathcal{X}} S_{\mathcal{X}_1\mathcal{X}} a^{\mathcal{X}}_{\mathcal{X}_2\mathcal{X}_3\mathcal{X}_4} = \sum_{\mathcal{X}} S_{\mathcal{X}_2\mathcal{X}} a^{\mathcal{X}}_{\mathcal{X}_1\mathcal{X}_3\mathcal{X}_4}$.
- **Exact contraction to two-loop $\beta$-functions and anomalous dimensions:** Defining the homogeneous invariants $I_2, I_3^{\mathcal{X}}, I_4, I_{5,A}^{\mathcal{X}}, I_{5,B}^{\mathcal{X}}$ from Eqs. (D1)–(D5) of [2], Eq. (D19) truncated to two loops yields
  $$\beta^{\mathcal{X}} = \left(-\frac{\epsilon}{2} + \frac{1}{4} I_2 - \frac{11}{144} I_2^2 + \frac{1}{6} I_4\right) g^{\mathcal{X}} - I_3^{\mathcal{X}} + \frac{7}{24} I_2 I_3^{\mathcal{X}} - \frac{1}{2} I_{5,A}^{\mathcal{X}} - \frac{3}{4} I_{5,B}^{\mathcal{X}}, \qquad \epsilon = 6 - d.$$
  In exact rational arithmetic, this agrees identically monomial-by-monomial with Eqs. (1)–(2) of [3]:
  $$\begin{aligned}
  \beta^{\mathrm{I}} &= -\frac{\epsilon}{2} g^{\mathrm{I}} - \frac{57}{16}(g^{\mathrm{I}})^3 + \frac{13}{2}(g^{\mathrm{I}})^2 g^{\mathrm{II}} - \frac{11}{4} g^{\mathrm{I}}(g^{\mathrm{II}})^2 \\
  &\quad - \frac{42293}{2304}(g^{\mathrm{I}})^5 + \frac{35639}{576}(g^{\mathrm{I}})^4 g^{\mathrm{II}} - \frac{22265}{288}(g^{\mathrm{I}})^3 (g^{\mathrm{II}})^2 + \frac{11987}{288}(g^{\mathrm{I}})^2 (g^{\mathrm{II}})^3 - \frac{1139}{144} g^{\mathrm{I}}(g^{\mathrm{II}})^4, \\
  \beta^{\mathrm{II}} &= -\frac{\epsilon}{2} g^{\mathrm{II}} - \frac{1}{8}(g^{\mathrm{I}})^3 - \frac{25}{16}(g^{\mathrm{I}})^2 g^{\mathrm{II}} + \frac{7}{2} g^{\mathrm{I}}(g^{\mathrm{II}})^2 - \frac{3}{2}(g^{\mathrm{II}})^3 \\
  &\quad - \frac{571}{768}(g^{\mathrm{I}})^5 - \frac{11153}{2304}(g^{\mathrm{I}})^4 g^{\mathrm{II}} + \frac{25615}{1152}(g^{\mathrm{I}})^3 (g^{\mathrm{II}})^2 - \frac{35879}{1152}(g^{\mathrm{I}})^2 (g^{\mathrm{II}})^3 + \frac{5099}{288} g^{\mathrm{I}}(g^{\mathrm{II}})^4 - \frac{1931}{576}(g^{\mathrm{II}})^5.
  \end{aligned}$$
  The anomalous dimensions $\eta = \gamma^{(\phi)}$ and $\nu^{-1} - 2 = \gamma^{(\phi^2)} - \eta$ follow from Eqs. (C14)–(C15) of [2] (with definitions in Eqs. (C10)–(C13); three-loop extensions appear in Eqs. (D17)–(D18)) as
  $$\begin{aligned}
  \eta &= \frac{1}{6} I_2 - \frac{11}{216} I_2^2 + \frac{1}{9} I_4 = \frac{11}{24}(g^{\mathrm{I}})^2 - \frac{2}{3} g^{\mathrm{I}} g^{\mathrm{II}} + \frac{1}{6}(g^{\mathrm{II}})^2 + \frac{3061}{3456}(g^{\mathrm{I}})^4 - \frac{281}{108}(g^{\mathrm{I}})^3 g^{\mathrm{II}} + \frac{1183}{432}(g^{\mathrm{I}})^2 (g^{\mathrm{II}})^2 - \frac{31}{27} g^{\mathrm{I}}(g^{\mathrm{II}})^3 + \frac{31}{216}(g^{\mathrm{II}})^4, \\
  \gamma^{(\phi^2)} &= I_2 - \frac{1}{24} I_2^2 + I_4 = \frac{11}{4}(g^{\mathrm{I}})^2 - 4 g^{\mathrm{I}} g^{\mathrm{II}} + (g^{\mathrm{II}})^2 + \frac{4271}{384}(g^{\mathrm{I}})^4 - \frac{391}{12}(g^{\mathrm{I}})^3 g^{\mathrm{II}} + \frac{1613}{48}(g^{\mathrm{I}})^2 (g^{\mathrm{II}})^2 - \frac{41}{3} g^{\mathrm{I}}(g^{\mathrm{II}})^3 + \frac{41}{24}(g^{\mathrm{II}})^4.
  \end{aligned}$$
  Moreover, substituting the normal-form reparametrization $g^{\mathcal{X}} = \tilde{g}^{\mathcal{X}} + \lambda_1 \tilde{g}^{\mathcal{X}} I_2(\tilde{g}) + \lambda_2 I_3^{\mathcal{X}}(\tilde{g}) + \sum_{k=1}^5 \Lambda_k (\cdots)$ of [3] (Eqs. (4)–(6), Sec. III, choosing $\Lambda_1,\dots,\Lambda_5$ to cancel $\epsilon$-dependent quintic terms) is verified in exact polynomial arithmetic to shift
  $$\Delta \beta^{\mathcal{X}} = \epsilon \lambda_1 I_2 \tilde{g}^{\mathcal{X}} + \epsilon \lambda_2 I_3^{\mathcal{X}} + \left(2\lambda_1 + \frac{\lambda_2}{2}\right)(I_4 \tilde{g}^{\mathcal{X}} - I_2 I_3^{\mathcal{X}}), \qquad \Delta\eta = \frac{\lambda_1}{3} I_2^2 + \frac{\lambda_2}{3} I_4, \qquad \Delta\gamma^{(\phi^2)} = 2\lambda_1 I_2^2 + 2\lambda_2 I_4.$$

*Note on $a_5$ verification:* While $S(n)$ and $a_3(n)$ were independently verified from the explicit Gram–Schmidt basis at $n=6$, the 24 rational functions of $a_5(n)$ (degree up to 9, Eqs. (B38)–(B39) of [2]) are imported directly from [2] and cross-checked through exact monomial-by-monomial agreement with Eqs. (1)–(2) of [3].

### 1.2 Theorem 1 (Global One-Loop No-Fixed-Point Theorem for All $d < 6$)

**Theorem.** *For every spatial dimension $d < 6$ ($\epsilon = 6 - d > 0$), the Gaussian fixed point $(g^{\mathrm{I}}, g^{\mathrm{II}}) = (0,0)$ is the **unique** real zero of the one-loop $\beta$-functions $(\beta_1^{\mathrm{I}}, \beta_1^{\mathrm{II}}) = (0,0)$ in all of $\mathbb{R}^2$ (extending the known absence of a stable fixed point [8, 9] to unconditional global nonexistence).*

**Proof.**
1. If $g^{\mathrm{I}} = 0$, then $\beta_1^{\mathrm{I}} = 0$ and $\beta_1^{\mathrm{II}} = -\frac{\epsilon}{2} g^{\mathrm{II}} - \frac{3}{2}(g^{\mathrm{II}})^3 = -\frac{1}{2} g^{\mathrm{II}}(\epsilon + 3(g^{\mathrm{II}})^2) = 0$. Since $\epsilon > 0$, the only real solution is $g^{\mathrm{II}} = 0$.
2. If $g^{\mathrm{I}} \ne 0$, set $r = g^{\mathrm{II}} / g^{\mathrm{I}} \in \mathbb{R}$. Eliminating $\epsilon / (2 (g^{\mathrm{I}})^2)$ between $\beta_1^{\mathrm{I}} = 0$ and $\beta_1^{\mathrm{II}} = 0$ gives the $\epsilon$-independent cubic identity
   $$8\bigl(r\,b_1^{\mathrm{I}}(1,r) - b_1^{\mathrm{II}}(1,r)\bigr) = -P(r), \qquad P(r) \equiv 10 r^3 - 24 r^2 + 16 r - 1 = 0,$$
   where $b_1^{\mathcal{X}}$ denotes the cubic part of $\beta_1^{\mathcal{X}}$.
3. The derivative $P'(r) = 30 r^2 - 48 r + 16$ vanishes at $r_\pm = (12 \pm 2\sqrt{6})/15$. Certified 80-digit `arb` evaluation shows $P(r_-) > 0$ and $P(r_+) \in [0.8632562509, 0.8632562510] > 0$. Since $P$ is strictly increasing on $(-\infty, r_-)$, strictly decreasing on $(r_-, r_+)$ while remaining strictly positive, and strictly increasing on $(r_+, \infty)$, $P$ has a **unique** real root $r_0$. Because $P(0) = -1 < 0 < 37/100 = P(1/10)$, we have $r_0 \in (0, 1/10)$; 1D Krawczyk yields $r_0 \in [0.069544423733, 0.069544423734]$.
4. On the other hand, the radial equation $\beta_1^{\mathrm{I}} = 0$ requires $b_1^{\mathrm{I}}(1, r_0) = \epsilon / (2(g^{\mathrm{I}})^2) > 0$. Yet
   $$16\,b_1^{\mathrm{I}}(1, r) = -44 r^2 + 104 r - 57 = -(2r - 3)(22r - 19),$$
   which is positive exclusively on $(19/22, 3/2)$. Since $r_0 < 1/10 < 19/22$, we have $b_1^{\mathrm{I}}(1, r_0) \in [-3.1237614197, -3.1237614196] < 0$, contradicting $\epsilon > 0$. $\square$

*(Converse for $d > 6$, $\epsilon < 0$):* Exactly two nontrivial mirror-image pairs of real fixed points emerge, at $(0, \pm\sqrt{|\epsilon|/3})$ and $\pm(g^{\mathrm{I}}_0, r_0 g^{\mathrm{I}}_0)$ with $g^{\mathrm{I}}_0 = \sqrt{|\epsilon|/(2|b_1^{\mathrm{I}}(1,r_0)|)}$, corresponding to the basin-boundary fixed points of [3].

---

## Theorem 2 — Krawczyk-Certified Two-Loop Fixed Point at $d=5$, Bifurcations, and Scheme Uncertainty

Let $\mathbf{F}: \mathbb{R}^n \to \mathbb{R}^n$ be $C^1$, let $X = [\mathbf{m} - \mathbf{r}, \mathbf{m} + \mathbf{r}]$ be a compact interval box, and let $Y \in \mathbb{R}^{n\times n}$ be an invertible preconditioner. Define the Krawczyk operator
$$\mathcal{K}(X) = \mathbf{m} - Y \mathbf{F}(\mathbf{m}) + \bigl(I - Y J_{\mathbf{F}}(X)\bigr)(X - \mathbf{m}).$$
By the Banach fixed-point theorem (Krawczyk's theorem), strict coordinatewise inclusion $\mathcal{K}(X) \subset \operatorname{int}(X)$ certifies that $\mathbf{F}(\mathbf{x}) = \mathbf{0}$ possesses a **unique** root $\mathbf{x}_* \in X$, and moreover $\mathbf{x}_* \in \mathcal{K}(X)$.

### 2.1 Minimal-$\overline{\mathrm{MS}}$ Two-Loop Fixed Point and Bifurcation Dimensions

Executing `krawczyk_nd` in 80-digit `arb` certifies the following unique local roots (`[PASS 3a]`–`[PASS 3b]`):

| Quantity | Certified Outward Interval | Notes |
|---|---|---|
| $g_*^{\mathrm{I}}(d=5)$ | $[1.170961485148, 1.170961485149]$ | Strong coupling ($\mathcal{O}(1)$) |
| $g_*^{\mathrm{II}}(d=5)$ | $[1.384920351091, 1.384920351092]$ | $g_*^{\mathrm{II}}/g_*^{\mathrm{I}} \in [1.1827206690, 1.1827206691] > 1$ (Borel wedge) |
| $\eta^{(2\text{-loop})}(d=5)$ | $[-0.094788245100, -0.094788245099]$ | Negative, consistent with $d < 6$ trend |
| $\nu^{(2\text{-loop})}(d=5)$ | $[0.524623886027, 0.524623886028]$ | Satisfies CCFS bound $\nu \ge 2/5 = 0.4$ [10] |
| $\operatorname{Re}(\lambda_{1,2})(d=5)$ | $[0.527503727847, 0.527503727848]$ | IR-stable ($\beta = \mu\partial_\mu g \implies \operatorname{Re}\lambda > 0$) |
| $\operatorname{Im}(\lambda_{1,2})(d=5)$ | $\pm[0.509130351406, 0.509130351407]$ | Spiraling focus: oscillatory $L^{-\omega_{\mathrm{Re}}}\cos(\omega_{\mathrm{Im}}\ln L+\phi)$ |
| $d_{\mathrm{s}}$ ($\Delta_J = 0$, minimal) | $[4.838849004603, 4.838849004604]$ | Matches "$d_{\mathrm{s}} \approx 4.84$" in [2, 3] |
| $d_{\mathrm{H}}$ ($\operatorname{tr} J = 0$, minimal) | $[5.408237932270, 5.408237932271]$ | Matches "$d_0 = d_{\mathrm{H}} \approx 5.41$" in [2, 3] |
| $d_{\mathrm{H}}^{(-0.55, 0)}$ ([3] scheme) | $[4.868931800056, 4.868931800057]$ | Matches "$d \approx 4.87$" in [3], Sec. III |

For cross-dimensional reference (all Krawczyk-certified in minimal $\overline{\mathrm{MS}}$):
- $d = 3$: $g_*^{\mathrm{I}} \in [1.059884238850, 1.059884238851]$, $g_*^{\mathrm{II}} \in [1.693494898997, 1.693494898998]$, $\eta \in [-0.239678143870, -0.239678143869]$, $\nu \in [0.759583118835, 0.759583118836]$ (in RSB wedge).
- $d = 4$: $g_*^{\mathrm{I}} \in [1.031045079230, 1.031045079231]$, $g_*^{\mathrm{II}} \in [1.524226277384, 1.524226277385]$, $\eta \in [-0.173213454111, -0.173213454110]$, $\nu \in [0.631192400198, 0.631192400199]$ (in RSB wedge).
- $d = 6$: $g_*^{\mathrm{I}} \in [1.456971107520, 1.456971107521]$, $g_*^{\mathrm{II}} \in [1.444813504830, 1.444813504831]$, $\eta \in [-0.003108096794, -0.003108096793]$, $\nu \in [0.430137941686, 0.430137941687]$ (outside RSB wedge: $g_*^{\mathrm{II}}/g_*^{\mathrm{I}} < 1$).

*Qualitative 3-loop Borel context (visual reference only, not certified digits):* In Fig. 2 of [2], conformal-Borel resummation of the 3-loop series terminates near $d \approx 5.05$ and shifts the $d = 5$ values moderately upward to roughly $\nu \approx 0.57\text{–}0.58$, $\eta \approx -0.08$, with two real stability eigenvalues (one near marginality, $\lambda_2 \approx 0.1\text{–}0.2$, and $\lambda_1 \approx 2.5$), removing the spiraling flow.

### 2.2 Certified Scheme-Sensitivity Envelope at $d = 5$ ([3] Normal-Form Family)

Because $g_*^{\mathrm{I}}, g_*^{\mathrm{II}} = \mathcal{O}(1)$ at $d = 5$, two-loop predictions are **not** perturbatively scheme-invariant. Certifying seven fixed points of the coordinate-transformed two-loop RG equations of [3] (all inside the RSB wedge $g_*^{\mathrm{II}}/g_*^{\mathrm{I}} > 1$) yields (`[PASS 3c]`):

| Scheme $(\lambda_1, \lambda_2)$ | $g_*^{\mathrm{I}}$ | $g_*^{\mathrm{II}}$ | $\eta(d=5)$ | $\nu(d=5)$ | Stability eigenvalues $\lambda_{1,2}$ |
|---|---|---|---|---|---|
| Minimal $(0, 0)$ | $[1.170961485148, 1.170961485149]$ | $[1.384920351091, 1.384920351092]$ | $[-0.094788245100, -0.094788245099]$ | $[0.524623886027, 0.524623886028]$ | $[0.527503727847, 0.527503727848] \pm i[0.509130351406, 0.509130351407]$ |
| $(-0.25, 0)$ | $[1.522241781893, 1.522241781894]$ | $[1.679886820824, 1.679886820825]$ | $[-0.158620468799, -0.158620468798]$ | $[0.509798334267, 0.509798334268]$ | $[0.071934545433, 0.071934545434] \pm i[1.822948362836, 1.822948362837]$ |
| $(+0.25, 0)$ | $[0.859097695505, 0.859097695506]$ | $[1.448504310552, 1.448504310553]$ | $[-0.114007770337, -0.114007770336]$ | $[0.612287530728, 0.612287530729]$ | $2.911671, \; 0.637056$ (real pair) |
| $(0, -0.50)$ | $[1.725099988620, 1.725099988621]$ | $[1.823609084776, 1.823609084777]$ | $[-0.348270462844, -0.348270462843]$ | $[0.815640923407, 0.815640923408]$ | $[-0.711037443406, -0.711037443405] \pm i[3.083137944616, 3.083137944617]$ (unstable) |
| $(0, +0.50)$ | $[0.773760080600, 0.773760080601]$ | $[1.396297173212, 1.396297173213]$ | $[-0.185623041182, -0.185623041181]$ | $[0.858141247437, 0.858141247438]$ | $2.583763, \; 1.002488$ (real pair) |
| $(-0.50, +1.00)$ | $[0.653232785543, 0.653232785544]$ | $[1.160646842365, 1.160646842366]$ | $[-0.163277141921, -0.163277141920]$ | $[0.808285974189, 0.808285974190]$ | $1.743936, \; 0.451344$ (real pair) |
| [3] $(-0.55, 0)$ | $[3.141491462992, 3.141491462993]$ | $[3.674851368498, 3.674851368499]$ | $[-4.567591267613, -4.567591267612]$ | $[-0.460622651559, -0.460622651558]$ | $[0.363731353098, 0.363731353099] \pm i[13.613388079763, 13.613388079764]$ |

(Exact 12-digit outward intervals for all real eigenvalue pairs appear in `check_output.txt`.) Even modest $\mathcal{O}(0.25\text{–}0.50)$ reparametrizations drive $\eta$ across $[-0.349, -0.094]$ (and to $-4.568$ in the [3] benchmark, full 7-scheme envelope $[-4.568, -0.094]$), $\nu$ across $[0.509, 0.859]$ (and unphysically negative in $[-0.460622651559, -0.460622651558]$ in the [3] benchmark, violating $\nu \ge 2/5$; full 7-scheme envelope $[-0.461, +0.859]$), and $\operatorname{Re}(\lambda)$ across the Hopf instability $[-0.712, +2.912]$. Thus the two-loop $(6-d)$ prediction carries **massive uncontrolled non-perturbative scheme uncertainty** at $d = 5$ that far exceeds any statistical error bar in $L \le 10$ simulations.

---

## Theorem 3 — Exact Derivation and Truncation Sensitivity of the Zero-$T$ Bethe $M$-Layer $(8-d)$ Expansion

From the one-loop $M$-layer expansion around the zero-temperature Bethe lattice critical point [4, 5] ($\epsilon = 8 - D$):

1. **Exact Dirichlet–Beta integrals.** Changing variables to total length $S = \sum L_i$ and simplex fractions yields
   $$I_2 = \Gamma\!\left(\tfrac{\epsilon}{2}\right) B(3,2) = \tfrac{1}{12}\Gamma\!\left(\tfrac{\epsilon}{2}\right), \qquad
     I_3 = 3\,\Gamma\!\left(\tfrac{\epsilon}{2}\right)\frac{\Gamma(2)\Gamma(2)\Gamma(1)}{\Gamma(5)} = \tfrac{1}{8}\Gamma\!\left(\tfrac{\epsilon}{2}\right), \qquad
     I_4 = \Gamma\!\left(\tfrac{\epsilon}{2}\right) B(3,3) = \tfrac{1}{30}\Gamma\!\left(\tfrac{\epsilon}{2}\right).$$
2. **Exact cancellation of $c \equiv \Gamma(\epsilon/2)/(4\pi)^{D/2}$.** Combining $\chi_2, \chi_3, \chi_2^{\mathrm{dis}}$ gives $\lambda(u) = u + (2 I_4 - I_2 - 2 I_3)(4\pi)^{-D/2} u^2 + \mathcal{O}(u^3) = u - \frac{4}{15} c u^2 + \mathcal{O}(u^3)$. Inverting and differentiating at fixed bare coupling $g$ ($u = g m^{-\epsilon}$) yields
   $$\beta(\lambda) = -\frac{\epsilon}{2}\lambda + \frac{2\epsilon}{15} c \lambda^2 + \mathcal{O}(\lambda^3) \implies c\lambda_c = \frac{15}{4} \quad (\text{exact for all } \epsilon > 0).$$
   The small-$\epsilon$ form reported in Eq. (39) of [4] (Materials and Methods) replaces $(4\pi)^{D/2} \to (4\pi)^4$ and $\Gamma(1+\epsilon/2) \to 1$, giving $\lambda_c^{(0)} = \frac{15}{8}(4\pi)^4 \epsilon$; at $D = 5$ ($\epsilon = 3$), the exact-to-leading ratio is $\lambda_c / \lambda_c^{(0)} = 1/(6\pi^2) \in [0.0168868639, 0.0168868640]$, illustrating the size of finite-$\epsilon$ prefactor shifts. Yet $c$ cancels **identically** from all four one-loop exponents:
   $$\eta = -\frac{\epsilon}{16}, \qquad \bar{\eta} = \frac{3\epsilon}{16}, \qquad \theta = 2 - \frac{\epsilon}{4}, \qquad \omega_{\text{decay}} = +2\beta'(\lambda_c) = +\epsilon.$$
   *(Convention conversion:* [4] writes finite-size corrections as $L^{+\omega}$ with $\omega = -\epsilon + \mathcal{O}(\epsilon^2)$; in PC-005698's $L^{-\omega}$ convention, $\omega_{\text{decay}} = +\epsilon + \mathcal{O}(\epsilon^2) = +3 + \mathcal{O}(\epsilon^2)$ at $d = 5$.)
3. **Exact values at $d = 5$ ($\epsilon = 3$) and $\mathcal{O}(\epsilon^2)$ $\nu$-vs-$1/\nu$ truncation spread (`[PASS 4]`):**
   - $\eta = -3/16 = -0.1875$, $\bar{\eta} = 9/16 = 0.5625$, $\theta = 5/4 = 1.25 > 0$ (consistent with temperature irrelevance near the $T=0$ fixed point), $\omega_{\text{decay}} = 3$, cluster fractal dimension $D_f = (D - \theta + 2 - \eta)/2 = 4 - \frac{11}{32}\epsilon = 95/32 = 2.96875$.
   - From Eq. (42) of [4] (Materials and Methods), $\partial t/\partial m^2 \propto 1 - \frac{u}{2}\frac{D-16}{60}c = 1 + \frac{8+\epsilon}{120} c u$, yielding
     $$\frac{1}{\nu} = 2 - \frac{\epsilon}{4} - \frac{\epsilon^2}{32} + \mathcal{O}(1/M^2).$$
     At $\epsilon = 3$, this produces a **50% truncation spread** purely from choosing whether to expand $\nu$ or keep $1/\nu$ unexpanded (before any unknown $\mathcal{O}(1/M^2)$ two-loop terms!):
     $$\nu_{\mathcal{O}(\epsilon)} = \frac{1}{2} + \frac{3}{16} = \frac{11}{16} = 0.6875, \qquad
       \nu_{\mathcal{O}(\epsilon^2)\text{-ind}} = \frac{1}{2} + \frac{3}{16} + \frac{9}{64} = \frac{53}{64} = 0.828125, \qquad
       \nu_{\text{unexp}} = \frac{32}{31} \in [1.0322580645, 1.0322580646].$$
     All three satisfy the CCFS bound $\nu \ge 2/5 = 0.4$ [10].

---

## Theorem 4 — Exact 4-Replica Replicon Identities and Correlator Inequalities

For any fixed disorder realization $J$ and any distribution $p(s)$ on $\{-1,+1\}^V$, let $m_{\mathbf{x}} = \langle s_{\mathbf{x}} \rangle$, $C_{\mathbf{x}\mathbf{y}} = \langle s_{\mathbf{x}} s_{\mathbf{y}} \rangle - m_{\mathbf{x}} m_{\mathbf{y}}$, and let $s^a, s^b, s^c, s^d$ be four i.i.d. replicas drawn from $p$. Define $Q^{(ab;cd)}(\mathbf{x}) = \frac{1}{2}(s^a_{\mathbf{x}} - s^b_{\mathbf{x}})(s^c_{\mathbf{x}} - s^d_{\mathbf{x}}) \in \{-2, 0, +2\}$.

1. **Exact unbiasedness:** Since $\mathbb{E}[(s^a_{\mathbf{x}} - s^b_{\mathbf{x}})(s^a_{\mathbf{y}} - s^b_{\mathbf{y}})] = 2 C_{\mathbf{x}\mathbf{y}}$, independence of $(a,b)$ and $(c,d)$ yields $\mathbb{E}[Q^{(ab;cd)}(\mathbf{x}) Q^{(ab;cd)}(\mathbf{y})] = C_{\mathbf{x}\mathbf{y}}^2$, and averaging over the disorder $J$ gives $G_R(\mathbf{x}-\mathbf{y}) = \overline{C_{\mathbf{x}\mathbf{y}}^2}$ identically for each of the 3 pairings $(ab;cd), (ac;bd), (ad;bc)$ and their average.
2. **Exact susceptibility ordering $\chi_R \ge \chi_A$:** Comparing Eqs. (2) and (3) of [1] gives $G_R(\mathbf{x}-\mathbf{y}) - G_A(\mathbf{x}-\mathbf{y}) = 2\,\overline{m_{\mathbf{x}} m_{\mathbf{y}} C_{\mathbf{x}\mathbf{y}}}$. Because the covariance matrix $C$ is positive semidefinite for every realization $J$,
   $$\chi_R - \chi_A = \frac{2}{V} \overline{\mathbf{m}^{\mathsf{T}} C \mathbf{m}} \ge 0$$
   holds unconditionally for all $(T, h, L)$, with exact equality at $h = 0$ by $\mathbb{Z}_2$ spin-flip symmetry ($m_{\mathbf{x}} = 0$).
3. **Momentum dominance and positivity:** For a translation-invariant lattice, $\widetilde{G}_R(\mathbf{k}) = V^{-1}\mathbb{E}\bigl[\bigl|\sum_{\mathbf{x}} Q^{(ab;cd)}(\mathbf{x}) e^{i\mathbf{k}\cdot\mathbf{x}}\bigr|^2\bigr] \ge 0$, and pointwise non-negativity $G_R(\mathbf{r}) \ge 0$ implies $|\widetilde{G}_R(\mathbf{k})| \le \sum_{\mathbf{r}} G_R(\mathbf{r}) = \widetilde{G}_R(\mathbf{0})$, so $0 \le \widetilde{G}_R(\mathbf{k}) \le \widetilde{G}_R(\mathbf{0})$ for every wavevector $\mathbf{k}$.
4. **Local amplitude and Jensen bound:** $G_R(\mathbf{0}) = \overline{(1 - m_{\mathbf{x}}^2)^2} \in [0,1]$, and convexity of $u \mapsto (1-u)^2$ yields $G_R(\mathbf{0}) \ge (1 - q_{\mathrm{EA}})^2$ with $q_{\mathrm{EA}} = V^{-1}\sum_{\mathbf{x}} \overline{m_{\mathbf{x}}^2}$.

All four statements are verified exhaustively in exact `fractions.Fraction` arithmetic over all $8^4 = 4096$ four-replica tuples on an asymmetric positive 3-site probability distribution (`[PASS 5]`: $\chi_R - \chi_A = 30224/390625 = 0.07737344$, Jensen $0.93072043 \ge 0.92981020$, exact zero magnetization for $\mathbb{Z}_2$-symmetrized weights).

---

## Section 5 — Certified FSS Comparison Against Published $L \le 10$ Data (arXiv:2510.14446, Table 6)

Using the **exact quotient-method finite-$s$ kernel** for a single leading irrelevant correction $\eta_{\mathrm{eff}}(L_1, L_2) = \eta_\infty + \tilde{A}_\eta K(L_1, L_2; \omega)$ (and analogously for $\nu$), where
$$K(L_1, L_2; \omega) = \frac{L_1^{-\omega} - L_2^{-\omega}}{\ln(L_2/L_1)},$$
we test the published $R_{12}$-crossing effective exponents of [1] (Table 6, `Table:exponentesH75`: $L_2 = L_1 + 1$ for $L_1 \in \{6,7,8,9\}$ and $L_2 = L_1 + 2$ for $L_1 \in \{6,7,8\}$). Because consecutive pairs share lattice sizes, we also test the two **strictly disjoint** subsets $\{(6,7),(8,9)\}$ and $\{(7,8),(9,10)\}$ (`[PASS 6]`).

### 5.1 Fixed-Intercept $\eta$ Compatibility Tests

| Subset (dof) | Minimal 2-loop ($\eta=-0.094788, \omega=0.527504$) | Bethe $\mathcal{O}(\epsilon)$ ($\eta=-3/16, \omega=3$) | Bethe $\eta=-3/16$, $\omega_{\mathrm{eff}}=1.0$ | 2-loop $\eta=-0.094788$, $\omega_{\mathrm{eff}}=1.5$ |
|---|---|---|---|---|
| $L_2=L_1+1$ (3) | $\chi^2 \in [23.001827, 23.001828]$, $p \in [0.000040, 0.000041]$, $\tilde{A} \in [1.631990, 1.631991]$ | $\chi^2 \in [103.688089, 103.688090]$, $p < 2.503\times 10^{-22}$, $\tilde{A} \in [47.202112, 47.202113]$ | $\chi^2 \in [2.576100, 2.576101]$, $p \in [0.461694, 0.461695]$ | $\chi^2 \in [1.899553, 1.899554]$, $p \in [0.593514, 0.593515]$ |
| $L_2=L_1+2$ (2) | $\chi^2 \in [6.160741, 6.160742]$, $p \in [0.045942, 0.045943]$, $\tilde{A} \in [1.577904, 1.577905]$ | $\chi^2 \in [49.674742, 49.674743]$, $p < 1.635\times 10^{-11}$, $\tilde{A} \in [51.924813, 51.924814]$ | $\chi^2 \in [0.124030, 0.124031]$, $p \in [0.939868, 0.939869]$ | $\chi^2 \in [0.233228, 0.233229]$, $p \in [0.889928, 0.889929]$ |
| Disjoint $\{(6,7),(8,9)\}$ (1) | $\chi^2 \in [5.032657, 5.032658]$, $p \in [0.024873, 0.024874]$, $\tilde{A} \in [1.775098, 1.775099]$ | $\chi^2 \in [54.055294, 54.055295]$, $p < 1.950\times 10^{-13}$, $\tilde{A} \in [43.978049, 43.978050]$ | $\chi^2 \in [0.108194, 0.108195]$, $p \in [0.742209, 0.742210]$ | $\chi^2 \in [0.893075, 0.893076]$, $p \in [0.344645, 0.344646]$ |
| Disjoint $\{(7,8),(9,10)\}$ (1) | $\chi^2 \in [5.374763, 5.374764]$, $p \in [0.020430, 0.020431]$, $\tilde{A} \in [1.449968, 1.449969]$ | $\chi^2 \in [23.449885, 23.449886]$, $p \in [0.000001, 0.000002]$, $\tilde{A} \in [55.716826, 55.716827]$ | $\chi^2 \in [0.163791, 0.163792]$, $p \in [0.685689, 0.685690]$ | $\chi^2 \in [0.029858, 0.029859]$, $p \in [0.862810, 0.862811]$ |

*Exact physical interpretation:* Under a single monotone $L^{-\omega}$ correction on $L \in [6,10]$, the rapid drop $\eta(6,7) = 0.271(14) \to \eta(9,10) = 0.10(2)$ decays far **too slowly** for Bethe $\mathcal{O}(\epsilon)$ $\omega = 3$ (even on strictly disjoint pairs, $p < 2\times 10^{-6}$) and noticeably **too fast** for minimal 2-loop $\omega_{\mathrm{Re}} = 0.5275$ ($p \approx 0.020\text{–}0.025$ on disjoint pairs; $p \approx 4\times 10^{-5}$ on all four $L+1$ pairs, ignoring correlations). **However, neither asymptotic $\eta$ prediction is ruled out** once scheme/higher-order shifts in $\omega$ are included: shifting $\omega_{\mathrm{eff}}$ to $1.0$ (for Bethe $\eta = -3/16$) or $1.5$ (for 2-loop $\eta = -0.0948$) gives excellent fits ($\chi^2/\text{dof} \le 0.90$ across all four subsets!). Notably, **both** compatible fits predict that $\eta_{\mathrm{eff}}(L, L+1)$ will not even cross zero until $L_{\eta=0} \in [15.004842, 15.004843]$ (Bethe, $\omega_{\mathrm{eff}}=1.0$) or $[15.373060, 15.373061]$ (2-loop, $\omega_{\mathrm{eff}}=1.5$) — and not until $[65.035008, 65.035010]$ under minimal 2-loop $\omega = 0.5275$.

### 5.2 Fixed-Intercept $\nu$ Tests and Free-Intercept Degeneracy

For $\nu(L_1, L_2)$ on $L_2 = L_1 + 1$ (3 dof) and $L_2 = L_1 + 2$ (2 dof):
- Minimal 2-loop ($\nu = 0.524624, \omega = 0.527504$): $\chi^2 \in [6.217866, 6.217867]$ ($p \approx 0.101$) and $[2.764588, 2.764589]$ ($p \approx 0.251$).
- Bethe $\mathcal{O}(\epsilon)$ ($\nu = 11/16, \omega = 3$): $\chi^2 \in [5.450344, 5.450345]$ ($p \approx 0.142$) and $[1.318773, 1.318774]$ ($p \approx 0.517$).
- Bethe unexpanded $1/\nu$ ($\nu = 32/31, \omega = 3$): **strongly disfavored** ($\chi^2 \in [22.986181, 22.986182]$, $p \approx 4\times 10^{-5}$ on $L+1$; $[19.163341, 19.163342]$, $p \approx 6.9\times 10^{-5}$ on $L+2$).

Free-intercept WLS on $L_2 = L_1 + 1$ (2 dof) shows extreme $(\omega, y_\infty)$ degeneracy across $\omega \in [0.5275, 3.7]$ (where $3.7(4)$ is the $h=0$ exponent of [1]): every $\omega$ yields nearly identical $\chi^2_\eta \in [1.898653, 2.565845]$ and $\chi^2_\nu \in [1.003647, 1.862645]$, while $\eta_\infty$ sweeps from $-0.618(114)$ ($\omega=0.5275$) through $-0.238(61)$ ($\omega=1.0$) and $-0.096(42)$ ($\omega=1.5$) to $+0.071(20)$ ($\omega=3.7$), and $\nu_\infty$ sweeps from $-1.10(78)$ to $+0.475(108)$. Thus $L \le 10$ data cannot jointly identify $(\nu_\infty, \eta_\infty, \omega)$ without stronger FSS control (and note Table 6 itself bypasses the $d=5$ zero-momentum anomaly by using $R_{12}$, whereas subleading $L^{-2\omega}$ or oscillatory terms from complex $\lambda_{1,2}$ remain untested).

---

## Section 6 — Forensic Audit of the Accompanying 4-Replica Monte Carlo Run

The scrubbed archive `data/pc5698_run_summary.json.gz` (compressed SHA-256 `feda116c0326fdb4456c8245edea3490304b21b59e18088c101058a40a27c45a`, raw JSON SHA-256 `7a3f4e86e5e4cc3c4043d35e92d516818579c5503ae768319ad908f49e73660c`) records an independent 4-replica Parallel Tempering simulation on $L \in \{4,6,8,10\}$ at $h=0.075$ (`[PASS 7]`).

### 6.1 Solver Algebra and High-$T$ Loop-Expansion Check (No Implementation Bug Found)

- Recomputing $\xi_R/L$ from stored $\chi_R(\mathbf{0})$ and $\chi_R(\mathbf{k}_{\min})$ reproduces every entry to $< 5 \times 10^{-8}$ (8-significant-digit JSON formatting).
- Exact enumeration of simple 4- and 6-cycles per site on $\mathbb{Z}_L^5$ yields $(n_4, n_6) = (45/4, 240)$ at $L=4$, $(10, 1085/6)$ at $L=6$, and $(10, 180)$ for $L \ge 8$. The quenched bimodal $\pm J$ high-temperature energy per spin through 6-cycles is
  $$e_{\mathrm{HT6}}(\beta) = -5 t - h\tanh(\beta h) + \frac{4 n_4 t^7(1-t^2)}{1-t^8} + \frac{6 n_6 t^{11}(1-t^2)}{1-t^{12}}, \qquad t = \tanh\beta.$$
  At the highest temperature of each lattice size, $e_{\mathrm{MC}}(T_{\max}) - e_{\mathrm{HT6}}(T_{\max})$ lies in $[0.001354, 0.001355]$ ($L=4, T=2.75$, $+1.79\sigma$), $[-0.000162, -0.000161]$ ($L=6, T=2.70$, $-0.41\sigma$), $[-0.000750, -0.000749]$ ($L=8, T=2.65$, $-2.87\sigma$), and $[-0.000334, -0.000333]$ ($L=10, T=2.60$, $-1.33\sigma$), confirming correct Hamiltonian, coordination $z=10$, $\pm 1$ bond distribution, periodic boundaries, and Metropolis detailed balance. (Note that $e_{\mathrm{HT6}}$ sums isolated simple 4- and 6-cycles and omits higher-order terms starting at 7-edge dominoes $\mathcal{O}(t^{14})$ and 8-cycles $\mathcal{O}(t^{15})$, which partially cancel at $T \approx 2.60\text{–}2.75$ and plausibly account for the modest $-2.87\sigma$ offset at $L=8$, $T=2.65$.)

### 6.2 Quantitative Disqualification (Severe Under-Equilibration and Missing $R_{12}$)

| $L$ | $N_{\mathrm{samp}}$ (deficit vs [1]) | Therm / Meas MCS | PT acc. | $h_2 > h_1$ | $|z_{\text{naive}}| > 2$ | $|z_{\text{naive}}| > 3$ | $\max z_{\text{naive}}$ | Non-mono $\xi_R/L$ |
|---:|---:|---:|---|---:|---:|---:|---:|---:|
| 4 | 512 (—) | 4096 / 8192 | [0.71, 0.77] | 10/20 | 0/20 | 0/20 | $+0.81$ | 0/19 |
| 6 | 256 (100$\times$) | 4096 / 8192 | [0.53, 0.60] | 0/28 | 5/28 | 0/28 | $-2.17$ | 0/27 |
| 8 | 128 (100$\times$) | 2048 / 4096 | [0.47, 0.53] | **40/40** | **35/40** | **24/40** | **$+4.33$** | 3/39 |
| 10 | 48 (213$\times$) | 1024 / 2048 | [0.49, 0.54] | **56/56** | **56/56** | **55/56** | **$+14.44$** | **12/55** |

Here $z_{\text{naive}} = (\xi_R/L\rvert_{h_2} - \xi_R/L\rvert_{h_1}) / \mathrm{SE}_{\text{full}}$ is an indicative drift diagnostic (temperatures within a sample are correlated via PT swaps, and the full-window jackknife SE omits half-window pairing; the uniform $+1$ sign across all 40 $L=8$ and all 56 $L=10$ temperatures and $+14.44$ maximum ratio unambiguously prove ongoing growth from a random high-$T$ start). Consequently:
- Every crossing involving $L = 10$ disappears (`(4,10)`, `(6,10)`, `(8,10)`: not found).
- Pair `(6,8)` crosses at $T_c = 2.32331$ with unphysical **$\nu_{\mathrm{eff}} = -0.8014368$** and **$\eta_{\mathrm{eff}} = -1.24816$** (from raw two-point finite-difference slopes with no error bars); in `half1` the crossing vanishes entirely, and in `half2` it jumps to $T_c = 1.96522$.
- Pair `(4,6)` gives $T_c = 2.516607$ ($\nu_{\mathrm{eff}} = 0.8406062$, $\eta_{\mathrm{eff}} = 0.01239077$); `(4,8)` jumps from $1.96507$ (`half1`) to $2.47737$ (`half2`).
- Crucially, the run omits **$R_{12} = \widetilde{G}_R(\mathbf{k}_1)/\widetilde{G}_R(\mathbf{k}_2)$**, $\chi_A$, $\lambda_r$ (3-, 4-, 6-replica), $P(q)$, and sample-by-sample autocorrelation equilibration (Billoire et al. 2018 [7]). It relies solely on the anomalous $\mathbf{k}=\mathbf{0}$ mode identified in [1].

**Specification for future decisive numerical work:** A multi-spin-coded (128-bit/256-bit SIMD) 6-replica PT solver computing $R_{12}$, $\widetilde{G}_R(\mathbf{0},\mathbf{k}_1,\mathbf{k}_2)$, $\chi_A$, $\lambda_r$, and $P(q)$ with sample-by-sample $\mathcal{N}_{\mathrm{sim}} > 30\tau_{\mathrm{int},f^*}$ equilibration [7] on $L \in \{6,7,8,9,10,11,12\}$ (extending to $L = 14\text{–}16$ if feasible) near $T \in [2.15, 2.65]$ is required before a controlled thermodynamic-limit extrapolation of $(\nu, \eta, \omega)$ can be attempted.

---

## References (Crossref-Verified and HTTP-Checked)

1. M. Aguilar-Janita, V. Martin-Mayor, J. Moreno-Gordo, and J. J. Ruiz-Lorenzo, *Evidence of de Almeida–Thouless line below six dimensions*, J. Stat. Mech. (2025) 113301. DOI: `10.1088/1742-5468/ae1a4a`, https://arxiv.org/abs/2510.14446
2. P. Charbonneau and S. Yaida, *Nontrivial Critical Fixed Point for Replica-Symmetry-Breaking Transitions*, Phys. Rev. Lett. **118**, 215701 (2017). DOI: `10.1103/PhysRevLett.118.215701`, https://arxiv.org/abs/1607.04217
3. P. Charbonneau, Y. Hu, A. Raju, J. P. Sethna, and S. Yaida, *Morphology of renormalization-group flow for the de Almeida–Thouless–Gardner universality class*, Phys. Rev. E **99**, 022132 (2019). DOI: `10.1103/PhysRevE.99.022132`, https://arxiv.org/abs/1808.02767
4. M. C. Angelini, S. Palazzi, G. Parisi, and T. Rizzo, *Critical exponents of the spin-glass transition in a field at zero temperature*, Proc. Natl. Acad. Sci. U.S.A. **122**, e2511882122 (2025). DOI: `10.1073/pnas.2511882122`, https://arxiv.org/abs/2502.21089
5. M. C. Angelini, C. Lucibello, G. Parisi, G. Perrupato, F. Ricci-Tersenghi, and T. Rizzo, *Unexpected Upper Critical Dimension for Spin Glass Models in a Field Predicted by the Loop Expansion around the Bethe Solution at Zero Temperature*, Phys. Rev. Lett. **128**, 075702 (2022). DOI: `10.1103/PhysRevLett.128.075702`
6. M. Aguilar-Janita, V. Martin-Mayor, J. Moreno-Gordo, and J. J. Ruiz-Lorenzo, *Evidence of a second-order phase transition in the six-dimensional Ising spin glass in a field*, Phys. Rev. E **109**, 055302 (2024). DOI: `10.1103/PhysRevE.109.055302`, https://arxiv.org/abs/2306.00569
7. A. Billoire, L. A. Fernandez, A. Maiorano, E. Marinari, V. Martin-Mayor, J. Moreno-Gordo, G. Parisi, F. Ricci-Tersenghi, and J. J. Ruiz-Lorenzo, *Dynamic variational study of chaos: spin glasses in three dimensions*, J. Stat. Mech. (2018) 033302. DOI: `10.1088/1742-5468/aaa387`
8. A. J. Bray and S. A. Roberts, *Renormalisation-group approach to the spin glass transition in finite magnetic fields*, J. Phys. C: Solid State Phys. **13**, 5405–5412 (1980). DOI: `10.1088/0022-3719/13/29/019`
9. I. R. Pimentel, T. Temesvári, and C. De Dominicis, *Spin-glass transition in a magnetic field: A renormalization group study*, Phys. Rev. B **65**, 224420 (2002). DOI: `10.1103/PhysRevB.65.224420`
10. J. T. Chayes, L. Chayes, D. S. Fisher, and T. Spencer, *Finite-Size Scaling and Correlation Lengths for Disordered Systems*, Phys. Rev. Lett. **57**, 2999–3002 (1986). DOI: `10.1103/PhysRevLett.57.2999`
11. R. A. Baños et al. (Janus Collaboration), *Thermodynamic glass transition in a spin glass without time-reversal symmetry*, Proc. Natl. Acad. Sci. U.S.A. **109**, 6452–6456 (2012). DOI: `10.1073/pnas.1203295109`
12. L. Klein, J. Adler, A. Aharony, A. B. Harris, and Y. Meir, *Series expansions for the Ising spin glass in general dimension*, Phys. Rev. B **43**, 11249–11273 (1991). DOI: `10.1103/PhysRevB.43.11249`
13. J. Höller and N. Read, *One-step replica-symmetry-breaking phase below the de Almeida–Thouless line in low-dimensional spin glasses*, Phys. Rev. E **101**, 042114 (2020). DOI: `10.1103/PhysRevE.101.042114`
14. B. Vedula, M. A. Moore, and A. Sharma, *Evidence that the de Almeida–Thouless transition disappears below six dimensions*, Phys. Rev. E **110**, 054131 (2024). DOI: `10.1103/PhysRevE.110.054131`
