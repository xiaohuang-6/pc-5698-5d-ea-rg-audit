# PC-005698 — Certified Two-Loop $(6-d)$ & Bethe $M$-Layer $(8-d)$ Analysis, Replicon Identities, and Audited 5D EA Dataset (`partial_result`)

## Status & Scope
- **Claim type:** `partial_result` (does **not** determine asymptotic thermodynamic-limit $(\nu, \eta, \omega)$ beyond $L \le 10$).
- **Why scoped honestly:** The accompanying independent 4-replica Parallel Tempering Monte Carlo run (`data/pc5698_run_summary.json.gz`, $L \in \{4,6,8,10\}$, $h=0.075$) passes exact high-$T$ Hamiltonian checks yet is **disqualified from exponent extraction** by severe under-equilibration (`L=10`: `56/56` temperatures drift upward, `55/56` with $|z_{\text{naive}}| > 3$, max $+14.44$; `L=8`: `40/40` drift upward, max $+4.33$), 100–213$\times$ sample-count deficits vs Aguilar-Janita et al. (2025), and omission of $R_{12}$. Published $L \le 10$ $R_{12}$ data (`arXiv:2510.14446`, Table 6) also cannot jointly pin down $(\nu, \eta, \omega)$.

## Key Verified Results (`python-flint` `arb`, 80 dps, outward `Decimal` rounding)
1. **Exact Two-Loop $(6-d)$ Algebra & One-Loop No-FP Theorem:** Independent $n=6$ Gram–Schmidt replicon basis check ($\max|\text{err}| \le 2.09\times 10^{-75}$), exact $n=0$ 't Hooft identity, exact `Fraction` match between Charbonneau–Yaida (2017) and Charbonneau–Hu–Raju–Sethna–Yaida (2019), and global proof that for every $d < 6$ the Gaussian fixed point $(0,0)$ is the **unique** real zero of the one-loop $\beta$-functions in $\mathbb{R}^2$ ($r_0 \in [0.069544423733, 0.069544423734]$, $P(r_+) \in [0.8632562509, 0.8632562510]$, $b_1^{\mathrm{I}}(1,r_0) \in [-3.1237614197, -3.1237614196]$).
2. **Krawczyk-Certified Two-Loop Fixed Point ($d=5$), Bifurcations & Scheme Sensitivity:**
   - Minimal $\overline{\mathrm{MS}}$ ($d=5$): $g_*^{\mathrm{I}} \in [1.170961485148, 1.170961485149]$, $g_*^{\mathrm{II}} \in [1.384920351091, 1.384920351092]$ ($g_*^{\mathrm{II}}/g_*^{\mathrm{I}} > 1$), $\eta \in [-0.094788245100, -0.094788245099]$, $\nu \in [0.524623886027, 0.524623886028]$, spiraling eigenvalues $\lambda_{1,2} \in [0.527503727847, 0.527503727848] \pm i[0.509130351406, 0.509130351407]$.
   - Bifurcations (3D Krawczyk): $d_{\mathrm{s}} \in [4.838849004603, 4.838849004604]$, $d_{\mathrm{H}} \in [5.408237932270, 5.408237932271]$, and CHRSY19 benchmark $d_{\mathrm{H}}^{(-0.55,0)} \in [4.868931800056, 4.868931800057]$.
   - Scheme envelope across 7 $(\lambda_1,\lambda_2)$ normal forms at $d=5$: $\eta$ spans $[-4.568, -0.094]$, $\nu$ spans $[-0.461, +0.859]$ (unphysically negative in CHRSY19 $(-0.55,0)$), and $\operatorname{Re}(\lambda)$ spans $[-0.712, +2.912]$ (crossing the Hopf instability).
3. **Zero-$T$ Bethe $M$-Layer $(8-d)$ Expansion ($\epsilon=3$):** Exact Dirichlet integrals ($1/12, 1/8, 1/30$), exact cancellation of $\Gamma(\epsilon/2)/(4\pi)^{D/2}$, $\eta=-3/16$, $\bar\eta=9/16$, $\theta=5/4>0$, $\omega_{\text{decay}}=3$ ($L^{-\omega}$ convention), $D_f=95/32$, and 50% $\mathcal{O}(\epsilon^2)$ truncation spread $\nu_{\mathcal{O}(\epsilon)}=11/16=0.6875$ vs $\nu_{\mathcal{O}(\epsilon^2)\text{-ind}}=53/64=0.828125$ vs $\nu_{\text{unexp}}=32/31\in[1.0322580645,1.0322580646]$.
4. **Exact 4-Replica Identities:** Algebraic + exhaustive 4096-tuple exact `Fraction` check of 3-pairing replicon unbiasedness, $\chi_R - \chi_A = \frac{2}{V}\overline{\mathbf{m}^{\mathsf{T}} C \mathbf{m}} \ge 0$, $0 \le \widetilde{G}_R(\mathbf{k}) \le \widetilde{G}_R(\mathbf{0})$, and $G_R(\mathbf{0}) \ge (1 - q_{\mathrm{EA}})^2$.
5. **Certified FSS Comparison vs `arXiv:2510.14446` Table 6 ($R_{12}$):** With the exact quotient-method kernel $K(L_1,L_2;\omega)$, fixed Bethe $\mathcal{O}(\epsilon)$ ($\eta=-3/16, \omega=3$) is strongly inconsistent ($\chi^2 \in [103.688089, 103.688090]$/3 dof on $L+1$; $[54.055294, 54.055295]$ and $[23.449885, 23.449886]$/1 dof on disjoint subsets), and minimal 2-loop ($\eta=-0.0948, \omega=0.5275$) is moderately disfavored ($\chi^2 \in [23.001827, 23.001828]$/3 dof; $[5.032657, 5.032658]$ and $[5.374763, 5.374764]$/1 dof disjoint). Shifting $\omega_{\mathrm{eff}}$ to $1.0$ (Bethe) or $1.5$ (2-loop) yields $\chi^2/\text{dof} \le 0.90$ across all subsets and predicts $\eta_{\mathrm{eff}}(L,L+1)$ first crosses zero at $L_{\eta=0} \in [15.004842, 15.373061]$ (vs $[65.035008, 65.035010]$ under $\omega=0.5275$).
6. **Forensic Archive Audit:** Exact 5D periodic-torus high-$T$ loop expansion through 6-cycles matches `e_MC(T_max)` within $[-0.000750, +0.001355]$ for all four sizes $L \in \{4,6,8,10\}$, confirming the simulation failed due to equilibration/statistics/missing-$R_{12}$ rather than a Hamiltonian bug.

## Verification
```sh
sh verify.sh | diff -u check_output.txt -
```
All 7 certified checks pass with `SUMMARY_JSON` `"status": "PASS"`, byte-identical replay, and 6/6 tamper rejections (`python3 -B verify.py --tamper <case>` for `beta1_coeff`, `eta_sign`, `krawczyk_box`, `bethe_omega_sign`, `table6_datum`, `archive_corrupt`).

## Files
- `proof.md` — full mathematical proofs, certified tables, data audit, and Crossref-verified references
- `verify.py` / `verify.sh` — self-contained 80-digit `python-flint arb` + exact `Fraction` verifier with 6 tamper modes
- `check_output.txt` — exact captured stdout of `sh verify.sh`
- `data/pc5698_run_summary.json.gz` — deterministic scrubbed summary archive (SHA-256 verified inside `verify.py`)
- `candidate.json` — structured submission metadata
- `log.md` — concise verification log

## Reproduction and provenance

Run `sh verify.sh` in this directory. The recorded output is in [check_output.txt](check_output.txt). The derivation is in [proof.md](proof.md) and the research summary in [log.md](log.md).

[Timestamped research trajectory](trace/events.jsonl) includes the recoverable research tool calls, their outputs and final verification. Each row is one pair. Timestamps are in UTC. Earlier screening results need not be part of the proof. Event names beginning with A refer to Antigravity and C to Codex. The last row records a fresh run of the packaged check. Failed attempts are retained where logged. The source harness may have truncated output. External works may be represented by their locators. Private conversation, internal reasoning, unrelated operations, local identifiers and access details are excluded or redacted. Historical commands depend on session state and should not be executed.

Original text and data are offered under CC BY 4.0 and original code under Apache-2.0. External sources remain subject to their own terms.
