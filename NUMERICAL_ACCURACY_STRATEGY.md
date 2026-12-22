# Numerical Accuracy & Precision Strategy

**Core Rule:** IEEE-754 **FP64 (`f64`, 53-bit significand, $\epsilon_{\text{mach}} \approx 2.22 \times 10^{-16}$)** is the **non-negotiable scientific reference precision** for `OpenQC`.

---

## 1. Why FP32 Alone Fails in Quantum Chemistry

In electronic structure theory, total energies of even small molecules are $-76\ E_h$ (water) to $-1000+\ E_h$ (organometallics), while **chemical accuracy** requires resolving energy differences of **1 kcal/mol $\approx 1.6 \times 10^{-3}\ E_h$** and conformational/vibrational differences of **$\sim 10^{-5}\ E_h$**.

- With **FP32 (`f32`)**, $\epsilon_{\text{mach}} \approx 1.19 \times 10^{-7}$. Subtracting two numbers near $-1000\ E_h$ loses $\sim 10$ bits immediately, leaving rounding noise around $10^{-4}\ E_h$—**100× worse** than SCF convergence requirements ($10^{-8}\ E_h$)!
- Furthermore, overlap matrices $S$ in diffuse basis sets (`aug-cc-pVDZ`, `6-311++G(d,p)`) commonly have condition numbers $\kappa(S) \sim 10^5\text{--}10^8$, causing catastrophic loss of orthogonality in FP32.

---

## 2. Target Numerical Tolerances (FP64 Baseline)

| Quantity / Stage | Default Target Tolerance | Strict / Tight Mode | Notes |
|---|---|---|---|
| **1e- Integrals ($S, T, V_{ne}$)** | $< 10^{-14}$ vs. analytic ref | $< 10^{-15}$ | Must satisfy symmetry $S = S^T$ bitwise or $< 10^{-15}$ |
| **2e- ERI Schwarz Cutoff** | $10^{-12}$ (G16 default) | $10^{-14}$ | Configurable; never looser than $10^{-10}$ for gradients |
| **Overlap Eigenvalue Threshold** | $\lambda_{\min}(S) \ge 10^{-7}$ | $10^{-6}$ (canonical ortho) | Drop linearly dependent combinations cleanly & warn user |
| **SCF Energy Convergence ($\Delta E$)** | $10^{-8}\ E_h$ | $10^{-10}\ E_h$ | Paired with density convergence |
| **SCF Density RMS ($\Delta P_{\text{rms}}$)** | $10^{-8}$ (G16 default) | $10^{-9}$ | Max $\|\Delta P_{ij}\| < 10^{-6}$ |
| **DFT Electron Count ($\int \rho\,d\mathbf{r}$)** | Error $< 10^{-5}\ e^-$ | $< 10^{-6}\ e^-$ | Sanity-checks grid quality (`UltraFine` `(99,590)` default) |
| **Analytical vs. Numerical Gradient** | $< 10^{-6}\ E_h / a_0$ | $< 10^{-7}\ E_h / a_0$ | Tested on every gradient kernel in CI |
| **Geometry Opt Convergence** | Max F $< 4.5\times 10^{-4}$, RMS F $< 3.0\times 10^{-4}$ | `Tight`: $1.5\times 10^{-5}$ / $1.0\times 10^{-5}$ | Matches standard G16 `Opt` force/displacement thresholds |

---

## 3. Mixed-Precision Policy (Where FP32 Is & Is Not Allowed)

Mixed precision (e.g., FP32 or TF32) is **forbidden** in final energy evaluation, eigensolves, DIIS linear solves, or gradients. It may be considered **only in Phase 5+** under three strict guardrails:

1. **Permitted Roles:**
   - Pre-screening / Schwarz bound estimation (conservative upper bounds).
   - Early coarse SCF cycles ($|\Delta P_{\text{rms}}| > 10^{-3}$) or integral-direct ERI batches for very large shells where small-magnitude shell quartets ($< 10^{-5}$) use FP32 and large quartets use FP64, **immediately followed by full FP64 polishing cycles**.
2. **Mandatory Numerical Error Monitoring:**
   - Every GPU/mixed-precision run must finish its last SCF iterations in pure FP64 (or double-double emulation where verified) and log $|\Delta E_{\text{CPU-FP64}}|$ on test suites.
3. **Explicit Rejection Rule:** If a GPU lacks hardware FP64 (or FP64 is slower than CPU + transfer), the capability router transparently keeps the calculation on CPU FP64 rather than returning degraded FP32 results.

---

## 4. Numerical Stability Safeguards

- **Canonical Orthogonalization:** Use eigendecomposition of $S$ (not naive Cholesky alone) when $\kappa(S) > 10^5$, projecting out near-linearly-dependent eigenvectors with $\lambda_i < 10^{-7}$.
- **Deterministic Reductions:** Parallel Fock accumulation in `rayon` or GPU atomics can vary in summation order by $10^{-14}\ E_h$; for bit-reproducible test mode, use fixed chunk ordering or compensated (Kahan/Neumaier) summation.
- **SCF Convergence Aids:** Damping, virtual orbital level shifting, DIIS error reset on stall, and automatic fallback from DIIS to SOSCF / steepest-descent / quadratic convergence (analogous to `SCF=YQC`).
- **Grid & Density Positivity Guards:** Clamp $\rho(\mathbf{r}_g) < 10^{-20}$ before passing to `libxc` to prevent `NaN` from $\rho^{1/3}$ or $\ln\rho$ singularities.
