# A Dual-Operator Measurement Primitive for Single-Channel Scalar Time Series v3.0: IDV Damping Caliper + T Blind-State Gatekeeper

**tygtDc, Deep Research · Ma Ka Po**
(Correspondence: drtygtdc@gmail.com)
License: CC BY 4.0 ｜ Version 3.0 (2026-12-06) ｜ Open implementation: `pip install dampmeter` (v3.0.0)

---

## In plain language first

Given a single recorded number per time step — ECG, grid frequency, sensor readings, a climate index — we want two answers: **how fast does the system recover after a disturbance?** and **when can these readings not be trusted?** This primitive provides two independent instruments: IDV measures the former (effective damping time τ), T watches for the latter (a fail-loud gatekeeper). Neither requires high-dimensional reconstruction or reanalysis-grade data; both run in milliseconds on edge devices. Every claim ships with pre-registered acceptance criteria and documented failure boundaries — including three calibration results new in this version: a quantitative error bound for τ estimators against known ground truth, a strict separation between *event-recovery time* and *memory time*, and a power law for how coarse sampling systematically inflates readings.

---

## Problem definition

Classical nonlinear-dynamics workflows reconstruct high-dimensional attractors from full-field grids at heavy computational cost, are noise-fragile, and mostly deliver *indirect inference* (cross-system convergent cross mapping / teleconnection). We instead present a lightweight **dual-operator measurement primitive built on one scalar channel**, distilled from cross-domain field tests (stratospheric polar vortex, Greenland ice sheet, bearing run-to-failure, ECG, typhoon tracks):

- **IDV (primary operator) — the individual damping caliper**: measures a system's *recovery capacity* inside a stable attractor, outputting the effective damping time constant τ (γ = 1/τ). Three independent estimators converge, with a shuffle-null self-check — convergence is not "goodness of fit" but an *identity check*: this constant really exists.
- **T (backup operator) — the blind-state gatekeeper**: produces no signal of its own; its output is intrinsically negative — an alarm for *when directional readings become untrustworthy*. Cross-domain evidence (typhoon recurvature, ECG ectopic beats, vortex wave-2 split) shows the unified physical trigger is **detachment from the previously stable attractor state (State Detachment / topological rearrangement)** — not raw energy or ambient noise.

Both operators are one species: **meta-operators** — they measure not the phenomenon but the *trustworthiness of measuring it*. IDV answers "what is this system's recovery constant, and is it real"; T answers "when will these readings lie to you".

> **Terminology.** "Recovery capacity / effective damping" means the dissipative time constant τ, **not** potential-well stiffness (curvature, ω₀²) — the latter must be measured independently from oscillation frequency and is out of scope. Any analogy to "stiffness" must carry this caveat.
>
> **One word, one meaning (from v3.0).** "Median τ" previously denoted two calibers at once (three-test vs four-test median). From v3.0 these are two explicit fields (`median_tau`, `median_tau_legacy`); every quoted number must state its caliber.

---

## 1. IDV: direct measurement of attractor-recovery damping (the backbone)

### 1.1 Definition and estimators

Within a stationary window (assumptions: stationary window + effective linear relaxation), three independent estimators measure the same τ from one system's own scalar series:

| Estimator | Caliber |
|---|---|
| τ₁ | linear autocorrelation (ACF) e-fold |
| τ₂ | distance-correlation e-fold (nonlinear, shift-invariant; cross-checks implementation errors) |
| τ₃ | transient impulse ring-down (Hilbert analytic envelope + normalized MAD threshold) |
| ~~τ₄~~ | **Deprecated**: post-drop recovery was proven a *skew-sensitive broken instrument* by synthetic calibration (§1.2). Retained only as an event impulse-response descriptor (`tau4_pulse_response`) and **excluded from every memory-timescale conclusion** |

**Convergence rule**: all three within ±30% of their median ⇒ individual damping established (`median_tau`, the primary caliber).
**Compatibility note**: the early four-test median survives as `median_tau_legacy` strictly for reproducing archived numbers.
**Shuffle-null control**: destroy temporal structure by within-block shuffling and re-measure; ring-down τ must collapse — if it does not, you are reading a mathematical necessity, not physics. Verdict: invalid.

### 1.2 Synthetic calibration (ground-truth gates, 2026-12-05/06)

All estimators are labelled against synthetic processes with known truth:

| Synthetic process (truth) | τ₁/τ₂/τ₃ | τ₄ (deprecated) |
|---|---|---|
| AR(1) τ = 4 | 3.65–4.12 ✅ | 13.0 ❌ |
| AR(1) τ = 10 | 9.16–10.76 ✅ | 14.0 ❌ |
| White noise (zero memory) | 0.64 ✅ | **16.0** ❌ |
| Impulse mix 7–13 | 4.7 (τ₃ tracks events) | 12.0 |

- **Three-method error < 15% against truth** (n = 4000, multi-seed) — this is the quantitative accuracy claim for this primitive.
- **The τ₄ death sentence**: even white noise reads 16; the estimator tracks neither truth nor events. It measures *post-event recovery*, not *memory*. The two measurands are now strictly separated. Publishing the execution is part of the discipline: **a broken instrument is publicly retired, not quietly moved**.

### 1.3 Sampling-inflation law and caliber audit (new in v3.0)

Coarse sampling systematically inflates readings. A 35-grid empirical calibration (Greenland daily truth vs resampled readings) yields:

```
inflation ≈ 1 + 0.41 · (dt/τ)^1.22
```

Monthly sampling (dt = 30.4 d) of a τ ≈ 4 d memory: the law predicts 5.9×, real data measured **5.7×** (law +4% high, recorded). The same series read monthly: 21.8–49.2 d vs daily truth 2.9–3.7 d (6/6 consistent across calibers) — an aliasing artifact, not physics.

v3.0 ships a **caliber audit** (`dampmeter.audit_caliber(dt, tau)`): every reading gets a risk grade — LOW (dt < τ/3, safe) / MEDIUM (inflated; correct and label) / HIGH (dt ≥ τ; not readable as memory) — embedded automatically into every τ output. Run it before quoting any τ.

### 1.4 Field benchmarks

**Domain 1: stratospheric polar vortex (u60 daily, 2,867 days)** — three-method convergence: τ₁ 11.28 / τ₂ 10.81 / τ₃ 13.32 d, all within median **12.3 ±30%** ⇒ γ ≈ 0.081/day; shuffle null collapses ring-down τ to 0.9 d ✅ (real physics).

**Domain 2: Greenland ice sheet (daily 2 m temperature, 1986–2025, 14,610 days)** — three products (ERA5 / PROMICE / CARRA) × five stations (DY2, NEM, KAN_L, SWC, CEN), same window, same caliber, cross-arbitrated:

- **Arbitrated memory τ: 2.9–4.7 d across all products** (ERA5 runs 1.1–1.3× longer — coarse-grid smoothing); a 35-grid τ field of 3.6–5.5 d, ice-sheet body 3.6–4.4 d — **~4 d is a structural constant**
- **Shuffle-null PASS in all three arms** (τ ≥ 3× null 0.63 d — the signal is real)
- **Registered identity gates G1/G2 judged FAIL — verdicts kept**: G1 (four-test convergence) *necessarily* fails by design — it conflates memory τ with event-recovery τ (τ₄ sits at 11–16 d against memory ~4 d); G2 (5.0-d floor) was designed on recovery times but applied to memory medians, so any "memory ≠ recovery" dataset triggers it *by construction* — **a gate-design flaw, not a data flaw**. Three lessons: derive floors from physics, pin the measurand in every gate, verify verbal numbers against raw JSON (the old "8.7/9.6 d passed the gate" was τ₄ averages 8.67/9.33 — a measurand-confusion case).
- Evidence grade: calibrated **within Greenland daily t2m only**; no cross-domain generalization without per-domain calibration.

### 1.5 Minimum data and compute (2,800-bootstrap characterization)

| Samples | ±30% hit rate | Verdict |
|---|---|---|
| 20 | 13% (τ underestimated ~2×) | ❌ hard floor |
| ~180 | 57% | ⚠️ coarse tier |
| **~610** | **81.5%** | ✅ reliable floor |
| ~1,220 | 97% | ✅ stable |

- The table is *single-caliber accuracy* (τ₁ vs the full-pool τ₁ reference); the full convergence protocol is stricter: accurate 82% but converged only ~33% at 610 points. Accuracy and convergence are different conditions — **you need both**.
- **The floor may be τ-relative (⚠️ open)**: synthetic bracketing shows dual-hit ≥ 0.8 needs **both** n/τ ≳ 130 **and** ≥ ~50 samples per τ; at τ = 12.3 even n/τ = 200 did not reach 0.8. For slow systems, re-derive the floor as n/τ — do not transplant 610.
- Compute: seconds on one core, KB-class RAM, milliseconds per test — 6–9 orders cheaper than reanalysis budgets; suited to paleoclimate proxies (ice cores / tree rings / speleothems) and edge devices.

### 1.6 Dual-axis damage hypothesis — readings are stable; interpretation must name the axis

"Damage → damping" has **no universal sign**; at least two axes run opposite (cross-domain measurements):

- **Defect-size axis** (controlled severity, CWRU): larger defect ⇒ slower ring-down ⇒ damping falls (τ↑), 11/11 cells ρ>0 (p≈0.001), monotone 1.1→1.5→2.1 ms
- **Wear / life axis** (run-to-failure, XJTU-SY): τ **shortens** with degradation (13/15 negative, p=0.0074) ⇒ damping rises; suspected cause is debris/lubricant breakdown adding damping; the artifact hypothesis was excluded by strict event isolation (p=0.0037)

**Usage**: trust the reading, but any "degradation ⇒ weaker damping" narrative must name its axis and calibrate direction on a ground-truth domain first.

### 1.7 Usage boundaries

- Output is an **effective γ** — "how much, how stable", never "which mechanism"
- Assumptions: stationary window + effective linear relaxation; short-lived systems (~10-day storms) cannot pass the data floor
- On narrowband (oscillatory) data, first-crossing e-folds track ~0.2× the carrier period, not the damping envelope — use the analytic-envelope estimator (`ringdown_envelope`); the software auto-detects and warns
- Implementation discipline: ring-down must use the **Hilbert analytic envelope + normalized MAD threshold** (`median|env−med|×1.4826`); `|band-passed|` as the envelope quantizes τ to the oscillation half-period (measured artifact: 0.078 ms)
- Recalibrate ground truth + shuffle null before any new domain; single-domain characterization is not universality

---

## 2. T: attractor-failure / state-detachment gatekeeper (backup operator)

### 2.1 Definition

T is a **meta-operator / gatekeeper**: it measures "directional-reading instability" and its output is intrinsically a negative alarm (red light). Never evaluate it by "did it produce a signal" — **the criterion is "does it hold the line when readings fail" (fail-loud)**. Design key: the state marker must live in a spatial-morphology quantity **orthogonal** to directional jumps (e.g. single-core vortex tearing into a double core), or the definition becomes circular.

### 2.2 Cross-domain evidence: red light = state detachment

| Domain | Event | Evidence |
|---|---|---|
| Typhoon 2D track | Recurvature/redirection | Blind 56.3°/38% vs stable 20.0°/89% sharp cliff; disaster cell 101.4° |
| ECG (MIT-BIH) | Ectopic beat | State detachment ρ=**+0.55** dominates (energy residual 0.17); normal-beat axis jump 1.41° vs ventricular 25.07° |
| Polar vortex | Wave-2 split | Split-state ρ=**+0.402**; energy term collapses to ρ=+0.020 after controlling energy |

Unified physical trigger: **detachment from the previously stable attractor state (State Detachment / topological rearrangement)**. The energy hypothesis is demoted; the noise hypothesis excluded. The measurement is universal, the trigger is domain-specific (typhoon = recurvature, ECG = ectopic beat).

### 2.3 Semantic and implementation boundaries (important)

- T semantics are **bound to the 2D trajectory domain**; 1D waveguide domains (MJO-like) are upstream background modulators (modulates genesis 2.5× — holds; cannot modulate recurvature — double null), not peer cross-domain objects — unequal dimension semantics is a category error
- **Implementation must be re-derived per domain**: geometric thresholds (45° etc.) transplanted across fields failed 4/4 in practice; each new domain needs re-derivation + sensitivity checks
- Status: **candidate** (semantics generalize across three domains; implementation not yet fixed). In 1D scalar domains "state detachment" must be re-derived — a forward-looking interface, not a ready plug

### 2.4 Phase-reset / excursion probe (ECG ground-truth validation, 2026-11-24)

The research line's IF-jump phase-reset statistic (**not yet in the software package**) was validated against **human-annotated PVC beats** (true resets: premature beat + compensatory pause) with a matched-null design (same record, ±10 min locality, 10 matched controls per event) plus a pseudo-event calibration arm; pre-registered, zero-tuning, fixed judging rule (one-sided Wilcoxon < 0.05, median effect > 0, pseudo-null calibrated):

| Sample | Records | Median effect (ΔJ) | Wilcoxon | Pseudo-null false-fire |
|---|---|---|---|---|
| MIT-BIH discovery | 24 (≥20 PVCs/record) | 0.047 | p = 0.028 | 0% |
| MIT-BIH held-out (unseen) | 13 | 0.654 | p = 0.0085 | 0% |
| **INCART cross-database** (257 Hz, lead II) | 52 (≥20 PVCs/record) | 0.108 | p = 0.0081 | 1.9% |

- **Effect size is PVC-burden dependent** (52 INCART records, Spearman ρ = −0.524, p = 0.0001): high-burden control pools are contaminated by compensatory-pause beats (the adjacency-excluded variant raises the effect consistently across all three samples). **Cross-study effect comparison must control burden caliber** or use the adjacency-excluded caliber — otherwise you compare pool constructions, not physics.
- Boundaries: band-pass upper edge must reach ≥2 Hz (0.5–1.5 Hz reversed the effect); on ECG, PVCs are the **validated target** — in anomaly-detection contexts where PVCs are benign this probe will fire on them; gate externally. Other phase-reset domains (grid steps, atmospheric events) are **unvalidated**.
- Evidence grade: ✅ pre-registered + held-out + cross-database **within ECG**; ❌ any other domain.

---

## 3. Hard mathematical and engineering boundaries (fail-loud guardrails)

1. **Data floor**: ~610 points (10 seasons) reliable; 180 coarse; 20-point windows are fatal. **The floor may be τ-relative** (n/τ ≳ 130 and ≥ 50 samples per τ) — re-derive for slow systems
2. **No threshold transplants** — granularity/thresholds must be re-derived per target domain and calibrated on a ground-truth domain first
3. **Only effective total damping** is measured; no mechanism decomposition
4. **Sign interpretation must name the axis** (dual-axis damage hypothesis)
5. **Pin the measurand**: memory τ ≠ event-recovery τ (the τ₄ lesson); floors, gates and acceptance numbers must state their measurand. The Greenland G2 mis-anchoring shows a **gate-design flaw makes good data fail by construction**
6. **Caliber discipline**: envelope = Hilbert analytic envelope, threshold = normalized MAD; run the caliber audit on low-rate sampling; code / docs / templates share one truth — the code
7. **Pre-registration discipline**: fix judging criteria before looking at data; Amendments may fix definition errors only, never thresholds; exploratory findings are not validation; verbal numbers must be verified against raw JSON

---

## 4. Engineering and CFD single-point probe interface table

**Wiring rule**: one stationary scalar series → IDV yields γ + robustness (convergence + null); if directional readings exist, add T for the red light. Evidence status marked per cell:

| Engineering / simulation domain | Single-channel input x(t) | IDV (recovery damping) | T (failure / detachment) | Evidence |
|---|---|---|---|---|
| Atmosphere / geophysics (field baseline) | zonal wind u60(t), surface-temperature anomaly | polar vortex τ≈12.3 d; Greenland τ≈2.9–4.7 d (structural-constant field) | vortex-split red light (wave-2 orthogonal morphology) | ✅ measured |
| Medical signal (field baseline) | single-lead ECG | — (damping fingerprint is domain-specific; ECG counter-evidence) | ectopic-beat red light ρ=0.55; phase-reset probe cross-validated | ✅ measured |
| Machinery / rotating machinery (field baseline) | bearing vibration impulse response | ring-down τ tracks damage evolution (direction axis-dependent: defect τ↑ / wear τ↓) | — | ✅ measured (CWRU / XJTU) |
| Unsteady CFD | wake / wall single-point p(t) or u(t) | aerodynamic damping τ (flutter / Hopf critical softening early warning) | transient-drift red light extinguishing = true convergence (limit cycle) | 🔭 forward-looking (not measured) |
| Edge sensors (MCU / vehicle) | single-axis a_z(t) or yaw rate | structural / damper damping evolution (calibrate axis first) | detachment early warning (bearing spalling, tire slip) | 🔭 forward-looking |
| Neural-network training | per-sample loss residual / logit drift scalar | representation-space residual capacity | catastrophic forgetting / representation collapse precursor | ❌ untested hypothesis (zero data) |

> Edge spec: KB RAM, milliseconds, pure numpy/scipy — open implementation on PyPI: **`pip install dampmeter`** (v3.0.0, with caliber audit and bootstrap CIs).

---

## 5. Open-use statement

This work is **open publication + technology diffusion**: methods, calibers and boundaries are all on the table. Anyone may use, repackage and deploy it (CC BY 4.0). The only request: **use the corrected calibers** (Hilbert analytic envelope + normalized MAD estimator, three-method primary caliber) and calibrate on a ground-truth domain before landing in a new one — not for us, for your own readings.

---

## Evidence-grade checklist

| Conclusion | Grade | Basis |
|------|---------|------|
| IDV three-method convergence yields intrinsic τ (vortex 12.3 d) | ✅ cross-validated | three-estimator convergence + shuffle null 0.9 d |
| Three-method τ error < 15% vs truth | ✅ cross-validated | AR(1) τ=4/10 multi-seed synthetic calibration |
| Greenland memory τ ≈ 2.9–4.7 d structural-constant field | ✅ cross-validated | 3-product 5-station arbitration + 35-grid field + null PASS (this domain/caliber only) |
| τ₄ post-drop recovery is not a memory timescale | ✅ cross-validated | synthetic: white noise 16, AR1-4 reads 13 — tracks no truth |
| Sampling-inflation power law (monthly ~5.9×) | ✅ cross-validated | 35-grid calibration + 5.7× measured |
| T red light = state detachment (not energy/noise) | ✅ cross-validated | ECG 0.55 + vortex 0.402, energy term → 0.020 |
| Phase-reset probe (ECG PVC) | ✅ cross-validated | pre-registered + held-out p=0.0085 + cross-db p=0.0081 (ECG only) |
| Dual-axis damage (defect τ↑ / wear τ↓) | ✅ cross-validated | CWRU 11/11 + XJTU 13/15 + artifact exclusion |
| 610-point floor, KB-RAM / ms class | ✅ cross-validated | 2,800-bootstrap characterization |
| Floor is τ-relative (n/τ criterion) | ⚠️ single source | synthetic bracket hint, undecided |
| T 1D scalar interface | 🔭 forward-looking | semantics not derived |
| CFD / MCU engineering applications | 🔭 forward-looking | physically plausible, unmeasured |
| NN-training probe | ❌ unsupported | zero-data hypothesis |

---

## Open Questions

1. ~~Cross-domain replication~~ → **partially resolved**: second domain (Greenland daily t2m) calibrated and booked (§1.4); next candidates = ice-stream velocity (confirmatory) and proxy domains — each needs ground-truth calibration + null
2. The τ-relativity of the floor (n/τ criterion) awaits systematic re-derivation — slow-system users should bracket first
3. "State detachment" for T in 1D scalar domains is not yet derived (forward-looking interface)
4. Validity of the phase-reset probe outside ECG (grid, atmosphere) — untested
5. A possible third axis of the dual-axis damage hypothesis (mixed degradation modes between the two axes)

---

**tygtDc, Deep Research · Ma Ka Po**
Correspondence: drtygtdc@gmail.com
License: CC BY 4.0 ｜ v3.0 (2026-12-06) ｜ Software: https://pypi.org/project/dampmeter/ ｜ Source: https://github.com/MMDR10/dampmeter
