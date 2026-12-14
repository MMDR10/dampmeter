# dampmeter — IDV individual damping caliper

[![PyPI](https://img.shields.io/pypi/v/dampmeter.svg)](https://pypi.org/project/dampmeter/)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24338596.svg)](https://doi.org/10.5281/zenodo.24338596)
[![License: CC BY 4.0](https://img.shields.io/badge/License-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

📄 Formal manuscript: **[manuscript.pdf](manuscript.pdf)** (LaTeX source included)
📄 Research note: **[English](NOTE_EN.md)** · **[中文](NOTE_ZH.md)**

---

## 🗣️ 人話區 — 係乜、有乜用（30 秒版）

**一句話：** dampmeter 係一個專為時間序列（心電圖、電網頻率、感測器數據）而設嘅「**前置健康體檢儀＋突發脈衝雷達**」——喺你用任何演算法捉異常之前，先用毫秒級時間話你知：「呢批數據有冇古怪、把尺量唔量得準」，防止演算法喺雜訊入面發神經亂報假警報。

> In one line: a **pre-analysis health check + pulse radar** for time series — before any anomaly algorithm runs, it tells you in milliseconds whether the data is sane and the measuring stick is trustworthy.

**佢做兩件具體事：**

1. **🟥 數據體檢紅綠燈** — 數據太短、雜訊太歪、窄帶載波劫持、採樣口徑唔夠？即刻亮紅燈「環境太雜，量唔準（拒測）」。傳統工具無論數據幾爛都硬吐結果，「正常波動」誤判「嚴重故障」就係咁嚟。
2. **📡 突發脈衝雷達** — 體檢綠燈後，量度系統被「打一槌」之後幾耐先回氣（脈衝 ring-down ＋跌後復原）。呢個「回氣時間 τ」就係系統嘅體能指標：心電圖、電網跌頻、系統震盪、氣候記憶，全部通用。配套研究線嘅 Excursion-Event 引擎實測誤觸率 1.7% 級（v1.5 實測 1.74%；引擎喺主框架，未入此包）。

**乜人用得著：** 邊緣裝置／低配環境（KB 級 RAM、毫秒級、純 numpy+scipy）；做異常偵測前嘅前置把關；想知道「呢個系統幾耐回氣」嘅任何人。

```bash
pip install dampmeter
```

```python
import dampmeter as dm
est = dm.measure(x, dt=1.0)   # 一條標量序列入，一個阻尼時間 τ 出
print(est.tau, est.converged, est.warnings)   # 亮紅燈？睇 warnings
```

---

## 🔬 技術區 — 點計、口徑、邊界

**Measure a system's intrinsic relaxation time τ (γ = 1/τ) from a single scalar time series.**
Three calibrated memory-τ estimators with convergence-as-identity-check, shuffle-null
control, sampling-caliber audit and bootstrap CIs. KB-RAM / millisecond class.

```python
import dampmeter as dm

est = dm.measure(x, dt=1.0)      # x = one scalar series, stationary window
est.tau        # damping time constant, in units of dt
est.gamma      # 1/tau
est.converged  # True when all three primary estimators agree within ±30%
est.warnings   # fail-loud boundary notes — read them
```

## What it measures (and what it does not)

| | |
|---|---|
| ✅ **Effective damping time τ** | how fast perturbations decay inside a stable regime (effective linear relaxation) |
| ✅ **Stability of τ** | convergence across independent estimators + a shuffle null — "this constant is really there", not "the fit looks good" |
| ❌ **Mechanism** | γ is *effective* only; decomposing it (radiative vs wave drag vs friction…) needs budget methods |
| ❌ **Potential-well stiffness** | stiffness is curvature (ω₀²), a different physical quantity — this package measures dissipation, not stiffness |
| ❌ **Sign of degradation** | "damage → damping" has no universal sign: defect-size axis (τ↑) and wear/life axis (τ↓) can go opposite ways — always specify the axis before interpreting trends |

## Estimators

| Method | What it does |
|---|---|
| `tau1_acf` | autocorrelation e-fold decay |
| `tau2_dcor` | distance-correlation e-fold (nonlinear, shift-invariant) |
| `tau3_ringdown` | impulse-conditioned ring-down decay R(k) |
| `tau4_pulse_response` | **event impulse-response descriptor**: median time to regain the pre-drop level after large drops. NOT a memory timescale — synthetic calibration (2026-12-05) passed the death sentence on that reading: white noise (zero memory) reads ~16 samples, AR1 truth-4 reads ~13. Right-censoring prone. Never report it as, or average it into, a memory τ. |

Convergence rule: the three primary estimators (tau1/2/3) within ±30% of their median ⇒ individual damping established. Two ring-down calibers are provided and deliberately kept separate:

- `ringdown_conditional` — impulse-conditioned decay (the validated IDV estimator);
- `ringdown_envelope` — analytic-envelope decay for band-passed oscillatory signals, using the **Hilbert analytic envelope** with the normalized MAD event threshold `median|env − median(env)| × 1.4826`.
  Known traps these are built against: `|band-passed|` as the "envelope" quantizes τ to the oscillation half-period; `median(env) × 1.4826` is the wrong MAD (threshold lands near ~5σ, almost nothing crosses it).

## v3.0 caliber honesty (the reason for the major version)

**一詞一義 — one word, one meaning.** The word "median_tau" used to hide two calibers. From 3.0.0 both are explicit keys:

| Key | Caliber | Use |
|---|---|---|
| `median_tau` | **PRIMARY**: median of tau1/2/3 (memory-τ estimators, synthetic-calibrated to <15% error on AR1 truth τ = 4/10) | default — report this |
| `median_tau_legacy` | pre-3.0 four-test caliber (median incl. tau4) | reproducing archived JSONs / old numbers only |

**Sampling-caliber audit** (`dm.audit_caliber(dt, tau)`, `dm.inflation_factor`): low-frequency sampling inflates readings — `inflation ≈ 1 + 0.41·(dt/τ)^1.22` (35-grid GLD calibration; monthly sampling of a 4-day memory reads ~5.9× by the law vs **5.7× measured**, +4% high, recorded). Every τ reading from `measure()` carries a risk grade in `taus_caliber` (LOW: dt<τ/3 · MEDIUM: ≤3× inflated · HIGH: dt≥τ — cannot be read as memory), and `audit_caliber` gives the same grade for any number you already have:

```python
dm.audit_caliber(30.4, 4.0)   # → risk: HIGH, inflation ~5.9x, advice
```

**Bootstrap CIs** (`measure(x, ci=True)`): moving-block bootstrap 95% CIs per τ (`taus_ci`) and for the primary median (`tau_ci`). Cost ≈ n_boot × 3 estimators — opt in.

**Units:** `tau`, `median_tau`, `median_tau_legacy`, `taus`, `tau_ci`, `taus_ci` are all in **time units (samples × dt)**. (1.0.0 returned `median_tau` in samples — fixed in 3.0.0; `tau` was always time units.)

## Minimum data (2,800-bootstrap characterization, ±30% hit rate)

| Samples | Hit rate | Verdict |
|---|---|---|
| 20 | 13% (τ underestimated ~2×) | ❌ hard floor — do not use |
| ~180 | 57% | ⚠️ coarse tier |
| **~610** | **81.5%** | ✅ reliable tier |
| ~1,220 | 97% | ✅ stable |

The impulse ring-down method needs more: ≥40 pulses ≈ 1,500 samples for 65%.
Compute: single core seconds (2,800 bootstraps), RAM KB-class, per-test milliseconds — 6–9 orders of magnitude cheaper than reanalysis-budget approaches.

> **Caliber note (2026-11-23 reconciliation):** the hit rates above are *single-caliber accuracy* — `tau1` (ACF e-fold) within ±30% of the full-pool `tau1` reference, on pooled real-data seasons. The full convergence protocol is much stricter: at 610 points the estimate is *accurate* 82% of the time but *converged* only ~33% of the time (dual-hit ≈ 27–33%), so "reliable tier" here does **not** mean the protocol passes. Convergence alone is not correctness either — on pure noise all estimators converge on the same e-fold artifact. Both conditions are needed. The dual-hit floor was bracketed on OU synthetic data (2026-11-23): ≥0.8 dual-hit needs **both** n/τ ≳ 130 **and** ≥ ~50 samples per τ — and at τ = 12.3 the dual-hit did not reach 0.8 even at n/τ = 200, so the floor may be τ-relative. Single-domain characterization; re-derive for your regime before relying on it.

## Null control (do not skip)

```python
tau_null = dm.shuffle_null_ringdown(x, blocks=years)   # shuffle within blocks
```

If the ring-down τ does **not** collapse after temporal structure is destroyed, you are reading a mathematical necessity (trend / mean offset), not physics — invalidate the estimate.

## Pitfalls

- **Detrend first** (fit the trend on the anomaly, not the raw series). A mean offset lifts the ACF plateau so the curve never reaches 1/e (NaN) — the dCor estimate stays shift-invariant and can help locate the problem.
- **Stationary window + effective linear relaxation** are the working assumptions.
- **Short-lived systems** (e.g. ~10-day storms) cannot pass the 610-sample floor.
- **Do not transplant thresholds across domains** (geometric cutoffs, event quantiles): re-derive per domain with sensitivity checks, and calibrate on a ground-truth domain first.
- **Floor and gate design must pin the measurand** (GLD lesson, 2026-12-05): a 5.0-d floor designed for recovery times, applied to memory medians, makes every "memory ≠ recovery" dataset fail *by construction* — that was a gate design flaw, not a data flaw. Write down which quantity a gate is for.

## Narrowband carriers — caliber boundary (added 2026-11-23)

On oscillatory (narrowband) data the first-crossing e-folds behind `tau1/tau2/tau3` track **~0.2× the carrier period**, not the damping envelope. Measured conflation on synthetic ring-downs: a true **2× decay change moved `measure()`'s τ by only −11%**, while a **frequency change with no decay change moved it −22%** — the two axes are inverted in sensitivity. `measure()` now detects the case (normalized-ACF negative lobe < −0.25 within lags ≤ n/6) and warns; for the decay constant on oscillatory data use `ringdown_envelope()` (analytic-envelope e-fold), which tracked the 2× decay change correctly (ratio 2.10, noise 1%).

Open question (⚠️ unverified): the minimum-data floor may be **τ-relative, not absolute** — 610 points ≈ 50τ in the validated domain, but at ~6τ per window the half-window ratio scatter exploded (0.28–2.45). Re-derive the floor as n/τ before relying on it for slow systems.

## Validation status (honest)

- τ convergence (3 methods: 11.28 / 10.81 / 13.32 → τ ≈ 12.3 days) and shuffle-null collapse (τ → 0.9) have been demonstrated on **one physical system** (stratospheric polar vortex, 2,867 daily samples). Ring-down caliber applications exist on two more domains (bearing vibration, ECG), single-caliber only.
- **Greenland (GLD) cross-product validation (2026-12-05)** — verdicts below, including FAILs. Fail-loud boundaries are a feature, not a scandal.

### Phase-reset / excursion probe — ground-truth validated on ECG (2026-11-24)

The research line's IF-jump statistic (phase-slip probe; **not yet in this package**) was validated against **human-annotated PVC beats** — true phase resets (premature beat + compensatory pause) — with a **matched-null design** (same record, ±10 min locality, 10 matched controls per event) plus a pseudo-event calibration arm. Every sample was pre-registered, zero-tuning, judged on a fixed rule (one-sided Wilcoxon < 0.05, median effect > 0, pseudo-null calibrated):

| Sample | Records | Median effect (ΔJ) | Wilcoxon (1-sided) | Pseudo-null false-fire |
|---|---|---|---|---|
| MIT-BIH discovery | 24 (≥20 PVCs/record) | 0.047 | p = 0.028 | 0% |
| MIT-BIH held-out (fresh, unseen) | 13 | 0.654 | p = 0.0085 | 0% |
| **INCART cross-database** (257 Hz, lead II) | 52 (≥20 PVCs/record) | 0.108 | p = 0.0081 | 1.9% |

Boundaries — read before use:

- **Effect size is PVC-burden dependent** (Spearman ρ = −0.524, p = 0.0001 across 52 INCART records): high-burden records show smaller matched effects, because compensatory-pause beats contaminate the control pool (an adjacency-excluded control variant raises the effect consistently across all three samples). Compare effect sizes across studies only with burden matched, or with the adjacency-excluded caliber.
- **Band-pass upper edge must reach ≥2 Hz** for the heart-rhythm carrier (0.5–1.5 Hz reversed the effect).
- **On ECG, PVCs are the validated *target*.** In anomaly-detection contexts where PVCs are benign, this statistic will fire on them — treat PVC as a known trigger and gate externally.
- Only this ground-truth event type is validated. Other phase-reset domains (power-grid steps, atmospheric events) remain **unvalidated**.
- Evidence grade: ✅ pre-registered + held-out + cross-database **within ECG**; ❌ for any other domain.

### Greenland GLD line — three products × five stations, gates kept honest (2026-12-05)

Same window, same caliber (daily anomaly, e-fold), three products (ERA5 / PROMICE / CARRA) × five stations (DY2, NEM, KAN_L, SWC, CEN), 1986–2025:

- **Arbitrated memory τ: 2.9–4.7 d across all products** — the apparent "product disagreement" (ERA5 ~4 d vs "P/C 8.7/9.6 d") dissolved into a measurement-object confusion: 8.7/9.6 d were `tau4_recovery` **averages** (event recovery, ~6.5–14 d), not memory τ. ERA5 runs 1.1–1.3× longer than station products (coarse-grid smoothing).
- **τ field**: 35 grid points over the ice sheet (14,610 d each): 3.6–5.5 d, ice-sheet body 3.6–4.4 d — memory timescale ~4 d is a structural constant here.
- **Registered identity gates: G1 FAIL** (four-test convergence designed around a conflated measurand fails fast-memory data *by construction*), **G2 FAIL** (5.0-d floor anchored to recovery times, applied to memory medians), **G3 shuffle-null PASS** (τ ≥ 3× null 0.63 d — the signal is real). Verdicts kept verbatim: gate-design lessons (pin the measurand, derive the floor physically, verify verbal numbers against JSON) fed directly into this v3 caliber split.
- **Monthly aliasing documented**: monthly-sampled readings 21.8–49.2 d vs daily truth 2.9–3.7 d (6/6 double-caliber consistent) — the empirical basis of `audit_caliber`'s inflation law.
- Evidence grade: ✅ cross-product arbitration + prereg gates **within Greenland daily t2m**; the fail-loud verdicts are part of the capability map, not an embarrassment.

## Install

```bash
pip install dampmeter
```

Pure numpy + scipy. Python ≥ 3.9.

## The math (short version)

Every estimator is a direct formula implementation — no black boxes:

| Quantity | Formula | Implemented in |
|---|---|---|
| damping rate | γ = 1/τ | `_core.measure` |
| τ₁ ACF e-fold | R(k) = Σ xₜxₜ₊ₖ / Σ xₜ², solve R(τ) = 1/e (linear interpolation) | `_core.acf_curve`, `efold_from_curve` |
| τ₂ dCor e-fold | distance correlation decay dCor(xₜ, xₜ₊ₖ), solve = 1/e (Székely et al. 2007, double-centered distance matrices) | `_core.dcor`, `dcor_efold` |
| τ₃ impulse ring-down | R(k) = E[xₜ·xₜ₊ₖ \| pulse] / E[xₜ² \| pulse] | `_ringdown.ringdown_conditional` |
| τ₃ envelope variant | envelope = \|Hilbert(x)\|; event threshold = median\|env − med(env)\|·1.4826 (normalized MAD); log-linear fit of decay tail, τ = −1/slope | `_ringdown.ringdown_envelope` |
| τ₄ pulse response | median time to regain pre-drop level — **event recovery descriptor, not memory τ** (right-censoring prone) | `_core.recovery_tau` |
| convergence rule | primary estimators (τ₁/τ₂/τ₃) within ±30% of their median ⇒ τ established (identity check, not fit quality) | `_core.measure` |
| primary median | `median_tau` = median(τ₁, τ₂, τ₃); `median_tau_legacy` = median(τ₁..τ₄) — labeled calibers, never mixed | `_core.measure` |
| sampling inflation | inflation(dt) ≈ 1 + 0.41·(dt/τ)^1.22 (GLD 35-grid calibration, 4-point error <2%) | `_caliber.inflation_factor` |
| caliber audit | dt/τ ratio → LOW / MEDIUM / HIGH risk + advice | `_caliber.audit_caliber` |
| bootstrap CI | moving-block bootstrap, block ≈ 2τ̂, percentile 95% CI | `_core._bootstrap_taus` |
| shuffle null | within-block permutation must collapse ring-down τ, else the reading is a mathematical artifact | `_null.shuffle_null_ringdown` |
| phase surrogate | spectrum-preserving phase randomization, estimator stability control | `_null.phase_surrogate_taus` |

Full definitions and derivations: see [`manuscript.pdf`](manuscript.pdf) (§2–3) and the LaTeX source [`manuscript.tex`](manuscript.tex).

## What's new in 3.0.0 (2026-12-06)

- **`median_tau` redefined** = median(tau1/2/3), the synthetic-calibrated memory caliber (AR1 truth τ = 4/10, error <15% at n = 4000). `median_tau_legacy` keeps the pre-3.0 four-test caliber for archived numbers. Same word, two calibers → both keys explicit.
- **tau4 → `tau4_pulse_response`**: synthetic calibration passed the death sentence on its memory reading (white noise ~16 samples, AR1 truth-4 ~13 — it does not track truth). Now documented strictly as an event impulse-response descriptor.
- **Units fix**: `median_tau` now in time units (samples × dt); 1.0.0 returned samples (identical for dt = 1).
- **New `_caliber` module**: `audit_caliber(dt, tau)`, `inflation_factor(dt, tau)` — sampling-inflation power law + LOW/MEDIUM/HIGH risk grading, embedded per reading in `measure()` output (`taus_caliber`, `caliber_risk`).
- **`measure(x, ci=True)`**: moving-block bootstrap 95% CIs (`tau_ci`, `taus_ci`).
- **Regression gates locked in tests**: AR1 <15% truth gate, tau4 death-sentence gate, monthly-inflation anchor (law 5.9× vs measured 5.7×).

## What's new in 3.1.1

- **Mixed-error max-form (T1e, preregistered on held-out seeds 30-59)**: combined L+G errors are **sub-additive** — `rel_err(alpha, g) ≤ max(L-bound, G-bound)` (H1 worst violation +2.4pp against a 5pp budget). The 3.1.0 additive form remains the conservative side; `robustness_budget()` now returns the tighter max-form when both error classes are present.
- **G-class error-magnitude table** `G_RELERR_TABLE` (trend rel_err by g, conservative max across T1c/T1e): 0.214 / 0.243 / 0.681 at g = 0.5 / 1 / 2. The bias band rule is unchanged (non-monotone, sign flip).
- **"L-dominance" rejected** (H2 FAIL, worst +38.7pp): noise suppresses the trend blow-up only at high amplitude (α=0.5, g=2: bias +7% vs +53% for g alone); at low amplitude the trend survives (α=0.1, g=2: +50%). Never assume L-dominance.

## What's new in 3.1.0

- **New `_robustness` module** — error-class robustness contracts (preregistered synthetic calibration, 2026-12-13):
  - `robustness_budget(alpha, g, n, quant_levels)`: L-class budget `rel_err ≤ 0.16 + 0.32·alpha` (N ≥ 1220, daily, AR(1)-like). Below 1220 samples the contract **refuses to extrapolate** (at 610 the ruler reads −18.7%: the documented 81.5% floor regime).
  - G-class (trend) is **not scalar-budgetable**: non-monotone with a sign flip, damage grows with N (g=2: +18% → +68%) — always report the |bias| band, never a one-directional rule.
  - Quantization < 16 levels → low-precision flag (8-level floor ~30%).
  - `multiplicity_ceiling(m)`: 95% inflation ceiling for max-of-m looks (m=256 → z ≤ 3.55). Do NOT use for data-dependent normalization × recursive max — those need sequential (CUSUM/ARL) budgets.
- **Regression tests freeze every contract number** — a test failure means the *caliber* changed (re-register before touching numbers), not that the code broke.

## References

Part of the Ô-HAT dual-operator measurement primitive (IDV caliper + T blind-state gatekeeper).

- Research note (ZH + EN) + code archive: https://doi.org/10.5281/zenodo.24335208
- PyPI package: https://pypi.org/project/dampmeter/

## Authors

tygtDc, Deep Research (correspondence: drtygtdc@gmail.com) · Ma Ka Po

## License

CC BY 4.0 — free to use, adapt and commercialize with attribution.
