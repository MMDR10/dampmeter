"""Core estimators: ACF e-fold, distance-correlation e-fold, recovery,
convergence check, and the top-level ``measure`` entry point.

v3.0 caliber changes (一詞一義底線):

* ``median_tau`` — the PRIMARY caliber: median of the three memory-tau
  estimators tau1/tau2/tau3 (synthetic-calibrated to <15% error on AR1
  ground truth tau = 4 / 10).
* ``median_tau_legacy`` — the pre-3.0 four-test caliber (median over
  tau1..tau4 incl. the pulse-response diagnostic), kept so archived
  JSONs and old callers can reproduce their numbers. Same word, two
  calibers -> both keys are explicit; never mix them.
* tau4 is redefined as ``tau4_pulse_response``: an EVENT IMPULSE-RESPONSE
  descriptor (post-drop recovery time), NOT a memory timescale. Synthetic
  calibration (2026-12-05) passed the death sentence on the old reading:
  white noise (zero memory) reads ~16 samples, AR1 truth 4 reads ~13 —
  it does not track ground truth and must never be averaged into a
  memory-tau caliber.
* every tau reading carries a sampling-caliber risk grade
  (LOW/MEDIUM/HIGH, inflation power law 1 + 0.41*(dt/tau)^1.22), and
  ``measure(..., ci=True)`` adds moving-block bootstrap 95% CIs.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from ._caliber import audit_caliber
from ._ringdown import ringdown_conditional

#: 1/e crossing point for e-fold decay curves.
EFOLD = float(1.0 / np.e)

# Minimum-data reliability tiers (2,800-bootstrap characterization,
# ±30% hit rate): 20 pts -> 13% (tau underestimated ~2x, hard floor),
# ~180 pts -> 57% (coarse tier), ~610 pts -> 81.5% (reliable tier).
HARD_FLOOR_POINTS = 20
COARSE_MIN_POINTS = 180
RECOMMENDED_MIN_POINTS = 610
# narrowband-carrier warning threshold: normalized-ACF negative-lobe depth
# below which the first-crossing e-fold is considered carrier-hijacked.
# Calibrated 2026-11-23: damped-cosine/AR2 lobe <= -0.7, OU lobe > -0.05,
# white noise |lobe| < ~4/sqrt(n); -0.25 is the conservative midpoint.
NARROWBAND_ACF_LOBE = -0.25


def check_data_length(n: int) -> str:
    """Return the reliability tier for a series of ``n`` samples.

    ``"insufficient"`` (<20: do not use), ``"coarse"`` (20..179),
    ``"reliable"`` (>=610), ``"marginal"`` (180..609).
    """
    if n < HARD_FLOOR_POINTS:
        return "insufficient"
    if n < COARSE_MIN_POINTS:
        return "coarse"
    if n < RECOMMENDED_MIN_POINTS:
        return "marginal"
    return "reliable"


def dcor(x: Sequence[float], y: Sequence[float]) -> float:
    """Distance correlation between two 1-D samples (biased estimator,
    O(n^2) memory — subsample upstream for long series)."""
    x = np.asarray(x, float)[:, None]
    y = np.asarray(y, float)[:, None]
    a = np.abs(x - x.T)
    b = np.abs(y - y.T)
    A = a - a.mean(0)[None, :] - a.mean(1)[:, None] + a.mean()
    B = b - b.mean(0)[None, :] - b.mean(1)[:, None] + b.mean()
    dcov2 = (A * B).mean()
    dvx = (A * A).mean()
    dvy = (B * B).mean()
    if dvx <= 0 or dvy <= 0:
        return 0.0
    return float(np.sqrt(max(dcov2, 0.0) / np.sqrt(dvx * dvy)))


def efold_from_curve(curve: Sequence[float]) -> float:
    """Lag (float) where a normalized decay curve first crosses 1/e.

    ``curve[0]`` must be 1.0; NaN entries are tolerated. Linear
    interpolation between bracketing points. Returns NaN when the curve
    never reaches 1/e (e.g. a plateau lifted by a mean offset — check
    your detrending).
    """
    for k in range(1, len(curve)):
        c1 = curve[k]
        if np.isnan(c1):
            continue
        if c1 < EFOLD:
            c0 = curve[k - 1]
            if np.isnan(c0):
                return float(k)
            if c0 == c1:
                return float(k)
            f = (c0 - EFOLD) / (c0 - c1)
            return float(k - 1 + f)
    return float("nan")


def acf_curve(x: Sequence[float], max_lag: int) -> List[float]:
    """Normalized autocorrelation curve, lags 0..max_lag (curve[0] = 1)."""
    x = np.asarray(x, float)
    x = x - x.mean()
    var = float(np.dot(x, x))
    if var <= 0:
        return [1.0] + [float("nan")] * max_lag
    curve = [1.0]
    for k in range(1, max_lag + 1):
        if k >= len(x):
            curve.append(float("nan"))
            continue
        curve.append(float(np.dot(x[:-k], x[k:]) / var))
    return curve


def acf_efold(x: Sequence[float], max_lag: Optional[int] = None) -> float:
    """tau1: ACF e-fold decay time (in samples)."""
    n = len(x)
    max_lag = max_lag or max(10, min(n // 3, 200))
    return efold_from_curve(acf_curve(x, max_lag))


def dcor_efold(
    x: Sequence[float],
    max_lag: Optional[int] = None,
    subsample: int = 1200,
    seed: int = 0,
) -> float:
    """tau2: distance-correlation e-fold decay time (in samples).

    Nonlinear counterpart of the ACF; shift-invariant, useful for
    cross-checking. Pair indices are subsampled beyond ``subsample``
    to keep the O(n^2) kernel tractable.
    """
    x = np.asarray(x, float)
    n = len(x)
    max_lag = max_lag or max(10, min(n // 3, 200))
    rng = np.random.default_rng(seed)
    curve = [1.0]
    for k in range(1, max_lag + 1):
        idx = np.arange(0, n - k)
        if len(idx) < 30:
            curve.append(float("nan"))
            continue
        if len(idx) > subsample:
            idx = rng.choice(idx, subsample, replace=False)
        curve.append(dcor(x[idx], x[idx + k]))
    return efold_from_curve(curve)


def recovery_tau(
    x: Sequence[float],
    drop_mask: Optional[Sequence[bool]] = None,
    threshold: float = 2.0,
    cap: Optional[int] = None,
) -> float:
    """tau4 / ``tau4_pulse_response``: median time-to-recover after large
    drops — an EVENT IMPULSE-RESPONSE descriptor, NOT a memory timescale.

    v3.0 redefinition (2026-12-05 synthetic calibration): this estimator
    does not track ground-truth memory — white noise (zero memory) reads
    ~16 samples and AR1 truth-4 reads ~13. It answers "how long until the
    series climbs back over the pre-drop level after an event", which is
    a legitimate event-recovery quantity, but it must never be reported
    as, or averaged into, a memory tau.

    Right-censoring warning: when the window ends before recovery, the
    capped value is *censoring*, not an estimate.
    """
    x = np.asarray(x, float)
    if drop_mask is None:
        dx = np.diff(x, prepend=x[0])
        sig = float(np.std(dx[1:])) if len(x) > 2 else 0.0
        drop_mask = dx < -threshold * sig
        drop_mask[0] = False
    drop_mask = np.asarray(drop_mask, bool)
    cap = cap or max(10, len(x) // 20)
    recs = []
    for t in np.where(drop_mask)[0]:
        if t < 1 or t + cap >= len(x):
            continue
        lvl = x[t - 1]
        r = cap
        for k in range(1, cap + 1):
            if x[t + k] >= lvl:
                r = k
                break
        recs.append(r)
    return float(np.median(recs)) if recs else float("nan")


@dataclass
class DampingEstimate:
    """Result of :func:`measure`.

    ``tau`` is the converged estimate in *time units* (samples x dt);
    ``gamma = 1/tau``. ``converged`` is True when at least
    ``min_converging`` estimators fall within ±30% of the median —
    convergence is an identity check ("this constant is really there"),
    not a goodness-of-fit score.

    Caliber fields (v3.0):

    * ``median_tau`` — PRIMARY caliber: median of tau1/tau2/tau3
      (memory-tau estimators only).
    * ``median_tau_legacy`` — pre-3.0 four-test caliber (median incl.
      tau4). Kept for archived JSONs / old callers. Same word, two
      calibers: always say which one you used.
    * ``taus_caliber`` — per-reading sampling-caliber risk grade
      (LOW/MEDIUM/HIGH) from the inflation power law.
    * ``caliber_risk`` — risk grade of the primary median reading.
    * ``tau_ci`` / ``taus_ci`` — moving-block bootstrap 95% CIs
      (present only when ``ci=True``), same time units as ``tau``.

    ``taus['tau4_pulse_response']`` is an event impulse-response
    descriptor (post-drop recovery), NOT a memory timescale — see
    :func:`recovery_tau`.
    """

    tau: float
    gamma: float
    median_tau: float
    taus: Dict[str, float]
    converged: bool
    within_30pct: int
    n_methods: int
    n_samples: int
    data_tier: str
    dt: float
    warnings: List[str] = field(default_factory=list)
    median_tau_legacy: float = float("nan")
    taus_caliber: Dict[str, str] = field(default_factory=dict)
    caliber_risk: str = "UNKNOWN"
    tau_ci: Optional[Tuple[float, float]] = None
    taus_ci: Dict[str, Tuple[float, float]] = field(default_factory=dict)

    def as_dict(self) -> Dict[str, object]:
        return {
            "tau": self.tau,
            "gamma": self.gamma,
            "median_tau": self.median_tau,
            "median_tau_legacy": self.median_tau_legacy,
            "taus": self.taus,
            "converged": self.converged,
            "within_30pct": f"{self.within_30pct}/{self.n_methods}",
            "n_samples": self.n_samples,
            "data_tier": self.data_tier,
            "dt": self.dt,
            "taus_caliber": self.taus_caliber,
            "caliber_risk": self.caliber_risk,
            "tau_ci": self.tau_ci,
            "taus_ci": self.taus_ci,
            "warnings": self.warnings,
        }


def _bootstrap_taus(
    x: np.ndarray,
    max_lag: Optional[int],
    pulse_threshold: float,
    dcor_subsample: int,
    seed: int,
    include_recovery: bool,
    n_boot: int,
    ci_block: Optional[int],
    med_samples: float,
) -> Tuple[Dict[str, Tuple[float, float]], Tuple[float, float]]:
    """Moving-block bootstrap 95% CIs (in samples) for each tau and the
    primary median. Block length defaults to ~2x the point-estimate
    median (dependence-aware); dCor kernel is subsampled to <=400 pairs
    per lag inside the loop to keep the cost tractable (caliber note:
    bootstrap tau2 is therefore slightly noisier than the point value).
    """
    n = len(x)
    if ci_block is not None and ci_block > 0:
        L = int(ci_block)
    elif np.isfinite(med_samples) and med_samples > 0:
        L = int(max(10, min(n // 5, round(2 * med_samples))))
    else:
        L = max(10, min(n // 5, 20))
    rng = np.random.default_rng(seed + 991)
    n_starts = math.ceil(n / L)
    keys = ["tau1_acf", "tau2_dcor", "tau3_ringdown"]
    if include_recovery:
        keys.append("tau4_pulse_response")
    boot: Dict[str, List[float]] = {k: [] for k in keys}
    meds: List[float] = []
    for _ in range(n_boot):
        starts = rng.integers(0, n, size=n_starts)
        idx = np.concatenate([np.arange(s, s + L) for s in starts]) % n
        xb = x[idx]
        b1 = efold_from_curve(acf_curve(xb, max_lag or max(10, min(n // 3, 200))))
        b2 = dcor_efold(
            xb, max_lag=max_lag,
            subsample=min(400, dcor_subsample), seed=seed,
        )
        dx = np.diff(xb, prepend=xb[0])
        sig = float(np.std(dx[1:])) if n > 2 else 0.0
        pulse = np.abs(dx) > pulse_threshold * sig
        pulse[0] = False
        b3 = ringdown_conditional(xb, pulse_mask=pulse, max_lag=max_lag)
        vals = {"tau1_acf": b1, "tau2_dcor": b2, "tau3_ringdown": b3}
        if include_recovery:
            vals["tau4_pulse_response"] = recovery_tau(
                xb, drop_mask=dx < -pulse_threshold * sig
            )
        for k, v in vals.items():
            if not np.isnan(v):
                boot[k].append(v)
        prim = [v for k, v in vals.items() if k != "tau4_pulse_response" and not np.isnan(v)]
        if prim:
            meds.append(float(np.median(prim)))
    taus_ci = {
        k: (float(np.percentile(vs, 2.5)), float(np.percentile(vs, 97.5)))
        for k, vs in boot.items() if len(vs) >= 2
    }
    tau_ci = (
        (float(np.percentile(meds, 2.5)), float(np.percentile(meds, 97.5)))
        if len(meds) >= 2 else (float("nan"), float("nan"))
    )
    return taus_ci, tau_ci


def measure(
    x: Sequence[float],
    dt: float = 1.0,
    max_lag: Optional[int] = None,
    pulse_threshold: float = 2.0,
    min_converging: int = 3,
    dcor_subsample: int = 1200,
    seed: int = 0,
    include_recovery: bool = True,
    ci: bool = False,
    n_boot: int = 100,
    ci_block: Optional[int] = None,
) -> DampingEstimate:
    """Estimate the intrinsic damping time tau of a scalar time series.

    Runs three independent estimators — tau1 ACF e-fold, tau2 dCor
    e-fold, tau3 impulse-conditioned ring-down — plus the auxiliary
    ``tau4_pulse_response`` event-recovery diagnostic (NOT a memory
    timescale). Convergence: >= ``min_converging`` methods within
    ±30% of the median => the constant is considered established.

    v3.0: ``median_tau`` is the tau1/2/3 median (primary caliber);
    ``median_tau_legacy`` keeps the pre-3.0 four-test caliber. Every
    reading carries a sampling-caliber risk grade (``taus_caliber``),
    and ``ci=True`` adds moving-block bootstrap 95% CIs
    (``tau_ci``/``taus_ci``; cost is roughly n_boot x 3 estimators —
    opt in).

    Parameters
    ----------
    x : scalar series (assumed stationary window, effectively linear
        relaxation). Detrend before calling — fitting on raw data with a
        mean offset lifts the ACF plateau so the curve never reaches 1/e.
    dt : sample spacing; tau and gamma are returned in these time units.
    """
    x = np.asarray(x, float)
    n = len(x)
    warnings: List[str] = []
    tier = check_data_length(n)
    if tier == "insufficient":
        warnings.append(
            f"n={n} < {HARD_FLOOR_POINTS}: below the hard floor — tau is "
            "systematically underestimated (~2x on short windows). Do not use."
        )
    elif tier == "coarse":
        warnings.append(
            f"n={n}: coarse tier (~57% hit rate at 180 pts). Treat as "
            "indicative only; >=610 pts recommended for reliable tier."
        )
    elif tier == "marginal":
        warnings.append(f"n={n}: between coarse and reliable tiers (~610 pts).")

    ml = max_lag or max(10, min(n // 3, 200))
    curve = acf_curve(x, ml)
    # narrowband-carrier check: an oscillatory ACF dips into a negative
    # lobe, and its FIRST 1/e crossing then lands at ~0.2x the carrier
    # period — tau1/tau2/tau3 would track the carrier, not the damping
    # envelope (caliber-conflation, measured 2026-11-23: freq change
    # moved tau by -22% while a true 2x decay change moved it -11%).
    lobe = float("nan")
    lobe_lag = 0
    # only lags <= n/6 count: a carrier must show >=3 cycles in the window
    # to hijack the e-fold; beyond that, a slow OU/window arch can dip
    # negative without any oscillation (empirical false positive, n=635).
    lobe_max = min(len(curve) - 1, max(10, n // 6))
    for k in range(1, lobe_max + 1):
        c = curve[k]
        if not np.isnan(c) and (np.isnan(lobe) or c < lobe):
            lobe, lobe_lag = c, k
    if lobe < NARROWBAND_ACF_LOBE:
        warnings.append(
            f"narrowband carrier detected (ACF oscillates: min {lobe:.2f} at "
            f"lag {lobe_lag} ~ half-period, period ~{2 * lobe_lag} samples): "
            "the first-crossing e-folds (tau1/tau2/tau3) track ~0.2x the "
            "carrier period, not the damping envelope. Use "
            "ringdown_envelope() for the decay constant on oscillatory data."
        )
    tau1 = efold_from_curve(curve)
    tau2 = dcor_efold(x, max_lag=max_lag, subsample=dcor_subsample, seed=seed)

    dx = np.diff(x, prepend=x[0])
    sig = float(np.std(dx[1:])) if n > 2 else 0.0
    pulse = np.abs(dx) > pulse_threshold * sig
    pulse[0] = False
    tau3 = ringdown_conditional(x, pulse_mask=pulse, max_lag=max_lag)

    taus = {"tau1_acf": tau1, "tau2_dcor": tau2, "tau3_ringdown": tau3}
    if include_recovery:
        taus["tau4_pulse_response"] = recovery_tau(x, drop_mask=dx < -pulse_threshold * sig)

    valid = {k: v for k, v in taus.items() if not np.isnan(v)}
    if not valid:
        return DampingEstimate(
            tau=float("nan"), gamma=float("nan"), median_tau=float("nan"),
            taus=taus, converged=False, within_30pct=0,
            n_methods=len(taus), n_samples=n, data_tier=tier, dt=dt,
            warnings=warnings + ["no estimator produced a finite tau"],
        )

    # tau4 is an event-recovery descriptor (right-censoring prone; does
    # not track memory ground truth): convergence is judged on
    # tau1/tau2/tau3, matching the validated IDV protocol.
    primary = {k: v for k, v in valid.items() if k != "tau4_pulse_response"} or valid
    med = float(np.median(list(primary.values())))
    med_legacy = float(np.median(list(valid.values())))
    within = sum(1 for v in primary.values() if abs(v - med) <= 0.3 * med)
    converged = within >= min_converging
    if not converged:
        warnings.append(
            f"only {within}/{len(primary)} primary estimators within ±30% of "
            f"median {med:.3g}: individual damping NOT established (either the "
            "window is not a stationary relaxation regime, or data too short)."
        )

    # per-reading sampling-caliber audit (inflation power law,
    # 1 + 0.41*(dt/tau)^1.22) — caliber honesty embedded in every tau.
    taus_caliber = {
        k: str(audit_caliber(dt, v * dt, n=n)["risk"])
        for k, v in taus.items() if not np.isnan(v)
    }
    caliber_risk = "UNKNOWN"
    if not np.isnan(med) and med > 0:
        overall = audit_caliber(dt, med * dt, n=n)
        caliber_risk = str(overall["risk"])
        if caliber_risk in ("MEDIUM", "HIGH"):
            warnings.append(
                f"sampling caliber {caliber_risk} (dt/tau = {dt / (med * dt):.2f}): "
                f"{overall['risk_detail']}; {overall['advice']}"
            )

    # optional moving-block bootstrap 95% CIs (samples -> time units)
    taus_ci: Dict[str, Tuple[float, float]] = {}
    tau_ci: Optional[Tuple[float, float]] = None
    if ci:
        b_taus, b_med = _bootstrap_taus(
            x, max_lag, pulse_threshold, dcor_subsample, seed,
            include_recovery, n_boot, ci_block, med,
        )
        taus_ci = {k: (p[0] * dt, p[1] * dt) for k, p in b_taus.items()}
        tau_ci = (b_med[0] * dt, b_med[1] * dt)

    tau = med * dt
    return DampingEstimate(
        tau=tau,
        gamma=(1.0 / tau) if tau > 0 else float("nan"),
        median_tau=med * dt,
        taus={k: (v * dt if not np.isnan(v) else float("nan")) for k, v in taus.items()},
        converged=converged,
        within_30pct=within,
        n_methods=len(primary),
        n_samples=n,
        data_tier=tier,
        dt=dt,
        warnings=warnings,
        median_tau_legacy=med_legacy * dt,
        taus_caliber=taus_caliber,
        caliber_risk=caliber_risk,
        tau_ci=tau_ci,
        taus_ci=taus_ci,
    )
