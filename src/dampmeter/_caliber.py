"""Caliber audit engine (口徑審計引擎) — v3.0 core module.

Ported from ``caliber_audit.py`` v0.1 (2026-12-05). Its job: before you
trust a tau reading, audit the *sampling caliber* that produced it.

Core law — sampling inflation power law (採樣脹幅冪律):

    inflation(dt) = 1 + 0.41 * (dt / tau) ** 1.22

Calibrated on the GLD sampling-response curve (2026-12-05, 35 grid
points, Greenland ERA5 daily truth): four-point validation error <2%.
Monthly sampling of a ~4-day memory inflates the reading to ~5.9x by
this law vs 5.7x measured on real GLD data (+4% high, recorded).

Risk grading (same thresholds as caliber_audit v0.1):

* ``LOW``    — dt < tau/3: caliber safe, use as-is.
* ``MEDIUM`` — tau/3 <= dt < tau: inflated reading (~1-2x); correct and
  label the caliber before reporting.
* ``HIGH``   — dt >= tau: severe inflation; the reading cannot be
  treated as a memory timescale without dense resampling.

This module is deliberately dependency-free beyond numpy-free math so
it stays usable on edge devices and in one-liner CLI audits.
"""
from __future__ import annotations

import math
from typing import Dict, Optional

#: inflation = 1 + COEF_A * (dt/tau) ** COEF_B  (GLD 35-grid calibration,
#: 2026-12-05; four-point validation error <2%)
COEF_A = 0.41
COEF_B = 1.22


def inflation_factor(dt: float, tau: float) -> float:
    """Expected inflation factor of a tau reading sampled at spacing dt.

    ``tau_read ≈ tau_true * inflation_factor(dt, tau_true)``. With
    dt=30.4 d and tau=4 d this returns ~5.9x (measured on real GLD
    monthly data: 5.7x). Returns NaN for non-positive inputs.
    """
    if dt <= 0 or tau <= 0 or not math.isfinite(dt) or not math.isfinite(tau):
        return float("nan")
    return 1.0 + COEF_A * (dt / tau) ** COEF_B


def audit_caliber(dt: float, tau: float, n: Optional[int] = None) -> Dict[str, object]:
    """Audit the sampling caliber of one tau reading.

    Parameters
    ----------
    dt : sample spacing (time units).
    tau : the reading to audit (same time units as ``dt``).
    n : optional series length, echoed into the report.

    Returns a dict with the ratio ``dt_over_tau``, the ``risk`` grade
    ("LOW" / "MEDIUM" / "HIGH"), a human-readable ``risk_detail`` and
    ``advice``, weekly/monthly inflation factors, and
    ``tau_corrected_estimate`` = tau / inflation(dt) — a *rough*
    de-inflation with a large error bar, only meaningful for MEDIUM.
    """
    if not (dt > 0 and tau > 0) or not all(map(math.isfinite, (dt, tau))):
        return {
            "dt": dt,
            "tau": tau,
            "n": n,
            "dt_over_tau": float("nan"),
            "risk": "UNKNOWN",
            "risk_detail": "dt and tau must be positive and finite",
            "advice": "check the input calibers (dt, tau units must match)",
            "inflation_weekly": float("nan"),
            "inflation_monthly": float("nan"),
            "inflation_at_dt": float("nan"),
            "tau_corrected_estimate": float("nan"),
        }
    r = dt / tau
    infl = inflation_factor(dt, tau)
    out: Dict[str, object] = {
        "dt": dt,
        "tau": tau,
        "n": n,
        "dt_over_tau": round(r, 3),
        "inflation_weekly": round(inflation_factor(7.0, tau), 2),
        "inflation_monthly": round(inflation_factor(30.4, tau), 2),
        "inflation_at_dt": round(infl, 2),
        "tau_corrected_estimate": round(tau / infl, 2),
    }
    if r >= 1.0:
        out["risk"] = "HIGH"
        out["risk_detail"] = (
            f"sampling interval >= memory timescale (dt/tau = {r:.2f}): the "
            f"reading is severely inflated (up to ~{inflation_factor(30.4, tau):.1f}x "
            "at monthly sampling) and cannot be read as a memory timescale"
        )
        out["advice"] = "resample denser (dt <= tau/3) or correct with the inflation law (large error bars)"
    elif r >= 1.0 / 3.0:
        out["risk"] = "MEDIUM"
        out["risk_detail"] = f"caliber inflated (~{infl:.2f}x at this dt)"
        out["advice"] = "usable, but label the caliber and correct before reporting tau"
    else:
        out["risk"] = "LOW"
        out["risk_detail"] = "caliber safe (dt < tau/3)"
        out["advice"] = "use as-is"
    return out
