"""Robustness budget engine (雙誤差合約引擎) — v3.1 core module.

Where ``_caliber`` audits the *sampling* caliber of one tau reading,
this module audits the *error-class* robustness: how large can the
reading error grow under each class of disturbance?

Contracts (synthetic calibration, 2026-12-13, preregistered gates):

L-class (unstructured small error — additive white noise, amplitude
``alpha`` in units of signal sigma):

    rel_err <= 0.16 + 0.32 * alpha          (N = 1220, daily, AR(1)-like)

G-class (structured large error — linear trend, amplitude ``g`` in
units of signal sigma): NOT scalar-budgetable. The trend effect is
non-monotone with a sign flip (underestimate at small g, overestimate
at large g) and its damage grows with series length. Always report the
|bias| band, never a one-directional rule.

Q-class (quantization): below 16 discrete levels the sampling floor
rises to ~30% (8-level: rel_err 0.303 measured). Flag low-precision.

Series-length floor (three-run preregistered re-registration chain,
four-method convergence ruler):

* N = 610  — bias -18.7%, rel_err 25.3%  -> G0 FAIL, contract NOT
  admitted here; this is the documented 81.5% floor regime (readings
  run ~19% low).
* N = 1220 — bias -12.5%, rel_err 18.3%  -> G0 PASS, the contracted
  regime (matches the published 97% floor level).

Multiplicity ceiling (multiple-looks budget, borrow from the sum rule
``max + Delta log m``; empirical table, 2,000 trials, independent
Gaussian looks): the 95% inflation ceiling of a max-of-m look
statistic, e.g. m=256 looks allow z up to 3.55 where one look allows
~1.96. Nested/dyadic look families stay *below* this independent-look
ceiling (correlation lowers the effective m) — the ceiling is the safe
budget; for data-dependent normalization x recursive max, do NOT trust
this ceiling and use sequential (CUSUM/ARL) frameworks instead.

Provenance: pilot scripts and full run tables in
``project/ohat_framework/note-borrow-arithmetic-tensor-geometry.md``
(Addendum #1-#4, T1/T1b/T1c/T1d/T2), archived 2026-12-13.
"""
from __future__ import annotations

import math
from typing import Dict, List, Optional, Tuple

#: Contracted L-class budget: rel_err <= BUDGET_E0 + BUDGET_C_L * alpha.
#: Caliber: four-method convergence ruler (tau1 ACF e-fold / tau2 dCor
#: e-fold / tau3 Hilbert-envelope ring-down / tau4 aux), N=1220, daily
#: sampling, AR(1)-like tau=12 synthetic ground truth, 30 seeds/cell.
BUDGET_E0 = 0.16
BUDGET_C_L = 0.32

#: Minimum contracted series length (the 97%-floor regime).
CONTRACT_N_MIN = 1220

#: G-class (trend) error-magnitude table: measured median rel_err by g,
#: conservative max across the T1c and T1e preregistered runs (2026-12-14).
#: For mixed L+G errors the bound is max(L, G) — the errors are
#: sub-additive (T1e H1, worst +2.4pp over the max-form on held-out
#: seeds). "L-dominance" is REJECTED (H2, worst +38.7pp): noise
#: suppresses the trend blow-up only at high amplitude (alpha=0.5,g=2:
#: bias +7% vs +53% for g alone); at low amplitude the trend survives
#: (alpha=0.1,g=2: +50%).
G_RELERR_TABLE: Dict[float, float] = {0.5: 0.214, 1.0: 0.243, 2.0: 0.681}

#: Measured clean-regime floor by series length (four-method ruler).
FLOOR_TABLE: Dict[int, Dict[str, float]] = {
    610: {"bias": -0.187, "rel_err": 0.253},
    1220: {"bias": -0.125, "rel_err": 0.183},
}

#: Trend (G-class) bias evidence — non-monotone, sign flip, grows with N.
#: key: (N, g) -> median relative bias of the tau reading.
G_BIAS_TABLE: Dict[Tuple[int, float], float] = {
    (610, 0.5): -0.197,
    (610, 1.0): -0.071,
    (610, 2.0): +0.183,
    (1220, 0.5): -0.035,
    (1220, 1.0): +0.074,
    (1220, 2.0): +0.681,
}

#: Quantization: below this many discrete levels, readings are low precision.
QUANT_MIN_LEVELS = 16

#: Max-of-m looks, 95% inflation ceiling (in z units of the single look),
#: independent Gaussian looks, 2,000 trials (2026-12-13).
MULTIPLICITY_CEILING_95: List[Tuple[int, float]] = [
    (2, 1.93), (4, 2.23), (8, 2.56), (16, 2.76), (32, 2.95),
    (64, 3.13), (128, 3.36), (256, 3.55), (512, 3.72), (1024, 3.89),
]

#: Median law: median(z_max^2) ~= MEDIANSQ_SLOPE * ln(m) (fitted 1.544;
#: the asymptotic extreme-value slope is 2, so 2*ln(m) is the safe side).
MEDIANSQ_SLOPE = 1.544


def robustness_budget(
    alpha: float = 0.0,
    g: float = 0.0,
    n: int = CONTRACT_N_MIN,
    quant_levels: Optional[int] = None,
) -> Dict[str, object]:
    """Audit the error-class robustness of one tau reading.

    Parameters
    ----------
    alpha : amplitude of unstructured (L-class) noise, in units of the
        signal sigma. ``0`` means clean.
    g : amplitude of a structured (G-class) linear trend, in units of
        the signal sigma. Not scalar-budgetable — only evidence bands
        are returned.
    n : series length. Below 1220 the contract is not admitted (the
        ruler reads ~19% low at the 610-day floor); a warning is set
        instead of extrapolating.
    quant_levels : optional number of discrete levels the series was
        quantized to; below 16 a low-precision flag is set.

    Returns a dict with ``regime``, ``rel_err_bound`` (L-class only),
    ``g_bias_evidence``, ``flags`` and ``notes``.
    """
    flags: List[str] = []
    notes: List[str] = []

    regime = "contracted"
    rel_err_bound = float("nan")
    if n < CONTRACT_N_MIN:
        regime = "below_floor"
        flags.append("BELOW_CONTRACT_FLOOR")
        fl = min(FLOOR_TABLE, key=lambda k: abs(k - n))
        notes.append(
            f"contract not admitted at n={n}: at n~{fl} the ruler reads "
            f"{FLOOR_TABLE[fl]['bias']:+.1%} (rel_err "
            f"{FLOOR_TABLE[fl]['rel_err']:.1%}); resample or extend to "
            f"n>={CONTRACT_N_MIN}"
        )
    else:
        l_bound = BUDGET_E0 + BUDGET_C_L * max(alpha, 0.0)
        if g <= 0:
            g_bound = 0.0
        elif g >= 2.0:
            g_bound = G_RELERR_TABLE[2.0]
        else:
            g_bound = G_RELERR_TABLE[min(k for k in G_RELERR_TABLE if k >= g)]
        if g > 2.0:
            flags.append("G_EXTRAPOLATED")
        if g > 0 and max(alpha, 0.0) > 0:
            flags.append("MIXED_MAX_FORM")
            notes.append(
                "combined L+G errors are sub-additive (T1e H1, worst +2.4pp "
                "over the max-form on held-out seeds 30-59): bound = "
                "max(L, G). Noise suppresses the trend blow-up only at high "
                "amplitude (alpha=0.5,g=2: bias +7% vs +53% for g alone); "
                "at low amplitude the trend survives (alpha=0.1,g=2: +50%) "
                "— never assume L-dominance (H2 rejected)"
            )
            rel_err_bound = max(l_bound, g_bound)
        elif g > 0:
            rel_err_bound = g_bound
        else:
            rel_err_bound = l_bound

    if g > 0:
        flags.append("G_CLASS_NON_MONOTONE")
        ev = {gg: b for (nn, gg), b in G_BIAS_TABLE.items() if nn == CONTRACT_N_MIN}
        notes.append(
            "trend (G-class) bias is non-monotone with a sign flip and grows "
            f"with n (n=1220 evidence: g=0.5->{ev[0.5]:+.1%}, "
            f"g=1.0->{ev[1.0]:+.1%}, g=2.0->{ev[2.0]:+.1%}); report an "
            "|bias| band, never a one-directional rule"
        )

    if quant_levels is not None and quant_levels < QUANT_MIN_LEVELS:
        flags.append("LOW_PRECISION_QUANTIZED")
        notes.append(
            f"quantized to {quant_levels}<{QUANT_MIN_LEVELS} levels: measured "
            "sampling floor rises to ~30% (8-level: rel_err 0.303); "
            "down-weight or re-digitize the series"
        )

    return {
        "regime": regime,
        "rel_err_bound": rel_err_bound,
        "e0": BUDGET_E0,
        "cL": BUDGET_C_L,
        "g_bias_evidence": (
            None if g <= 0 else dict(
                (gg, b) for (nn, gg), b in G_BIAS_TABLE.items() if nn == CONTRACT_N_MIN
            )
        ),
        "flags": flags,
        "notes": notes,
    }


def multiplicity_ceiling(m: int) -> Dict[str, object]:
    """95% inflation ceiling for a max-of-m look statistic (z units).

    Log-interpolated from the measured table (independent Gaussian
    looks). Do NOT apply to families with data-dependent normalization
    combined with recursive max — use sequential (CUSUM/ARL) budgets
    there instead.
    """
    if m < 2 or not math.isfinite(m):
        return {"m": m, "ceil_z95": float("nan"), "flags": ["OUT_OF_TABLE"]}
    flags: List[str] = []
    table = MULTIPLICITY_CEILING_95
    if m > table[-1][0]:
        flags.append("EXTRAPOLATED")
        # safe side: asymptotic slope 2 in z^2 units
        z = math.sqrt(2.0 * math.log(m) + 1.645 * math.sqrt(2.0 * math.log(m)))
        return {"m": m, "ceil_z95": z, "flags": flags}
    for (m0, z0), (m1, z1) in zip(table, table[1:]):
        if m <= m1:
            t = (math.log(m) - math.log(m0)) / (math.log(m1) - math.log(m0))
            z = z0 + t * (z1 - z0)
            return {"m": m, "ceil_z95": z, "flags": flags}
    return {"m": m, "ceil_z95": table[-1][1], "flags": flags}
