"""v3.0 synthetic-calibration regression gates.

These tests lock in the 2026-12-05 synthetic calibration that the v3
kernel is built on. Three anchors:

1. **AR1 ground truth** — the tau1/2/3 three-method median
   (``median_tau``, primary caliber) recovers true tau = 4 / 10 within
   15% at n = 4000 (5-seed calibrated 2026-12-06: max error 14.4%).
2. **tau4 death sentence** — the pulse-response diagnostic does NOT
   track memory ground truth: white noise (zero memory) reads ~16-20
   samples vs AR1 truth-4 reading ~13 in the original calibration. It
   must never be reported as, or averaged into, a memory tau.
3. **Monthly inflation** — power law 1 + 0.41*(dt/tau)^1.22 gives
   ~5.9x at dt = 30.4 d, tau = 4 d vs 5.7x measured on real GLD monthly
   data (W30, 2026-12-05; law is +4% high, recorded).
"""
import numpy as np
import pytest

import dampmeter as dm
from dampmeter import audit_caliber, inflation_factor


def ou(n, tau, seed=1):
    """Discrete OU: x[t+1] = x[t]*exp(-1/tau) + noise (variance-matched)."""
    rng = np.random.default_rng(seed)
    a = np.exp(-1.0 / tau)
    q = 1.0 - a * a
    x = np.zeros(n)
    for t in range(1, n):
        x[t] = a * x[t - 1] + rng.normal(0.0, np.sqrt(q))
    return x


# --- anchor 1: AR1 ground truth, error <15% -------------------------

@pytest.mark.parametrize("tau_true", [4.0, 10.0])
@pytest.mark.parametrize("seed", [1, 2, 5])
def test_ar1_ground_truth_within_15pct(tau_true, seed):
    est = dm.measure(ou(4000, tau_true, seed), dt=1.0, seed=seed)
    assert not np.isnan(est.median_tau)
    err = abs(est.median_tau - tau_true) / tau_true
    assert err < 0.15, f"truth={tau_true} seed={seed}: err={err:.1%}"
    assert est.converged


# --- anchor 2: tau4 death sentence ----------------------------------

def test_tau4_pulse_death_sentence_white_noise():
    # zero memory, yet the pulse-response diagnostic reads a large
    # "recovery" — exactly the calibration verdict (white noise ~16-20).
    est = dm.measure(np.random.default_rng(1).normal(size=2000), dt=1.0)
    t4 = est.taus["tau4_pulse_response"]
    assert not np.isnan(t4)
    assert t4 >= 5.0, "white noise should read a large pulse response"
    assert est.tau <= 2.0, "white noise has no memory"
    assert t4 >= 8 * est.tau, "pulse response must NOT track memory"


def test_tau4_not_in_primary_but_in_legacy():
    est = dm.measure(ou(2000, 10.0, 1), dt=1.0, seed=1)
    taus = est.taus
    primary3 = [taus["tau1_acf"], taus["tau2_dcor"], taus["tau3_ringdown"]]
    assert est.median_tau == pytest.approx(float(np.median(primary3)))
    four = [v for v in taus.values() if not np.isnan(v)]
    assert est.median_tau_legacy == pytest.approx(float(np.median(four)))
    assert len(four) == 4  # four-test caliber incl. tau4


# --- anchor 3: monthly inflation power law --------------------------

def test_inflation_power_law_gld_anchor():
    # law predicts ~5.9x for monthly sampling of a 4-day memory;
    # measured on real GLD monthly data: 5.7x (law +4% high).
    f = inflation_factor(30.4, 4.0)
    assert 5.5 <= f <= 6.2
    assert inflation_factor(7.0, 4.0) == pytest.approx(1.81, rel=0.02)
    # monotone in dt
    assert inflation_factor(60.0, 4.0) > inflation_factor(30.4, 4.0)


def test_caliber_risk_grades():
    assert audit_caliber(1.0, 4.0)["risk"] == "LOW"        # dt/tau = 0.25
    assert audit_caliber(2.0, 4.0)["risk"] == "MEDIUM"     # dt/tau = 0.5
    assert audit_caliber(4.0, 4.0)["risk"] == "HIGH"       # dt/tau = 1
    assert audit_caliber(30.4, 4.0)["risk"] == "HIGH"
    assert audit_caliber(-1.0, 4.0)["risk"] == "UNKNOWN"
    out = audit_caliber(30.4, 4.0, n=480)
    assert out["n"] == 480
    assert out["inflation_monthly"] == pytest.approx(5.87, rel=0.02)


# --- v3 fields: caliber embedded in every reading, CI ---------------

def test_caliber_embedded_per_reading():
    est = dm.measure(ou(2000, 12.3, 7), dt=1.0, seed=7)
    assert set(est.taus_caliber) >= {"tau1_acf", "tau2_dcor", "tau3_ringdown"}
    assert all(v == "LOW" for v in est.taus_caliber.values())
    assert est.caliber_risk == "LOW"
    # sub-2-sample readings are HIGH caliber risk (reading inflated)
    wn = dm.measure(np.random.default_rng(2).normal(size=2000), dt=1.0)
    assert wn.caliber_risk == "HIGH"
    assert any("caliber" in w for w in wn.warnings)


def test_ci_block_bootstrap():
    est = dm.measure(ou(1200, 5.0, 2), dt=1.0, seed=2, ci=True, n_boot=20, max_lag=40)
    assert est.tau_ci is not None
    lo, hi = est.tau_ci
    assert 0 < lo < hi
    assert "tau1_acf" in est.taus_ci
    assert est.taus_ci["tau1_acf"][0] < est.taus_ci["tau1_acf"][1]
    # without ci=True the fields stay empty
    est2 = dm.measure(ou(610, 5.0, 2), dt=1.0, seed=2)
    assert est2.tau_ci is None and est2.taus_ci == {}


def test_as_dict_v3_keys():
    d = dm.measure(ou(610, 12.3, 7), seed=7).as_dict()
    assert set(d) >= {
        "tau", "gamma", "taus", "converged", "warnings",
        "median_tau", "median_tau_legacy",
        "taus_caliber", "caliber_risk", "tau_ci", "taus_ci",
    }
