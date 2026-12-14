"""Regression tests freezing the 2026-12-13 robustness contracts.

Every number here was produced by a preregistered synthetic run
(T1/T1b/T1c/T1d/T2, note-borrow-arithmetic-tensor-geometry.md
Addendum #1-#4). If a test fails, the contract changed — that is a
caliber event, not a code bug: re-register before touching numbers.
"""
import math

import pytest

from dampmeter._robustness import (
    BUDGET_C_L,
    BUDGET_E0,
    CONTRACT_N_MIN,
    FLOOR_TABLE,
    G_BIAS_TABLE,
    MULTIPLICITY_CEILING_95,
    QUANT_MIN_LEVELS,
    multiplicity_ceiling,
    robustness_budget,
)


def test_l_budget_formula_frozen():
    # T1c L-only fit: rel_err <= 0.16 + 0.32*alpha (N=1220)
    assert BUDGET_E0 == 0.16
    assert BUDGET_C_L == 0.32
    b = robustness_budget(alpha=0.0)
    assert b["rel_err_bound"] == pytest.approx(0.16)
    assert robustness_budget(alpha=0.25)["rel_err_bound"] == pytest.approx(0.24)
    assert robustness_budget(alpha=0.5)["rel_err_bound"] == pytest.approx(0.32)


def test_floor_table_frozen():
    # three-run chain: T1 610 single / T1b 610 four-method / T1c 1220
    assert FLOOR_TABLE[610]["bias"] == pytest.approx(-0.187)
    assert FLOOR_TABLE[610]["rel_err"] == pytest.approx(0.253)
    assert FLOOR_TABLE[1220]["bias"] == pytest.approx(-0.125)
    assert FLOOR_TABLE[1220]["rel_err"] == pytest.approx(0.183)
    assert CONTRACT_N_MIN == 1220


def test_below_floor_refuses_contract():
    b = robustness_budget(n=610)
    assert b["regime"] == "below_floor"
    assert "BELOW_CONTRACT_FLOOR" in b["flags"]
    assert math.isnan(b["rel_err_bound"])  # 唔准外推


def test_g_class_flags_non_monotone():
    b = robustness_budget(g=1.0)
    assert "G_CLASS_NON_MONOTONE" in b["flags"]
    ev = b["g_bias_evidence"]
    assert ev[1.0] == pytest.approx(0.074)   # T1c
    assert ev[2.0] == pytest.approx(0.681)
    assert G_BIAS_TABLE[(610, 1.0)] == pytest.approx(-0.071)  # T1b 反號


def test_quantization_flag():
    assert "LOW_PRECISION_QUANTIZED" in robustness_budget(quant_levels=8)["flags"]
    assert "LOW_PRECISION_QUANTIZED" not in robustness_budget(quant_levels=16)["flags"]
    assert QUANT_MIN_LEVELS == 16


def test_multiplicity_table_frozen_and_monotone():
    # T2 C-arm empirical ceilings (2,000 trials, independent looks)
    assert MULTIPLICITY_CEILING_95[0] == (2, 1.93)
    assert MULTIPLICITY_CEILING_95[-1] == (1024, 3.89)
    assert multiplicity_ceiling(256)["ceil_z95"] == pytest.approx(3.55, abs=1e-9)
    zs = [multiplicity_ceiling(m)["ceil_z95"] for m in (2, 8, 32, 128, 512)]
    assert all(a < b for a, b in zip(zs, zs[1:]))


def test_multiplicity_out_of_table():
    assert math.isnan(multiplicity_ceiling(1)["ceil_z95"])
    ext = multiplicity_ceiling(4096)
    assert "EXTRAPOLATED" in ext["flags"] and ext["ceil_z95"] > 3.89
