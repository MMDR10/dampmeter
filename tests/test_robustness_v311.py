"""Regression tests for the 3.1.1 max-form refinement (T1e, Addendum #5).

Frozen numbers come from the preregistered T1e mixed-error grid
(held-out seeds 30-59). A failure means the caliber changed —
re-register before touching numbers.
"""
import pytest

from dampmeter._robustness import (
    BUDGET_C_L,
    BUDGET_E0,
    G_RELERR_TABLE,
    robustness_budget,
)


def test_g_table_frozen():
    # conservative max across T1c/T1e preregistered runs
    assert G_RELERR_TABLE == {0.5: 0.214, 1.0: 0.243, 2.0: 0.681}


def test_mixed_max_form_bound():
    b = robustness_budget(alpha=0.25, g=1.0)
    assert "MIXED_MAX_FORM" in b["flags"]
    # max(L=0.16+0.32*0.25, G=0.243) = max(0.24, 0.243)
    assert b["rel_err_bound"] == pytest.approx(max(0.24, 0.243))
    b2 = robustness_budget(alpha=0.5, g=2.0)
    assert b2["rel_err_bound"] == pytest.approx(0.681)


def test_h2_l_dominance_rejected():
    # 低 alpha 時趨勢照爆（T1e L.10+G2.0 bias +50%）—— 唔可以 L-only
    b = robustness_budget(alpha=0.10, g=2.0)
    assert b["rel_err_bound"] == pytest.approx(0.681)
    assert b["rel_err_bound"] != pytest.approx(BUDGET_E0 + BUDGET_C_L * 0.10)


def test_g_only_bound_uses_table():
    b = robustness_budget(g=2.0)
    assert b["rel_err_bound"] == pytest.approx(0.681)
    b1 = robustness_budget(g=1.0)
    assert b1["rel_err_bound"] == pytest.approx(0.243)
    assert "G_EXTRAPOLATED" in robustness_budget(g=3.0)["flags"]


def test_l_only_form_unchanged():
    # 3.1.0 contract form preserved when no trend is present
    assert robustness_budget(alpha=0.25)["rel_err_bound"] == pytest.approx(
        BUDGET_E0 + BUDGET_C_L * 0.25
    )
