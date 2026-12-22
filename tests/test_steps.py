"""Automated validation tests for BFS and FFS 2D laminar channel flows."""

from __future__ import annotations

import pytest

from fdm_flow import (
    SolverConfig,
    make_backward_facing_step_case,
    make_forward_facing_step_case,
    solve_flow,
)
from fdm_flow.boundary_layer import extract_bfs_metrics, extract_ffs_metrics
from validation.bfs_benchmarks import ERTURK_2008_X1_OVER_H_STEP, GARTLING_1990_RE800


@pytest.mark.parametrize(
    ("reynolds", "nx", "ny", "downstream", "tol_rel"),
    [
        (100, 160, 32, 16.0, 0.12),
        (400, 200, 40, 22.0, 0.10),
    ],
)
def test_bfs_matches_erturk_and_poiseuille(
    reynolds: int, nx: int, ny: int, downstream: float, tol_rel: float
) -> None:
    case = make_backward_facing_step_case(
        reynolds=reynolds, nx=nx, ny=ny, downstream_length=downstream
    )
    res = solve_flow(
        case,
        SolverConfig(advection="quick", dt=0.02, tol=1e-5, max_steps=12000, check_every=100),
    )
    assert res.converged
    assert res.max_div < 1e-10

    m = extract_bfs_metrics(res)
    assert m["mass_error_rel"] < 1e-10
    assert m["outlet_poiseuille_rmse"] < 0.02
    assert m["x1_over_h"] is not None
    ref = ERTURK_2008_X1_OVER_H_STEP[reynolds]
    assert abs(m["x1_over_h"] - ref) / ref < tol_rel


def test_bfs_re800_gartling_both_bubbles() -> None:
    case = make_backward_facing_step_case(
        reynolds=800, nx=240, ny=40, downstream_length=30.0
    )
    res = solve_flow(
        case,
        SolverConfig(advection="quick", dt=0.02, tol=1.5e-4, max_steps=18000, check_every=100),
    )
    assert res.converged
    assert res.max_div < 1e-10

    m = extract_bfs_metrics(res)
    assert m["mass_error_rel"] < 1e-10
    assert m["x1_over_H"] is not None
    assert m["x2_over_H"] is not None
    assert m["x3_over_H"] is not None
    assert abs(m["x1_over_H"] - GARTLING_1990_RE800["x1_over_H"]) < 0.5
    assert abs(m["x2_over_H"] - GARTLING_1990_RE800["x2_over_H"]) < 0.6
    assert abs(m["x3_over_H"] - GARTLING_1990_RE800["x3_over_H"]) < 0.8


def test_bfs_with_solid_upstream_step_block() -> None:
    case = make_backward_facing_step_case(
        reynolds=100, nx=160, ny=32, inlet_length=2.0, downstream_length=14.0
    )
    assert case.grid.solid_mask.any()
    res = solve_flow(
        case,
        SolverConfig(advection="quick", dt=0.02, tol=1e-5, max_steps=6000, check_every=100),
    )
    assert res.converged
    m = extract_bfs_metrics(res)
    assert m["mass_error_rel"] < 1e-10
    assert m["x1_over_h"] is not None
    assert abs(m["x1_over_h"] - ERTURK_2008_X1_OVER_H_STEP[100]) / ERTURK_2008_X1_OVER_H_STEP[100] < 0.15


def test_ffs_dual_bubbles_and_poiseuille_recovery() -> None:
    m_by_re = {}
    for reynolds in (100, 400):
        case = make_forward_facing_step_case(
            reynolds=reynolds, nx=180, ny=36, upstream_length=5.0, downstream_length=13.0
        )
        res = solve_flow(
            case,
            SolverConfig(advection="quick", dt=0.004, tol=1e-5, max_steps=12000, check_every=100),
        )
        assert res.converged
        assert res.max_div < 1e-10
        m = extract_ffs_metrics(res)
        assert m["mass_error_rel"] < 1e-10
        assert m["x_sep_upstream_over_h"] is not None and m["x_sep_upstream_over_h"] > 0.0
        assert m["outlet_poiseuille_rmse"] < 0.08
        m_by_re[reynolds] = m

    # Higher Re strengthens separation upstream and/or atop the step.
    assert (m_by_re[400]["x_reattach_top_over_h"] or 0.0) >= (
        m_by_re[100]["x_reattach_top_over_h"] or 0.0
    )
