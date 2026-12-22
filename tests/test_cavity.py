"""Automated validation tests for the 2D MAC lid-driven cavity solver."""

from __future__ import annotations

import json

import numpy as np
import pytest

from fdm_flow import SolverConfig, make_cavity_case, solve_flow
from fdm_flow.boundary_layer import (
    cavity_bottom_boundary_layer,
    cavity_lid_boundary_layer,
    find_primary_vortex,
    sample_centerline_u,
    sample_centerline_v,
)
from validation.ghia_1982 import (
    GHIA_PRIMARY_VORTEX,
    GHIA_U,
    GHIA_V,
    GHIA_V_TYPO_INDICES,
    GHIA_X,
    GHIA_Y,
)


@pytest.mark.parametrize(
    ("reynolds", "nx", "scheme", "max_rmse"),
    [
        (100, 64, "central", 0.006),
        (400, 64, "central", 0.008),
        (1000, 64, "quick", 0.012),
    ],
)
def test_cavity_matches_ghia_1982(
    reynolds: int, nx: int, scheme: str, max_rmse: float
) -> None:
    case = make_cavity_case(reynolds=reynolds, nx=nx)
    cfg = SolverConfig(
        advection=scheme,  # type: ignore[arg-type]
        cfl=0.35,
        theta=0.5,
        max_steps=16000,
        tol=1e-5,
        use_coarse_init=True,
    )
    res = solve_flow(case, cfg)

    assert res.converged
    assert res.max_div < 1e-10

    y, u_prof = sample_centerline_u(res, 0.5)
    x, v_prof = sample_centerline_v(res, 0.5)
    u_err = np.interp(GHIA_Y, y, u_prof) - GHIA_U[reynolds]
    v_err = np.interp(GHIA_X, x, v_prof) - GHIA_V[reynolds]

    mask_v = np.ones(GHIA_X.size, dtype=bool)
    for bad_i in GHIA_V_TYPO_INDICES.get(reynolds, ()):
        mask_v[bad_i] = False

    u_rmse = float(np.sqrt(np.mean(u_err * u_err)))
    v_rmse = float(np.sqrt(np.mean(v_err[mask_v] * v_err[mask_v])))
    assert u_rmse < max_rmse
    assert v_rmse < max_rmse

    vortex = find_primary_vortex(res)
    gx, gy, gpsi = GHIA_PRIMARY_VORTEX[reynolds]
    assert abs(vortex.x - gx) < 0.02
    assert abs(vortex.y - gy) < 0.02
    assert abs(vortex.psi_min - gpsi) < 0.006


def test_grid_convergence_re100() -> None:
    # Self-convergence against refined grid confirms true ~O(h^2) order
    # (independent of Ghia 1982's own 129x129 corner discretization error).
    profiles = []
    for nx in (16, 32, 64):
        case = make_cavity_case(reynolds=100, nx=nx)
        res = solve_flow(case, SolverConfig(tol=1e-6, max_steps=10000, use_coarse_init=False))
        assert res.converged
        y, u_prof = sample_centerline_u(res, 0.5)
        profiles.append(np.interp(GHIA_Y, y, u_prof))

    d_coarse = float(np.sqrt(np.mean((profiles[1] - profiles[0]) ** 2)))
    d_fine = float(np.sqrt(np.mean((profiles[2] - profiles[1]) ** 2)))
    assert d_fine < d_coarse / 3.0  # theoretical ratio = 4.0 for 2nd order


def test_boundary_layer_signs_and_thinning() -> None:
    res100 = solve_flow(
        make_cavity_case(reynolds=100, nx=48),
        SolverConfig(tol=1e-5, max_steps=8000, use_coarse_init=True),
    )
    res400 = solve_flow(
        make_cavity_case(reynolds=400, nx=48),
        SolverConfig(tol=1e-5, max_steps=10000, use_coarse_init=True),
    )

    lid100 = cavity_lid_boundary_layer(res100, 0.5)
    lid400 = cavity_lid_boundary_layer(res400, 0.5)
    # Rightward-moving top lid has positive du/dy and positive tau_w / Cf.
    assert lid100.tau_w > 0.0 and lid100.cf > 0.0
    assert lid400.cf < lid100.cf  # laminar Cf scales ~ Re^(-1/2)

    bot100 = cavity_bottom_boundary_layer(res100, 0.5)
    bot400 = cavity_bottom_boundary_layer(res400, 0.5)
    assert bot100.resolved and bot400.resolved
    assert bot400.delta_99 < bot100.delta_99  # return-jet boundary layer thins with Re
    assert bot100.tau_w < 0.0  # leftward return flow along y=0 gives du/dy < 0

    payload = res100.to_dict(include_fields=True)
    encoded = json.dumps(payload)
    assert len(encoded) > 100


def test_quick_beats_upwind1_accuracy_re1000() -> None:
    case = make_cavity_case(reynolds=1000, nx=48)
    r_up = solve_flow(
        case, SolverConfig(advection="upwind1", tol=1e-5, max_steps=12000, use_coarse_init=True)
    )
    r_qk = solve_flow(
        case, SolverConfig(advection="quick", tol=1e-5, max_steps=15000, use_coarse_init=True)
    )
    y_up, u_up = sample_centerline_u(r_up, 0.5)
    y_qk, u_qk = sample_centerline_u(r_qk, 0.5)
    rmse_up = float(np.sqrt(np.mean((np.interp(GHIA_Y, y_up, u_up) - GHIA_U[1000]) ** 2)))
    rmse_qk = float(np.sqrt(np.mean((np.interp(GHIA_Y, y_qk, u_qk) - GHIA_U[1000]) ** 2)))
    assert rmse_qk < rmse_up * 0.5
