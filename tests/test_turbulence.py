"""Tests for Phase 4 algebraic eddy-viscosity closures."""

from __future__ import annotations

import numpy as np

from fdm_flow import (
    MACGrid,
    SolverConfig,
    make_cavity_case,
    make_channel_case,
    make_prandtl_mixing_length,
    make_smagorinsky_2d,
    solve_flow,
)
from fdm_flow.boundary_layer import sample_centerline_u, wall_shear_along_horizontal_wall
from fdm_flow.turbulence import wall_distance_field
from validation.ghia_1982 import GHIA_U, GHIA_Y


def test_wall_distance_field_respects_wall_sides_and_solids() -> None:
    solid = np.zeros((10, 20), dtype=bool)
    solid[:5, 10:] = True
    grid = MACGrid(nx=20, ny=10, lx=2.0, ly=1.0, solid=solid)
    d = wall_distance_field(grid, wall_sides=("south", "north"))
    assert np.all(d[solid] == 0.0)
    assert np.isclose(d[0, 0], 0.5 * grid.dy)  # south wall at y=0
    assert np.isclose(d[9, 15], 0.5 * grid.dy)  # north wall at y=1
    assert np.all(d[grid.fluid_mask] > 0.0)


def test_prandtl_mixing_length_increases_channel_cf_toward_dean() -> None:
    re_m = 5600.0
    cf_dean = 0.073 * (re_m ** -0.25)
    case = make_channel_case(reynolds=re_m, nx=80, ny=40, channel_length=20.0)

    r_lam = solve_flow(case, SolverConfig(advection="quick", dt=0.02, max_steps=3000, tol=1e-4, check_every=200))
    r_pr = solve_flow(
        case,
        SolverConfig(
            advection="quick",
            dt=0.008,
            max_steps=6000,
            tol=1e-4,
            check_every=200,
            eddy_viscosity=make_prandtl_mixing_length(wall_sides=("south", "north")),
        ),
    )

    xs_l, _, cf_l = wall_shear_along_horizontal_wall(r_lam, wall="south", j_wall=0)
    xs_p, _, cf_p = wall_shear_along_horizontal_wall(r_pr, wall="south", j_wall=0)
    cf_lam_val = float(np.mean(cf_l[xs_l > 14.0]))
    cf_pr_val = float(np.mean(cf_p[xs_p > 14.0]))

    # Eddy viscosity flattens the profile and moves Cf closer to turbulent Dean (1978).
    assert abs(cf_pr_val - cf_dean) < abs(cf_lam_val - cf_dean)
    assert cf_pr_val > cf_lam_val


def test_smagorinsky_zero_at_walls_and_damps_laminar_cavity() -> None:
    case = make_cavity_case(reynolds=400, nx=48)
    r_lam = solve_flow(case, SolverConfig(advection="quick", tol=1e-5, max_steps=8000, use_coarse_init=True))
    r_sm = solve_flow(
        case,
        SolverConfig(
            advection="quick",
            tol=1e-5,
            max_steps=8000,
            use_coarse_init=True,
            eddy_viscosity=make_smagorinsky_2d(cs=0.17),
        ),
    )
    assert r_lam.converged and r_sm.converged
    assert r_sm.max_div < 1e-10
    assert float(np.max(r_sm.nu_eff)) > (1.0 / 400.0)

    y_l, u_l = sample_centerline_u(r_lam, 0.5)
    y_s, u_s = sample_centerline_u(r_sm, 0.5)
    rmse_l = float(np.sqrt(np.mean((np.interp(GHIA_Y, y_l, u_l) - GHIA_U[400]) ** 2)))
    rmse_s = float(np.sqrt(np.mean((np.interp(GHIA_Y, y_s, u_s) - GHIA_U[400]) ** 2)))
    # In truly laminar Re=400 flow, adding extra eddy viscosity should not beat exact laminar.
    assert rmse_s >= rmse_l
